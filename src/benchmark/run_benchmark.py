"""Driver that compiles IQP instances on every topology and stores the raw depths.

Two experiments reproduce the paper:

phase    (Fig. 4 / Table I) dense, sparse and local patterns at n=32 on the seven
         hardware models, plus the RHG lattice at n=90 (and n=127) on the models
         large enough to hold it; twenty instances per configuration.
scaling  (Fig. 5) dense, sparse and local patterns for
         n ∈ {4, 6, ..., 20, 24, 28, 32} and the RHG lattice for n ∈ {18, 44, 90, 127}
         on the seven hardware models and the FC / SIM_L / SIM_R / SIM_D references;
         ten instances per configuration.

Results are appended to ``results/<experiment>[_sabre].json`` as a list of
:class:`benchmark.compile.CompileResult` records and the run is resumable: a
configuration already present in the file is not recompiled.

    uv run python -m benchmark.run_benchmark                 # both experiments, pytket router
    uv run python -m benchmark.run_benchmark --router sabre  # same with Qiskit Sabre
    uv run python -m benchmark.run_benchmark phase --instances 5 --workers 4
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

from .compile import ROUTERS, CompileResult, compile_instance
from .interactions import RHG_SIZES, iqp_circuit
from .topologies import ALL_NAMES, DEVICE_NAMES, REFERENCE_NAMES, SC_4_ISWAP_GATESET, get_topology

RESULTS_DIR = Path(__file__).resolve().parent / "results"

PHASE_SIZES = {"dense": [32], "sparse": [32], "local": [32], "rhg": [90, 127]}
SCALING_SIZES = {
    "dense": [4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32],
    "sparse": [4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32],
    "local": [4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32],
    "rhg": RHG_SIZES,
}
EXPERIMENTS = {
    "phase": dict(sizes=PHASE_SIZES, topologies=DEVICE_NAMES, instances=20),
    "scaling": dict(sizes=SCALING_SIZES, topologies=DEVICE_NAMES + REFERENCE_NAMES, instances=10),
}

Job = tuple[str, int, str, int, bool, str]  # (pattern, n, topology, seed, sc4_iswap, router)


def job_key(pattern: str, n: int, topology: str, seed: int) -> str:
    return f"{pattern}|{n}|{topology}|{seed}"


def results_path(experiment: str, sc4_iswap: bool = False, router: str = "pytket") -> Path:
    suffix = ("_sc4iswap" if sc4_iswap else "") + (f"_{router}" if router != "pytket" else "")
    return RESULTS_DIR / f"{experiment}{suffix}.json"


def load_results(path: Path) -> list[dict]:
    return json.loads(path.read_text()) if path.exists() else []


def save_results(path: Path, records: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(records, indent=0))
    tmp.replace(path)


def run_job(job: Job) -> dict:
    pattern, n, name, seed, sc4_iswap, router = job
    gateset = SC_4_ISWAP_GATESET if (sc4_iswap and name == "SC_4") else None
    topology = get_topology(name, n, gateset=gateset)
    qc = iqp_circuit(pattern, n, seed=seed)
    t0 = time.time()
    result = compile_instance(qc, topology, pattern, seed, router=router)
    record = result.to_dict()
    record["seconds"] = round(time.time() - t0, 3)
    return record


def plan_jobs(experiment: str, instances: int | None, topologies: list[str] | None, patterns: list[str] | None,
              done: set[str], sc4_iswap: bool, router: str = "pytket") -> list[Job]:
    spec = EXPERIMENTS[experiment]
    instances = instances or spec["instances"]
    jobs: list[Job] = []
    for pattern, sizes in spec["sizes"].items():
        if patterns and pattern not in patterns:
            continue
        for n in sizes:
            for name in spec["topologies"]:
                if topologies and name not in topologies:
                    continue
                if not get_topology(name, n).fits(n):
                    continue
                for seed in range(instances):
                    if job_key(pattern, n, name, seed) not in done:
                        jobs.append((pattern, n, name, seed, sc4_iswap, router))
    # largest circuits first so that the pool tail is short
    jobs.sort(key=lambda j: -j[1])
    return jobs


def run_experiment(experiment: str, instances: int | None = None, workers: int = 1,
                   topologies: list[str] | None = None, patterns: list[str] | None = None,
                   sc4_iswap: bool = False, router: str = "pytket") -> list[dict]:
    path = results_path(experiment, sc4_iswap, router)
    records = load_results(path)
    done = {job_key(r["pattern"], r["n"], r["topology"], r["seed"]) for r in records}
    jobs = plan_jobs(experiment, instances, topologies, patterns, done, sc4_iswap, router)
    print(f"[{experiment}/{router}] {len(records)} cached, {len(jobs)} to compile, {workers} worker(s) -> {path}", flush=True)
    if not jobs:
        return records
    t0 = time.time()
    completed = 0

    def handle(record: dict) -> None:
        nonlocal completed
        records.append(record)
        completed += 1
        if completed % 20 == 0 or completed == len(jobs):
            save_results(path, records)
            print(f"[{experiment}] {completed}/{len(jobs)} done, {time.time() - t0:.0f}s elapsed "
                  f"(last: {record['pattern']} n={record['n']} {record['topology']} "
                  f"D_FC={record['depth_fc']} D_H={record['depth_h']} {record['seconds']}s)", flush=True)

    if workers > 1:
        with mp.Pool(workers) as pool:
            for record in pool.imap_unordered(run_job, jobs, chunksize=1):
                handle(record)
    else:
        for job in jobs:
            handle(run_job(job))
    save_results(path, records)
    return records


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("experiments", nargs="*", choices=list(EXPERIMENTS),
                    help="default: all (a list default would be checked against the choices as one string)")
    ap.add_argument("--instances", type=int, default=None, help="instances per configuration (default: as in the paper)")
    ap.add_argument("--workers", type=int, default=max(1, mp.cpu_count() - 1))
    ap.add_argument("--topologies", nargs="*", default=None, choices=ALL_NAMES)
    ap.add_argument("--patterns", nargs="*", default=None, choices=list(PHASE_SIZES))
    ap.add_argument("--sc4-iswap", action="store_true", help="use the literal {Rz, Rx, iSWAP} gate set for SC_4")
    ap.add_argument("--router", choices=ROUTERS, default="pytket", help="placement/routing backend")
    args = ap.parse_args(argv)
    for experiment in args.experiments or list(EXPERIMENTS):
        run_experiment(experiment, args.instances, args.workers, args.topologies, args.patterns, args.sc4_iswap,
                       args.router)


if __name__ == "__main__":
    main()
