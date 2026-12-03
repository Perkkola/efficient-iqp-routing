"""Reproduction of the connectivity-aware noisy-IQP simulatability benchmark.

Reference: Placidi, Rinaldi, Fujii, Liu, "The Impact of Qubit Connectivity on
Quantum Advantage in Noisy IQP Circuits", arXiv:2604.12635v2.

Modules
-------
topologies    device / reference connectivity graphs, native gate sets, noise proxies
interactions  IQP interaction patterns (dense, sparse, local, RHG) and circuit builder
compile       pytket compilation producing the depths D_FC and D_H
simulability  the critical-depth boundary D*(p, k), margins, noise budgets, percolation
run_benchmark driver that produces results/*.json
plot          figures reproducing the paper's Figs. 2, 4 and 5 into plots/
"""
