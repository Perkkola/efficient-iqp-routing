"""Numbers reported in the paper (arXiv:2604.12635v2), used to check the reproduction.

TABLE_I  compiled depth D_H, Table I (means over twenty instances, n=32 for
         dense/sparse/local and n=90 for RHG) and the native fully connected
         baselines D_FC read from the Fig. 4 legends.
"""

# (D_FC, D_H) per platform and pattern; None where the platform is too small.
TABLE_I: dict[str, dict[str, tuple[int, int] | None]] = {
    "FC_1": {"dense": (66, 66), "sparse": (47, 47), "local": (36, 36), "rhg": (19, 19)},
    "FC_2": {"dense": (79, 79), "sparse": (60, 60), "local": (49, 49), "rhg": None},
    "SC_1": {"dense": (494, 1839), "sparse": (351, 1298), "local": (254, 254), "rhg": (116, 614)},
    "SC_2": {"dense": (494, 3357), "sparse": (351, 1501), "local": (254, 254), "rhg": None},
    "SC_3": {"dense": (189, 1028), "sparse": (134, 679), "local": (99, 99), "rhg": (48, 550)},
    "SC_4": {"dense": (186, 922), "sparse": (131, 542), "local": (96, 96), "rhg": None},
    "SC_5": {"dense": (434, 3148), "sparse": (308, 1837), "local": (254, 254), "rhg": None},
}
RHG_127_SC_3 = (54, 1128)  # Sec. IV-A.2c, 20.9x overhead

# Efficiencies quoted in Sec. IV-B.2 for the RHG pattern.
RHG_EFFICIENCY = {90: {"FC_1": 1.0, "SC_1": 0.189, "SC_3": 0.087}, 127: {"SC_3": 0.048}}
