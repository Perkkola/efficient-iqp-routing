Compiled depth D_H (D_H/D_FC); 'paper' columns quote Table I of arXiv:2604.12635v2.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 66 (1.0×) / paper 66 (1.0×) | 47 (1.0×) / paper 47 (1.0×) | 36 (1.0×) / paper 36 (1.0×) | 27 (1.0×) / paper 19 (1.0×) |
| FC_2 | 74 (1.0×) / paper 79 (1.0×) | 55 (1.0×) / paper 60 (1.0×) | 44 (1.0×) / paper 49 (1.0×) | — |
| SC_1 | 2028 (4.1×) / paper 1839 (3.7×) | 1118 (3.2×) / paper 1298 (3.7×) | 255 (1.0×) / paper 254 (1.0×) | 744 (3.9×) / paper 614 (5.3×) |
| SC_2 | 2148 (4.3×) / paper 3357 (6.8×) | 1222 (3.5×) / paper 1501 (4.3×) | 255 (1.0×) / paper 254 (1.0×) | — |
| SC_3 | 674 (3.6×) / paper 1028 (5.4×) | 505 (3.8×) / paper 679 (5.1×) | 99 (1.0×) / paper 99 (1.0×) | 336 (4.7×) / paper 550 (11.5×) |
| SC_4 | 724 (3.8×) / paper 922 (5.0×) | 433 (3.3×) / paper 542 (4.1×) | 99 (1.0×) / paper 96 (1.0×) | — |
| SC_5 | 2440 (5.6×) / paper 3148 (7.3×) | 1490 (4.9×) / paper 1837 (6.0×) | 254 (1.0×) / paper 254 (1.0×) | — |

RHG n=127 on SC_3: D_FC=78, D_H=523 (6.7×); paper D_FC=54, D_H=1128 (20.9×).

Operating points relative to D*(p_eff, k=2), c=1 (paper convention):
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=66 D_H=66 (1.0x) D*=9920 margin=+9854 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=74 D_H=74 (1.0x) D*=1554 margin=+1480 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=495 D_H=2028 (4.1x) D*=1942 margin=-86 -> simulatable [crossed by routing]
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=495 D_H=2148 (4.3x) D*=968 margin=-1180 -> simulatable [crossed by routing]
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=189 D_H=674 (3.6x) D*=450 margin=-224 -> simulatable [crossed by routing]
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=189 D_H=724 (3.8x) D*=239 margin=-486 -> simulatable [crossed by routing]
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=434 D_H=2440 (5.6x) D*=82 margin=-2358 -> simulatable
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=47 D_H=47 (1.0x) D*=9920 margin=+9873 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=55 D_H=55 (1.0x) D*=1554 margin=+1499 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=348 D_H=1118 (3.2x) D*=1942 margin=+823 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=348 D_H=1222 (3.5x) D*=968 margin=-253 -> simulatable [crossed by routing]
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=132 D_H=505 (3.8x) D*=450 margin=-54 -> simulatable [crossed by routing]
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=132 D_H=433 (3.3x) D*=239 margin=-194 -> simulatable [crossed by routing]
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=305 D_H=1490 (4.9x) D*=82 margin=-1408 -> simulatable
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=36 D_H=36 (1.0x) D*=9920 margin=+9884 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=44 D_H=44 (1.0x) D*=1554 margin=+1510 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=255 D_H=255 (1.0x) D*=1942 margin=+1687 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=255 D_H=255 (1.0x) D*=968 margin=+713 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=99 D_H=99 (1.0x) D*=450 margin=+351 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=99 D_H=99 (1.0x) D*=239 margin=+140 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=254 D_H=254 (1.0x) D*=82 margin=-172 -> simulatable
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=27 D_H=27 (1.0x) D*=9920 margin=+9893 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=191 D_H=744 (3.9x) D*=1942 margin=+1198 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=72 D_H=336 (4.7x) D*=450 margin=+115 -> potentially hard
  rhg    n=127  SC_3: p_eff=1.15e-02 D_FC=78 D_H=523 (6.7x) D*=450 margin=-73 -> simulatable [crossed by routing]
