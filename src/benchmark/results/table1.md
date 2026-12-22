Compiled depth D_H (D_H/D_FC); 'paper' columns quote Table I of arXiv:2604.12635v2.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 66 (1.0×) / paper 66 (1.0×) | 47 (1.0×) / paper 47 (1.0×) | 36 (1.0×) / paper 36 (1.0×) | 27 (1.0×) / paper 19 (1.0×) |
| FC_2 | 74 (1.0×) / paper 79 (1.0×) | 55 (1.0×) / paper 60 (1.0×) | 44 (1.0×) / paper 49 (1.0×) | — |
| SC_1 | 1833 (3.7×) / paper 1839 (3.7×) | 1242 (3.6×) / paper 1298 (3.7×) | 255 (1.0×) / paper 254 (1.0×) | 689 (3.6×) / paper 614 (5.3×) |
| SC_2 | 2537 (5.1×) / paper 3357 (6.8×) | 1365 (3.9×) / paper 1501 (4.3×) | 255 (1.0×) / paper 254 (1.0×) | — |
| SC_3 | 444 (2.3×) / paper 1028 (5.4×) | 628 (4.7×) / paper 679 (5.1×) | 99 (1.0×) / paper 99 (1.0×) | 524 (7.3×) / paper 550 (11.5×) |
| SC_4 | 808 (4.3×) / paper 922 (5.0×) | 490 (3.7×) / paper 542 (4.1×) | 99 (1.0×) / paper 96 (1.0×) | — |
| SC_5 | 3143 (7.2×) / paper 3148 (7.3×) | 1683 (5.5×) / paper 1837 (6.0×) | 254 (1.0×) / paper 254 (1.0×) | — |

RHG n=127 on SC_3: D_FC=78, D_H=892 (11.4×); paper D_FC=54, D_H=1128 (20.9×).

Operating points relative to D*(p_eff, k=2), c=1 (paper convention):
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=66 D_H=66 (1.0x) D*=9920 margin=+9854 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=74 D_H=74 (1.0x) D*=1554 margin=+1480 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=495 D_H=1833 (3.7x) D*=1942 margin=+109 -> potentially hard
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=495 D_H=2537 (5.1x) D*=968 margin=-1569 -> simulatable [crossed by routing]
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=189 D_H=444 (2.3x) D*=450 margin=+6 -> potentially hard
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=189 D_H=808 (4.3x) D*=239 margin=-569 -> simulatable [crossed by routing]
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=434 D_H=3143 (7.2x) D*=82 margin=-3061 -> simulatable
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=47 D_H=47 (1.0x) D*=9920 margin=+9873 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=55 D_H=55 (1.0x) D*=1554 margin=+1499 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=348 D_H=1242 (3.6x) D*=1942 margin=+700 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=348 D_H=1365 (3.9x) D*=968 margin=-397 -> simulatable [crossed by routing]
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=132 D_H=628 (4.7x) D*=450 margin=-178 -> simulatable [crossed by routing]
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=132 D_H=490 (3.7x) D*=239 margin=-251 -> simulatable [crossed by routing]
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=305 D_H=1683 (5.5x) D*=82 margin=-1601 -> simulatable
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=36 D_H=36 (1.0x) D*=9920 margin=+9884 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=44 D_H=44 (1.0x) D*=1554 margin=+1510 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=255 D_H=255 (1.0x) D*=1942 margin=+1687 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=255 D_H=255 (1.0x) D*=968 margin=+713 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=99 D_H=99 (1.0x) D*=450 margin=+351 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=99 D_H=99 (1.0x) D*=239 margin=+140 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=254 D_H=254 (1.0x) D*=82 margin=-172 -> simulatable
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=27 D_H=27 (1.0x) D*=9920 margin=+9893 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=191 D_H=689 (3.6x) D*=1942 margin=+1253 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=72 D_H=524 (7.3x) D*=450 margin=-74 -> simulatable [crossed by routing]
  rhg    n=127  SC_3: p_eff=1.15e-02 D_FC=78 D_H=892 (11.4x) D*=450 margin=-442 -> simulatable [crossed by routing]
