Compiled depth D_H (D_H/D_FC); 'paper' columns quote Table I of arXiv:2604.12635v2.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 66 (1.0×) / paper 66 (1.0×) | 47 (1.0×) / paper 47 (1.0×) | 36 (1.0×) / paper 36 (1.0×) | 27 (1.0×) / paper 19 (1.0×) |
| FC_2 | 74 (1.0×) / paper 79 (1.0×) | 55 (1.0×) / paper 60 (1.0×) | 44 (1.0×) / paper 49 (1.0×) | — |
| SC_1 | 1833 (3.7×) / paper 1839 (3.7×) | 1326 (3.8×) / paper 1298 (3.7×) | 255 (1.0×) / paper 254 (1.0×) | 689 (3.6×) / paper 614 (5.3×) |
| SC_2 | 3358 (6.8×) / paper 3357 (6.8×) | 1428 (4.1×) / paper 1501 (4.3×) | 255 (1.0×) / paper 254 (1.0×) | — |
| SC_3 | 444 (2.3×) / paper 1028 (5.4×) | 680 (5.1×) / paper 679 (5.1×) | 99 (1.0×) / paper 99 (1.0×) | 638 (8.9×) / paper 550 (11.5×) |
| SC_4 | 933 (4.9×) / paper 922 (5.0×) | 550 (4.2×) / paper 542 (4.1×) | 99 (1.0×) / paper 96 (1.0×) | — |
| SC_5 | 3221 (7.4×) / paper 3148 (7.3×) | 1794 (5.9×) / paper 1837 (6.0×) | 254 (1.0×) / paper 254 (1.0×) | — |

RHG n=127 on SC_3: D_FC=78, D_H=892 (11.4×); paper D_FC=54, D_H=1128 (20.9×).

Operating points relative to D*(p_eff, k=2), c=1:
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=66 D_H=66 (1.0x) D*=9920 margin=+9854 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=74 D_H=74 (1.0x) D*=1554 margin=+1480 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=495 D_H=1833 (3.7x) D*=1942 margin=+109 -> potentially hard
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=495 D_H=3358 (6.8x) D*=968 margin=-2390 -> simulatable [crossed by routing]
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=189 D_H=444 (2.3x) D*=450 margin=+6 -> potentially hard
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=189 D_H=933 (4.9x) D*=239 margin=-694 -> simulatable [crossed by routing]
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=434 D_H=3221 (7.4x) D*=82 margin=-3139 -> simulatable
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=47 D_H=47 (1.0x) D*=9920 margin=+9873 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=55 D_H=55 (1.0x) D*=1554 margin=+1499 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=348 D_H=1326 (3.8x) D*=1942 margin=+616 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=348 D_H=1428 (4.1x) D*=968 margin=-460 -> simulatable [crossed by routing]
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=132 D_H=680 (5.1x) D*=450 margin=-229 -> simulatable [crossed by routing]
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=132 D_H=550 (4.2x) D*=239 margin=-311 -> simulatable [crossed by routing]
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=305 D_H=1794 (5.9x) D*=82 margin=-1712 -> simulatable
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=36 D_H=36 (1.0x) D*=9920 margin=+9884 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=44 D_H=44 (1.0x) D*=1554 margin=+1510 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=255 D_H=255 (1.0x) D*=1942 margin=+1687 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=255 D_H=255 (1.0x) D*=968 margin=+713 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=99 D_H=99 (1.0x) D*=450 margin=+351 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=99 D_H=99 (1.0x) D*=239 margin=+140 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=254 D_H=254 (1.0x) D*=82 margin=-172 -> simulatable
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=27 D_H=27 (1.0x) D*=9920 margin=+9893 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=191 D_H=689 (3.6x) D*=1942 margin=+1253 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=72 D_H=638 (8.9x) D*=450 margin=-188 -> simulatable [crossed by routing]
  rhg    n=127  SC_3: p_eff=1.15e-02 D_FC=78 D_H=892 (11.4x) D*=450 margin=-442 -> simulatable [crossed by routing]
