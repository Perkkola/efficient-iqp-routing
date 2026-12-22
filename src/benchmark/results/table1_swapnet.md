Compiled depth D_H (D_H/D_FC); 'paper' columns quote Table I of arXiv:2604.12635v2.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 66 (1.0×) / paper 66 (1.0×) | 47 (1.0×) / paper 47 (1.0×) | 36 (1.0×) / paper 36 (1.0×) | 27 (1.0×) / paper 19 (1.0×) |
| FC_2 | 74 (1.0×) / paper 79 (1.0×) | 55 (1.0×) / paper 60 (1.0×) | 44 (1.0×) / paper 49 (1.0×) | — |
| SC_1 | 327 (0.7×) / paper 1839 (3.7×) | 257 (0.7×) / paper 1298 (3.7×) | 255 (1.0×) / paper 254 (1.0×) | 312 (1.6×) / paper 614 (5.3×) |
| SC_2 | 327 (0.7×) / paper 3357 (6.8×) | 257 (0.7×) / paper 1501 (4.3×) | 255 (1.0×) / paper 254 (1.0×) | — |
| SC_3 | 134 (0.7×) / paper 1028 (5.4×) | 104 (0.8×) / paper 679 (5.1×) | 99 (1.0×) / paper 99 (1.0×) | 115 (1.6×) / paper 550 (11.5×) |
| SC_4 | 134 (0.7×) / paper 922 (5.0×) | 104 (0.8×) / paper 542 (4.1×) | 99 (1.0×) / paper 96 (1.0×) | — |
| SC_5 | 420 (1.0×) / paper 3148 (7.3×) | 319 (1.0×) / paper 1837 (6.0×) | 254 (1.0×) / paper 254 (1.0×) | — |

Operating points relative to D*(p_eff, k=2), c=1 (paper convention):
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=66 D_H=66 (1.0x) D*=9920 margin=+9854 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=74 D_H=74 (1.0x) D*=1554 margin=+1480 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=495 D_H=327 (0.7x) D*=1942 margin=+1615 -> potentially hard
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=495 D_H=327 (0.7x) D*=968 margin=+641 -> potentially hard
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=189 D_H=134 (0.7x) D*=450 margin=+316 -> potentially hard
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=189 D_H=134 (0.7x) D*=239 margin=+105 -> potentially hard
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=434 D_H=420 (1.0x) D*=82 margin=-338 -> simulatable
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=47 D_H=47 (1.0x) D*=9920 margin=+9873 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=55 D_H=55 (1.0x) D*=1554 margin=+1499 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=345 D_H=257 (0.7x) D*=1942 margin=+1684 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=345 D_H=257 (0.7x) D*=968 margin=+711 -> potentially hard
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=133 D_H=104 (0.8x) D*=450 margin=+346 -> potentially hard
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=133 D_H=104 (0.8x) D*=239 margin=+135 -> potentially hard
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=309 D_H=319 (1.0x) D*=82 margin=-237 -> simulatable
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=36 D_H=36 (1.0x) D*=9920 margin=+9884 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=44 D_H=44 (1.0x) D*=1554 margin=+1510 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=255 D_H=255 (1.0x) D*=1942 margin=+1687 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=255 D_H=255 (1.0x) D*=968 margin=+713 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=99 D_H=99 (1.0x) D*=450 margin=+351 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=99 D_H=99 (1.0x) D*=239 margin=+140 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=254 D_H=254 (1.0x) D*=82 margin=-172 -> simulatable
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=27 D_H=27 (1.0x) D*=9920 margin=+9893 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=191 D_H=312 (1.6x) D*=1942 margin=+1630 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=72 D_H=115 (1.6x) D*=450 margin=+335 -> potentially hard
