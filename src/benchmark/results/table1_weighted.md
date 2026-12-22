Error-weighted depth D_H (D_H/D_FC): two-qubit gate 1, single-qubit gate e1/e2, Rz 0, no idle charge.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 61 (1.0×) | 42 (1.0×) | 31 (1.0×) | 22 (1.0×) |
| FC_2 | 62 (1.0×) | 43 (1.0×) | 32 (1.0×) | — |
| SC_1 | 520 (4.0×) | 373 (4.2×) | 69 (1.0×) | 218 (4.6×) |
| SC_2 | 854 (6.1×) | 468 (4.9×) | 79 (1.0×) | — |
| SC_3 | 310 (2.5×) | 548 (6.5×) | 62 (1.0×) | 453 (10.3×) |
| SC_4 | 661 (5.4×) | 409 (4.8×) | 62 (1.0×) | — |
| SC_5 | 992 (6.9×) | 532 (5.4×) | 74 (1.0×) | — |

RHG n=127 on SC_3: D_FC=48, D_H=769 (16.0×).

Operating points relative to D*(p_eff, k=2), c=1 (weighted convention):
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=61 D_H=61 (1.0x) D*=9920 margin=+9859 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=62 D_H=62 (1.0x) D*=1554 margin=+1492 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=129 D_H=520 (4.0x) D*=1942 margin=+1421 -> potentially hard
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=139 D_H=854 (6.1x) D*=968 margin=+115 -> potentially hard
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=122 D_H=310 (2.5x) D*=450 margin=+140 -> potentially hard
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=122 D_H=661 (5.4x) D*=239 margin=-422 -> simulatable [crossed by routing]
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=143 D_H=992 (6.9x) D*=82 margin=-910 -> simulatable
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=42 D_H=42 (1.0x) D*=9920 margin=+9878 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=43 D_H=43 (1.0x) D*=1554 margin=+1511 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=89 D_H=373 (4.2x) D*=1942 margin=+1568 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=96 D_H=468 (4.9x) D*=968 margin=+500 -> potentially hard
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=84 D_H=548 (6.5x) D*=450 margin=-97 -> simulatable [crossed by routing]
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=84 D_H=409 (4.8x) D*=239 margin=-170 -> simulatable [crossed by routing]
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=99 D_H=532 (5.4x) D*=82 margin=-450 -> simulatable
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=31 D_H=31 (1.0x) D*=9920 margin=+9889 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=32 D_H=32 (1.0x) D*=1554 margin=+1522 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=69 D_H=69 (1.0x) D*=1942 margin=+1873 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=79 D_H=79 (1.0x) D*=968 margin=+889 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=62 D_H=62 (1.0x) D*=450 margin=+388 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=62 D_H=62 (1.0x) D*=239 margin=+177 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=74 D_H=74 (1.0x) D*=82 margin=+8 -> potentially hard
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=22 D_H=22 (1.0x) D*=9920 margin=+9898 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=48 D_H=218 (4.6x) D*=1942 margin=+1723 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=44 D_H=453 (10.3x) D*=450 margin=-3 -> simulatable [crossed by routing]
  rhg    n=127  SC_3: p_eff=1.15e-02 D_FC=48 D_H=769 (16.0x) D*=450 margin=-319 -> simulatable [crossed by routing]
