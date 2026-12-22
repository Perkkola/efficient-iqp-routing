Error-weighted depth D_H (D_H/D_FC): two-qubit gate 1, single-qubit gate e1/e2, Rz 0, no idle charge.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 61 (1.0×) | 42 (1.0×) | 31 (1.0×) | 22 (1.0×) |
| FC_2 | 62 (1.0×) | 43 (1.0×) | 32 (1.0×) | — |
| SC_1 | 106 (0.8×) | 83 (0.9×) | 69 (1.0×) | 107 (2.3×) |
| SC_2 | 122 (0.9×) | 95 (1.0×) | 79 (1.0×) | — |
| SC_3 | 96 (0.8×) | 75 (0.9×) | 62 (1.0×) | 97 (2.2×) |
| SC_4 | 96 (0.8×) | 75 (0.9×) | 62 (1.0×) | — |
| SC_5 | 115 (0.8×) | 90 (0.9×) | 74 (1.0×) | — |

Operating points relative to D*(p_eff, k=2), c=1 (weighted convention):
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=61 D_H=61 (1.0x) D*=9920 margin=+9859 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=62 D_H=62 (1.0x) D*=1554 margin=+1492 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=129 D_H=106 (0.8x) D*=1942 margin=+1835 -> potentially hard
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=139 D_H=122 (0.9x) D*=968 margin=+846 -> potentially hard
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=122 D_H=96 (0.8x) D*=450 margin=+354 -> potentially hard
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=122 D_H=96 (0.8x) D*=239 margin=+143 -> potentially hard
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=143 D_H=115 (0.8x) D*=82 margin=-33 -> simulatable
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=42 D_H=42 (1.0x) D*=9920 margin=+9878 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=43 D_H=43 (1.0x) D*=1554 margin=+1511 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=90 D_H=83 (0.9x) D*=1942 margin=+1858 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=97 D_H=95 (1.0x) D*=968 margin=+873 -> potentially hard
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=85 D_H=75 (0.9x) D*=450 margin=+375 -> potentially hard
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=85 D_H=75 (0.9x) D*=239 margin=+164 -> potentially hard
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=100 D_H=90 (0.9x) D*=82 margin=-8 -> simulatable
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=31 D_H=31 (1.0x) D*=9920 margin=+9889 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=32 D_H=32 (1.0x) D*=1554 margin=+1522 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=69 D_H=69 (1.0x) D*=1942 margin=+1873 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=79 D_H=79 (1.0x) D*=968 margin=+889 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=62 D_H=62 (1.0x) D*=450 margin=+388 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=62 D_H=62 (1.0x) D*=239 margin=+177 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=74 D_H=74 (1.0x) D*=82 margin=+8 -> potentially hard
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=22 D_H=22 (1.0x) D*=9920 margin=+9898 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=48 D_H=107 (2.3x) D*=1942 margin=+1834 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=44 D_H=97 (2.2x) D*=450 margin=+353 -> potentially hard
