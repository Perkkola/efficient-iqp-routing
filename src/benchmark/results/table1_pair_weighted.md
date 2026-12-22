Error-weighted depth D_H (D_H/D_FC): two-qubit gate 1, single-qubit gate e1/e2, Rz 0, no idle charge.

|  Platform | Dense (n=32) | Sparse (n=32) | Local (n=32) | Rhg (n=90) |
|---|---|---|---|---|
| FC_1 | 61 (1.0×) | 42 (1.0×) | 31 (1.0×) | 22 (1.0×) |
| FC_2 | 62 (1.0×) | 43 (1.0×) | 32 (1.0×) | — |
| SC_1 | 66 (0.5×) | 50 (0.6×) | 0.11 (0.0×) | 38 (0.8×) |
| SC_2 | 71 (0.5×) | 54 (0.6×) | 0.27 (0.0×) | — |
| SC_3 | 62 (0.5×) | 47 (0.6×) | 0.051 (0.0×) | 36 (0.8×) |
| SC_4 | 62 (0.5×) | 47 (0.6×) | 0.072 (0.0×) | — |
| SC_5 | 74 (0.5×) | 57 (0.6×) | 0.2 (0.0×) | — |

Operating points relative to D*(p_eff, k=2), c=1 (weighted convention):
  dense  n=32   FC_1: p_eff=7.90e-04 D_FC=61 D_H=61 (1.0x) D*=9920 margin=+9859 -> potentially hard
  dense  n=32   FC_2: p_eff=4.00e-03 D_FC=62 D_H=62 (1.0x) D*=1554 margin=+1492 -> potentially hard
  dense  n=32   SC_1: p_eff=3.30e-03 D_FC=129 D_H=66 (0.5x) D*=1942 margin=+1876 -> potentially hard
  dense  n=32   SC_2: p_eff=6.00e-03 D_FC=139 D_H=71 (0.5x) D*=968 margin=+897 -> potentially hard
  dense  n=32   SC_3: p_eff=1.15e-02 D_FC=122 D_H=62 (0.5x) D*=450 margin=+388 -> potentially hard
  dense  n=32   SC_4: p_eff=1.94e-02 D_FC=122 D_H=62 (0.5x) D*=239 margin=+177 -> potentially hard
  dense  n=32   SC_5: p_eff=4.60e-02 D_FC=143 D_H=74 (0.5x) D*=82 margin=+8 -> potentially hard
  sparse n=32   FC_1: p_eff=7.90e-04 D_FC=42 D_H=42 (1.0x) D*=9920 margin=+9878 -> potentially hard
  sparse n=32   FC_2: p_eff=4.00e-03 D_FC=43 D_H=43 (1.0x) D*=1554 margin=+1511 -> potentially hard
  sparse n=32   SC_1: p_eff=3.30e-03 D_FC=90 D_H=50 (0.6x) D*=1942 margin=+1891 -> potentially hard
  sparse n=32   SC_2: p_eff=6.00e-03 D_FC=97 D_H=54 (0.6x) D*=968 margin=+914 -> potentially hard
  sparse n=32   SC_3: p_eff=1.15e-02 D_FC=85 D_H=47 (0.6x) D*=450 margin=+403 -> potentially hard
  sparse n=32   SC_4: p_eff=1.94e-02 D_FC=85 D_H=47 (0.6x) D*=239 margin=+191 -> potentially hard
  sparse n=32   SC_5: p_eff=4.60e-02 D_FC=100 D_H=57 (0.6x) D*=82 margin=+25 -> potentially hard
  local  n=32   FC_1: p_eff=7.90e-04 D_FC=31 D_H=31 (1.0x) D*=9920 margin=+9889 -> potentially hard
  local  n=32   FC_2: p_eff=4.00e-03 D_FC=32 D_H=32 (1.0x) D*=1554 margin=+1522 -> potentially hard
  local  n=32   SC_1: p_eff=3.30e-03 D_FC=69 D_H=0 (0.0x) D*=1942 margin=+1941 -> potentially hard
  local  n=32   SC_2: p_eff=6.00e-03 D_FC=79 D_H=0 (0.0x) D*=968 margin=+968 -> potentially hard
  local  n=32   SC_3: p_eff=1.15e-02 D_FC=62 D_H=0 (0.0x) D*=450 margin=+450 -> potentially hard
  local  n=32   SC_4: p_eff=1.94e-02 D_FC=62 D_H=0 (0.0x) D*=239 margin=+239 -> potentially hard
  local  n=32   SC_5: p_eff=4.60e-02 D_FC=74 D_H=0 (0.0x) D*=82 margin=+82 -> potentially hard
  rhg    n=90   FC_1: p_eff=7.90e-04 D_FC=22 D_H=22 (1.0x) D*=9920 margin=+9898 -> potentially hard
  rhg    n=90   SC_1: p_eff=3.30e-03 D_FC=48 D_H=38 (0.8x) D*=1942 margin=+1903 -> potentially hard
  rhg    n=90   SC_3: p_eff=1.15e-02 D_FC=44 D_H=36 (0.8x) D*=450 margin=+414 -> potentially hard
