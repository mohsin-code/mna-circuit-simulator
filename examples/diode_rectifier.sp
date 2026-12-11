* Half-wave rectifier with smoothing capacitor, 5 V peak at 1 kHz
V1 in 0 SIN(0 5 1k)
D1 in out 1e-14 0.026
C1 out 0 10u
R1 out 0 1k
.print v(in) v(out)
.tran 5u 5m tr
