* RC low-pass driven by a pulse: adaptive stepping lands on each PWL corner
V1 in 0 PWL(0 0 1u 0 1.01u 5 40u 5 40.01u 0 100u 0)
R1 in out 1k
C1 out 0 10n
.print v(out)
.tran 1u 100u tr adapt
