* RC low-pass filter, corner at 1/(2*pi*R*C) = 159 Hz
V1 in 0 AC 1
R1 in out 1k
C1 out 0 1u
.print v(out)
.ac dec 20 1 100k
.poles
