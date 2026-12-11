* 8-stage RC ladder: reduce to a low-order model and compare methods
V1 n0 0 AC 1
R1 n0 n1 1k
C1 n1 0 1n
R2 n1 n2 1k
C2 n2 0 1n
R3 n2 n3 1k
C3 n3 0 1n
R4 n3 n4 1k
C4 n4 0 1n
R5 n4 n5 1k
C5 n5 0 1n
R6 n5 n6 1k
C6 n6 0 1n
R7 n6 n7 1k
C7 n7 0 1n
R8 n7 n8 1k
C8 n8 0 1n
.print v(n8)
.ac dec 20 1k 100Meg
.reduce prima 4
.reduce awe 3
