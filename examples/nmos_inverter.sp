* NMOS inverter with resistive load: voltage transfer curve
Vdd vdd 0 DC 3
Vin in 0 DC 0
Rd vdd out 10k
M1 out in 0 1m 0.5
.print v(out)
.dc vin 0 3 0.1
