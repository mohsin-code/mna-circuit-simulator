# mna-sim

A small SPICE-style circuit simulator in C++20, built on Modified Nodal Analysis (MNA) with sparse linear algebra ([Eigen](https://eigen.tuxfamily.org/)). It reads a netlist and runs DC, AC, transient, pole and model-order-reduction analyses.

## Features

- **Elements:** resistor, capacitor, inductor, independent V/I sources (`DC`, `AC`, `SIN`, `PWL`), VCVS, VCCS, diode, NMOS (square-law), and `B` polynomial current sources (`I = sum of coef * V(a)^p * V(b)^q ...`).
- **Analyses:**
  - `.op` DC operating point (damped Newton-Raphson for nonlinear circuits)
  - `.dc` source sweep, warm-starting Newton from the previous point
  - `.ac` linear or per-decade sweep. Nonlinear devices are linearized at the operating point.
  - `.tran` backward Euler or trapezoidal. Linear circuits are factored once. With `adapt`, the step follows the local truncation error, lands exactly on PWL corners and reuses the factorization while the step is unchanged.
  - `.stats` unknowns, nonzeros of G, C and G+C, LU fill-in, and sparse versus dense factorization time
  - `.poles` from the generalized eigenproblem
  - `.reduce prima|awe q` model-order reduction (`.prima q` is shorthand for `.reduce prima q`). Reports the order reached, the reduced model's poles with a stable/unstable verdict, exact versus reduced moments, and for PRIMA the orthogonality error of the projection basis. Writes the exact and reduced responses to CSV.
- **Netlist:** named nodes (`0` or `gnd` is ground), SPICE unit suffixes (`k`, `Meg`, `u`, `pF`, ...), `.print v(node) i(vsource)` probes, `*` comments.
- **Sparse:** all solves use `Eigen::SparseLU`. A 1000-stage RC ladder is part of the test suite.

## Build

Needs a C++20 compiler and Eigen 3.3+ (`apt install libeigen3-dev`, `brew install eigen`, or point `-DEIGEN3_INCLUDE_DIR` at the headers).

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

Without CMake:

```
g++ -std=c++20 -O2 -I<eigen> -Isrc src/*.cpp -o sim
```

## Usage

```
sim netlist.sp [-o outdir]
```

Each analysis in the netlist runs in order. Results go to CSV files in `outdir` (`ac.csv`, `dc.csv`, `tran.csv`, `reduce_prima.csv`, `reduce_awe.csv`). Operating points and poles print to the terminal. With no analysis directive, `.op` runs.

```
sim examples/rc_lowpass.sp -o out
sim examples/diode_rectifier.sp -o out
```

## Netlist reference

```
R1 in out 1k                  * R, C, L:  name n1 n2 value
V1 in 0 DC 1 AC 1             * sources: DC x, AC x, SIN(offset amp freq), PWL(t1 v1 t2 v2 ...)
I1 0 n 1m                     * current flows n1 -> n2 through the source
E1 out 0 inp inn 1e5          * VCVS: out+ out- ctrl+ ctrl- gain
G1 out 0 inp inn 2m           * VCCS: out+ out- ctrl+ ctrl- gm  (gm*(Vc+ - Vc-) flows out+ -> out-)
D1 anode cathode [Is [nVt]]   * defaults 1e-14, 0.026
M1 drain gate source beta Vt  * NMOS: cutoff, triode, saturation; drain/source swap if Vds < 0
B1 n+ n- poly 2m a^3*b^2 -1m b   * current n+ -> n- = sum of coef * node^power terms (power defaults to 1)

.op
.dc vin 0 3 0.1               * sweep a V or I source
.ac dec 20 1 100k             * or: .ac lin 100 1k 10k
.tran 1u 5m [be|tr]           * step stop; default trapezoidal
.tran 1u 5m tr adapt reltol=1e-3 abstol=1e-6 raw   * adaptive: step is the maximum and the output grid; raw = accepted points
.stats                        * sparsity, LU fill-in and factor timing
.poles
.reduce prima 4              * model reduction to order 4; needs an .ac line before it for the frequency range
.reduce awe 3                * AWE: Pade [2/3] from 6 moments; also .prima 4 as shorthand
.print v(out) i(v1)           * signals written to the CSV files
```

## Layout

| File | Role |
|---|---|
| `src/netlist.*` | Netlist data model, value parsing, parser |
| `src/mna.*` | Assembles G and C from the devices, source vectors, sparse LU wrapper, Newton solver |
| `src/devices.*` | The `Device` class hierarchy (resistor, capacitor, inductor, V/I sources, VCVS, VCCS, diode, NMOS, polynomial source) and the netlist-letter registry |
| `src/analysis.hpp` | Public interface of all analyses. They return data and do no I/O. |
| `src/analysis_basic.cpp` | `op`, `dc`, `ac`, `poles`, probe resolution |
| `src/transient.cpp` | `tran`: fixed step and adaptive step control |
| `src/reduction.cpp` | `arnoldi`, `moments`, AWE, PRIMA, `reduce` |
| `src/stats.cpp` | `lu_stats`: sparsity, fill-in, timing |
| `src/report.*` | Everything the command line prints or writes (CSV, tables) |
| `src/main.cpp` | Argument parsing and directive dispatch |
| `tests/test_sim.cpp` | Tests with inline netlists, each checked against a hand-derived answer |
| `examples/` | Small demo netlists |

## Adding a device

Every element is a subclass of `Device` (`src/devices.hpp`). A device stamps itself into G and C (`stamp`), adds to the source vector (`source`), and, if nonlinear, evaluates its currents and Jacobian (`eval`). To add one, write the class in `src/devices.cpp` and add one line to the registry that maps its netlist letter to a constructor. The parser, matrix assembly and Newton solver need no changes.

## Tests

`ctest` runs 58 checks, including: resistor divider, VCCS/VCVS, op-amp with finite gain, diode and NMOS (triode and saturation) operating points, small-signal gain of an NMOS amplifier, RC pole, series-RLC resonance (Q), RC -3 dB corner, RC ramp response (e^-1) with backward Euler at first order and trapezoidal at second order, sine steady-state amplitude, `.dc` sweeps, AWE poles and response on one- and two-pole RC circuits (including the rank-deficient case), PRIMA orthogonality, stability, moment matching and exactness at full order, AWE matching 2q moments, polynomial sources (DC, Newton and small-signal), adaptive stepping (accuracy, step count, factorization reuse, landing exactly on a PWL corner, sine and diode circuits), `.stats` counts on a tridiagonal ladder, and a 1000-stage sparse ladder.

## Limits

- `.poles` and `.reduce` use dense linear algebra, which is fine up to a few thousand unknowns.
- The NMOS model has no channel-length modulation or body effect.
- `.reduce` reduces the response of the first probed node.
- AWE is ill-conditioned for large orders (keep q below about 8). PRIMA has no such limit and keeps the reduced model passive.
- The stability guarantee for PRIMA holds for RLC networks. Circuits with controlled sources or linearized devices can have unstable reduced models.
