// Analyses. Each returns data and does no I/O.
#pragma once
#include <string>
#include <vector>

#include <Eigen/Dense>
#include "mna.hpp"

struct Table {
    std::vector<std::string> cols;
    std::vector<std::vector<double>> rows;
    const std::vector<double> column(const std::string& name) const;   // throws if absent
};

struct Probe { std::string label; int idx; };   // idx = row in the solution vector

// "v(out)" -> node voltage, "i(v1)" -> branch current of a V/L/E element. Empty list -> sensible default.
std::vector<Probe> resolve(const Circuit& c, const std::vector<std::string>& specs, bool all_if_small = false);

struct Sweep { std::string kind = "lin"; int n = 1; double f1 = 0, f2 = 0; };   // .ac sweep: lin | dec

Eigen::VectorXd op(const Circuit& c, const Mna& m);                              // DC operating point (full solution)
Table dc(const Circuit& c, const Mna& m, const std::string& src, double start, double stop, double step, const std::vector<Probe>& p);
Table ac(const Circuit& c, const Mna& m, const Sweep& s, const std::vector<Probe>& p);   // columns: freq, <label>_mag, <label>_deg
Table tran(const Circuit& c, const Mna& m, double h, double tstop, bool trapezoidal, const std::vector<Probe>& p);
std::vector<cd> poles(const Circuit& c, const Mna& m);                          // rad/s, sorted by magnitude
// PRIMA order-q reduction; compares the reduced and exact AC response of one node. Columns: freq, exact_mag, rom_mag, abs_err.
Table prima(const Circuit& c, const Mna& m, int q, const Sweep& s, const Probe& out);
