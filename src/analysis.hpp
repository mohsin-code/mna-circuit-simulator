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
struct TranOpts {
    double h = 0, tstop = 0;              // h: fixed step, or the output grid and maximum step when adaptive
    bool trap = true;                     // trapezoidal (true) or backward Euler
    bool adapt = false;                   // local-truncation-error step control, lands on PWL corners
    bool raw = false;                     // adaptive only: return the accepted points instead of the k*h grid
    double reltol = 1e-3, abstol = 1e-6;
};
struct TranStats { int accepted = 0, rejected = 0, factorizations = 0; };
Table tran(const Circuit& c, const Mna& m, const TranOpts& o, const std::vector<Probe>& p, TranStats* stats = nullptr);
Table tran(const Circuit& c, const Mna& m, double h, double tstop, bool trapezoidal, const std::vector<Probe>& p);   // fixed step
std::vector<cd> poles(const Circuit& c, const Mna& m);                          // rad/s, sorted by magnitude
std::vector<cd> poles(const Eigen::MatrixXd& G, const Eigen::MatrixXd& C);      // same, for dense (e.g. reduced) matrices

// ---- sparse-solver statistics ----
struct LuStats {
    int n = 0, nodes = 0, branches = 0;
    long nnzG = 0, nnzC = 0, nnzA = 0;      // A = G + C
    long nnzL = -1, nnzU = -1;               // -1 when this Eigen version does not expose them
    double t_factor_ms = 0, t_solve_ms = 0;  // SparseLU analyze+factorize, mean of 10 solves
    double t_dense_ms = -1;                  // dense PartialPivLU factorization, -1 when n is too large to bother
};
LuStats lu_stats(const Circuit& c, const Mna& m);

// ---- model-order reduction ----
// Orthonormal basis of the Krylov space span{G^-1 b, (G^-1 C) G^-1 b, ...}; may return fewer than q columns.
Eigen::MatrixXd arnoldi(const SpMat& G, const SpMat& C, const Eigen::VectorXd& b, int q);
// First K Taylor coefficients of H(s) = l^T (G + sC)^-1 b about s = 0.
std::vector<double> moments(const SpMat& G, const SpMat& C, const Eigen::VectorXd& b, const Eigen::VectorXd& l, int K);

struct Rom {
    std::string method;                   // "prima" or "awe"
    int q = 0;                            // order actually achieved (can be below the request)
    double ortho_err = 0;                 // ||V^T V - I||_F, PRIMA only (NaN for AWE)
    std::vector<cd> poles;                // of the reduced model, rad/s
    bool stable = false;                  // all poles in the open left half plane
    std::vector<double> m_exact, m_rom;   // first moments of the full and reduced models
    Table resp;                           // freq, exact_mag, rom_mag, abs_err over the sweep
};
// Reduce the response from the AC sources to one probed signal. method: "prima" (congruence projection, Arnoldi basis)
// or "awe" (Pade [q-1/q] from 2q moments, frequency-scaled; ill-conditioned beyond q of about 8).
Rom reduce(const Circuit& c, const Mna& m, const std::string& method, int q, const Sweep& s, const Probe& out);
