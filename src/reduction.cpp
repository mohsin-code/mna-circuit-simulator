// Model-order reduction: Arnoldi, moments, AWE (Pade) and PRIMA.
#include "analysis.hpp"
#include "analysis_internal.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <type_traits>
using namespace Eigen;

// ---------- model-order reduction ----------

MatrixXd arnoldi(const SpMat& G, const SpMat& C, const VectorXd& b, int q) {
    LuReal glu(G);
    q = std::min<int>(q, G.rows());
    MatrixXd V(G.rows(), q); int k = 0;
    VectorXd v = glu.solve(b);                      // Krylov start vector G^-1 b, operator G^-1 C
    for (; k < q; k++) {
        for (int pass = 0; pass < 2; pass++)        // Gram-Schmidt, twice for orthogonality
            for (int j = 0; j < k; j++) v -= V.col(j).dot(v) * V.col(j);
        double nv = v.norm();
        if (nv < 1e-12) break;                      // Krylov space exhausted
        V.col(k) = v / nv;
        v = glu.solve(C * V.col(k));
    }
    return V.leftCols(k);
}

// m_k = l^T (-G^-1 C)^k G^-1 b : the Taylor coefficients of H(s) = l^T (G + sC)^-1 b about s = 0.
template <class Mat>
static std::vector<double> moments_of(const Mat& G, const Mat& C, const VectorXd& b, const VectorXd& l, int K) {
    auto lu = [&]() { if constexpr (std::is_same_v<Mat, SpMat>) return LuReal(G); else return PartialPivLU<MatrixXd>(G); }();
    VectorXd r = lu.solve(b);
    std::vector<double> m;
    for (int k = 0; k < K; k++) { m.push_back(l.dot(r)); r = -lu.solve(VectorXd(C * r)); }
    return m;
}
std::vector<double> moments(const SpMat& G, const SpMat& C, const VectorXd& b, const VectorXd& l, int K) { return moments_of(G, C, b, l, K); }

static bool all_stable(const std::vector<cd>& p) {
    return std::all_of(p.begin(), p.end(), [](cd s) { return s.real() < 0; });
}

// AWE: Pade [q-1/q] from 2q moments, in the scaled variable s_hat = s / ks so the Hankel system stays conditioned.
struct Pade { std::vector<double> a, b; double ks; int q; };

static Pade awe_fit(const std::vector<double>& m, int q, double ks_fallback) {
    double ks = (m.size() > 1 && m[0] != 0 && m[1] != 0) ? std::abs(m[0] / m[1]) : ks_fallback;  // dominant-pole estimate
    std::vector<double> mh(m.size());
    for (size_t k = 0; k < m.size(); k++) mh[k] = m[k] * std::pow(ks, (double)k);
    for (; q >= 1; q--) {                          // drop the order until the Hankel system has full rank
        MatrixXd T(q, q); VectorXd rhs(q);
        for (int i = 0; i < q; i++) { rhs(i) = -mh[q + i]; for (int j = 1; j <= q; j++) T(i, j - 1) = mh[q + i - j]; }
        ColPivHouseholderQR<MatrixXd> qr(T);
        if (qr.rank() < q) continue;
        VectorXd bv = qr.solve(rhs);
        if (std::abs(bv(q - 1)) < 1e-14) continue;  // degenerate denominator
        Pade p; p.ks = ks; p.q = q; p.b.assign(1, 1.0);
        for (int j = 0; j < q; j++) p.b.push_back(bv(j));
        for (int k = 0; k < q; k++) { double a = 0; for (int j = 0; j <= k; j++) a += p.b[j] * mh[k - j]; p.a.push_back(a); }
        return p;
    }
    throw std::runtime_error("AWE: moments are degenerate (all zero?)");
}
static cd pade_eval(const Pade& p, double f) {
    cd s = cd(0, 2 * std::numbers::pi * f) / p.ks, n = 0, d = 0;
    for (int k = (int)p.a.size() - 1; k >= 0; k--) n = n * s + p.a[k];
    for (int k = (int)p.b.size() - 1; k >= 0; k--) d = d * s + p.b[k];
    return n / d;
}
static std::vector<cd> pade_poles(const Pade& p) {   // roots of 1 + b1 x + ... + bq x^q via the companion matrix, then x ks
    int q = p.q;
    MatrixXd Cm = MatrixXd::Zero(q, q);
    for (int i = 1; i < q; i++) Cm(i, i - 1) = 1;
    for (int i = 0; i < q; i++) Cm(i, q - 1) = -p.b[i] / p.b[q];   // monic: x^q + (b_{q-1}/b_q) x^{q-1} + ... + 1/b_q
    EigenSolver<MatrixXd> es(Cm);
    std::vector<cd> out;
    for (int i = 0; i < q; i++) out.push_back(es.eigenvalues()(i) * p.ks);
    std::sort(out.begin(), out.end(), [](cd x, cd y) { return std::abs(x) < std::abs(y); });
    return out;
}
static std::vector<double> pade_moments(const Pade& p, int K) {   // series of N/D, converted back to unscaled moments
    std::vector<double> c;
    for (int k = 0; k < K; k++) {
        double v = k < (int)p.a.size() ? p.a[k] : 0;
        for (int j = 1; j <= k && j < (int)p.b.size(); j++) v -= p.b[j] * c[k - j];
        c.push_back(v);
    }
    for (int k = 0; k < K; k++) c[k] /= std::pow(p.ks, (double)k);
    return c;
}

Rom reduce(const Circuit& c, const Mna& m, const std::string& method, int q, const Sweep& s, const Probe& out) {
    if (q < 1) throw std::runtime_error("reduction order must be >= 1");
    SpMat G = linearized(c, m);
    VectorXd b = sources(c, Src::AC), l = VectorXd::Unit(m.n, out.idx);
    if (b.isZero()) throw std::runtime_error("reduction needs a source with an AC value");
    Rom r; r.method = method; r.ortho_err = std::nan("");
    auto freqs = frequencies(s);
    std::function<cd(double)> model;
    int K;
    if (method == "prima") {
        MatrixXd V = arnoldi(G, m.C, b, q);
        r.q = (int)V.cols(); K = 2 * r.q;
        r.ortho_err = (V.transpose() * V - MatrixXd::Identity(r.q, r.q)).norm();
        MatrixXd Gr = V.transpose() * (G * V), Cr = V.transpose() * (m.C * V);
        VectorXd br = V.transpose() * b, lr = V.transpose() * l;
        r.poles = poles(Gr, Cr);
        r.m_exact = moments(G, m.C, b, l, K);
        r.m_rom = moments_of(Gr, Cr, br, lr, K);
        model = [=](double f) {
            MatrixXcd Ar = Gr.cast<cd>() + cd(0, 2 * std::numbers::pi * f) * Cr.cast<cd>();
            return (lr.cast<cd>().array() * Ar.partialPivLu().solve(br.cast<cd>()).array()).sum();
        };
    } else if (method == "awe") {
        std::vector<double> mom = moments(G, m.C, b, l, 2 * q);
        Pade p = awe_fit(mom, q, 2 * std::numbers::pi * std::max(s.f2, 1.0));
        r.q = p.q; K = 2 * p.q;
        mom.resize(K);
        r.m_exact = mom; r.m_rom = pade_moments(p, K); r.poles = pade_poles(p);
        model = [p](double f) { return pade_eval(p, f); };
    } else throw std::runtime_error("unknown reduction method '" + method + "' (use prima or awe)");
    r.stable = all_stable(r.poles);
    r.resp.cols = {"freq", "exact_mag", "rom_mag", "abs_err"};
    for (double f : freqs) {
        cd ex = solve_ac(G, m.C, b, f)(out.idx), rom = model(f);
        r.resp.rows.push_back({f, std::abs(ex), std::abs(rom), std::abs(ex - rom)});
    }
    return r;
}
