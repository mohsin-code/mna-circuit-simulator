#include "analysis.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <type_traits>

using namespace Eigen;

const std::vector<double> Table::column(const std::string& name) const {
    auto it = std::find(cols.begin(), cols.end(), name);
    if (it == cols.end()) throw std::runtime_error("no column " + name);
    size_t j = it - cols.begin();
    std::vector<double> out;
    for (auto& r : rows) out.push_back(r[j]);
    return out;
}

std::vector<Probe> resolve(const Circuit& c, const std::vector<std::string>& specs, bool all_if_small) {
    std::vector<Probe> out;
    for (auto& s : specs) {
        size_t lp = s.find('('), rp = s.find(')');
        if (lp == std::string::npos || rp == std::string::npos || rp < lp) throw std::runtime_error("bad probe: " + s);
        std::string kind = s.substr(0, lp), name = s.substr(lp + 1, rp - lp - 1);
        if (kind == "v") {
            auto it = c.id.find(name);
            if (it == c.id.end() || it->second == 0) throw std::runtime_error("unknown node in probe " + s);
            out.push_back({s, it->second - 1});
        } else if (kind == "i") {
            const Element* e = c.find(name);
            if (!e || !e->br) throw std::runtime_error("probe " + s + ": only V, L and E elements have branch currents");
            out.push_back({s, c.nodes + e->br - 1});
        } else throw std::runtime_error("bad probe: " + s);
    }
    if (out.empty()) {  // default: every node if few, otherwise the last one
        int from = (all_if_small && c.nodes <= 12) ? 1 : c.nodes;
        for (int i = from; i <= c.nodes; i++) out.push_back({"v(" + c.names[i] + ")", i - 1});
    }
    return out;
}

VectorXd op(const Circuit& c, const Mna& m) {
    VectorXd x = VectorXd::Zero(m.n), b = sources(c, Src::DC);
    if (!c.nonlinear()) return LuReal(m.G).solve(b);
    if (newton(c, m.G, b, x) < 0) throw std::runtime_error("operating point did not converge");
    return x;
}

// Small-signal G: G plus the device Jacobian at the operating point (nonlinear circuits only).
static SpMat linearized(const Circuit& c, const Mna& m) {
    if (!c.nonlinear()) return m.G;
    VectorXd x = op(c, m), f; SpMat J;
    nl_eval(c, x, f, J);
    return m.G + J;
}

Table dc(const Circuit& c, const Mna& m, const std::string& src, double start, double stop, double step, const std::vector<Probe>& p) {
    Circuit cc = c;  // sweep a private copy of the source
    Element* e = nullptr;
    for (auto& el : cc.elems) if (el.name == lower(src) && (el.type == 'V' || el.type == 'I')) e = &el;
    if (!e) throw std::runtime_error(".dc: no V or I source named " + src);
    if (step == 0 || (stop - start) * step < 0) throw std::runtime_error(".dc: bad step");
    Table t; t.cols.push_back(lower(src));
    for (auto& pr : p) t.cols.push_back(pr.label);
    VectorXd x = VectorXd::Zero(m.n);
    int npts = (int)std::floor((stop - start) / step + 1e-9) + 1;
    for (int i = 0; i < npts; i++) {
        double v = start + i * step;
        e->w = Wave{}; e->w.dc = v;
        VectorXd b = sources(cc, Src::DC);
        if (!c.nonlinear()) x = LuReal(m.G).solve(b);
        else if (newton(cc, m.G, b, x) < 0) throw std::runtime_error(".dc: Newton failed at " + std::to_string(v));  // warm start from previous point
        std::vector<double> row{v};
        for (auto& pr : p) row.push_back(x(pr.idx));
        t.rows.push_back(row);
    }
    return t;
}

static std::vector<double> frequencies(const Sweep& s) {
    std::vector<double> f;
    if (s.n < 1) throw std::runtime_error("sweep needs at least 1 point");
    if (s.kind == "dec") {
        if (s.f1 <= 0 || s.f2 < s.f1) throw std::runtime_error(".ac dec needs 0 < f1 <= f2");
        for (int i = 0;; i++) { double v = s.f1 * std::pow(10.0, double(i) / s.n); if (v > s.f2 * (1 + 1e-9)) break; f.push_back(v); }
    } else {
        for (int i = 0; i < s.n; i++) f.push_back(s.n == 1 ? s.f1 : s.f1 + (s.f2 - s.f1) * i / (s.n - 1));
    }
    return f;
}

static VectorXcd solve_ac(const SpMat& G, const SpMat& C, const VectorXd& b, double f) {
    SparseMatrix<cd> A = G.cast<cd>() + cd(0, 2 * std::numbers::pi * f) * C.cast<cd>();
    A.makeCompressed();
    SparseLU<SparseMatrix<cd>> lu(A);
    if (lu.info() != Success) throw std::runtime_error("singular matrix at f=" + std::to_string(f));
    return lu.solve(b.cast<cd>());
}

Table ac(const Circuit& c, const Mna& m, const Sweep& s, const std::vector<Probe>& p) {
    SpMat G = linearized(c, m);
    VectorXd b = sources(c, Src::AC);
    Table t; t.cols.push_back("freq");
    for (auto& pr : p) { t.cols.push_back(pr.label + "_mag"); t.cols.push_back(pr.label + "_deg"); }
    for (double f : frequencies(s)) {
        VectorXcd x = solve_ac(G, m.C, b, f);
        std::vector<double> row{f};
        for (auto& pr : p) { row.push_back(std::abs(x(pr.idx))); row.push_back(std::arg(x(pr.idx)) * 180 / std::numbers::pi); }
        t.rows.push_back(row);
    }
    return t;
}

// Transient analysis. Fixed step by default; with o.adapt the step follows the local truncation error (LTE),
// lands exactly on PWL corners, and restarts with a backward-Euler step after each corner.
Table tran(const Circuit& c, const Mna& m, const TranOpts& o, const std::vector<Probe>& p, TranStats* stats) {
    if (o.h <= 0 || o.tstop <= 0 || o.tstop < o.h) throw std::runtime_error("bad .tran step/stop");
    TranStats local; TranStats& st = stats ? *stats : local;
    st = TranStats{};
    const bool lin = !c.nonlinear();
    VectorXd x = op(c, m);                                  // start from the DC operating point (C open, L short)

    std::unique_ptr<LuReal> lu; double lu_h = -1; bool lu_trap = false;   // linear circuits: factor only when (h, method) changes
    // One step from (t, xp) to t+h. BE: A x + f(x) = b + (C/h) xp.  TR: A x + f(x) = b + bprev + (2C/h - G) xp - f(xp).
    auto step = [&](const VectorXd& xp, const VectorXd& bprev, const VectorXd& b, double h, bool trap, VectorXd& xn) {
        double a = trap ? 2.0 / h : 1.0 / h;
        VectorXd f; SpMat J;
        nl_eval(c, xp, f, J);
        VectorXd r = trap ? VectorXd(b + bprev + (a * m.C - m.G) * xp - f) : VectorXd(b + a * (m.C * xp));
        if (lin) {
            if (!lu || lu_h != h || lu_trap != trap) { lu = std::make_unique<LuReal>(SpMat(m.G + a * m.C)); lu_h = h; lu_trap = trap; st.factorizations++; }
            xn = lu->solve(r);
            return true;
        }
        xn = xp; st.factorizations++;
        return newton(c, SpMat(m.G + a * m.C), r, xn) >= 0;
    };

    Table t; t.cols.push_back("time");
    for (auto& pr : p) t.cols.push_back(pr.label);
    std::vector<std::vector<double>> raw;                   // every accepted point
    auto emit = [&](double tm) { std::vector<double> row{tm}; for (auto& pr : p) row.push_back(x(pr.idx)); raw.push_back(row); };
    emit(0);
    VectorXd bprev = sources(c, Src::Time, 0);

    if (!o.adapt) {
        int N = (int)std::llround(o.tstop / o.h);
        for (int k = 1; k <= N; k++) {
            double tm = k * o.h; VectorXd b = sources(c, Src::Time, tm), xn;
            if (!step(x, bprev, b, o.h, o.trap, xn)) throw std::runtime_error("Newton failed at t=" + std::to_string(tm));
            x = xn; bprev = b; st.accepted++; emit(tm);
        }
        t.rows = raw;
        return t;
    }

    // ---- adaptive stepping ----
    double hmax = o.h, hmin = 1e-12 * o.tstop;
    std::vector<double> bp;                                 // PWL corners inside (0, tstop), then tstop
    for (auto& e : c.elems) {
        if (e.type == 'V' || e.type == 'I') for (double tb : e.w.breaks()) if (tb > hmin && tb < o.tstop - hmin) bp.push_back(tb);
        if ((e.type == 'V' || e.type == 'I') && e.w.sine && e.w.freq > 0) hmax = std::min(hmax, 1.0 / (20 * e.w.freq));
    }
    std::sort(bp.begin(), bp.end()); bp.push_back(o.tstop);
    struct Pt { double t; VectorXd x; };
    std::vector<Pt> hist{{0.0, x}};                         // accepted points since the last corner, newest last, at most 3
    double h0 = hmax / 1000, h = h0, tm = 0;
    bool restart = true;                                    // first step after t=0 or a corner uses backward Euler
    long guard = 0;
    while (tm < o.tstop * (1 - 1e-14)) {
        if (++guard > 20000000) throw std::runtime_error(".tran: too many steps");
        h = std::min(h, hmax);
        double nb = *std::upper_bound(bp.begin(), bp.end(), tm + hmin);
        double hs = h; bool land = false;
        if (tm + hs >= nb - hmin) { hs = nb - tm; land = true; }
        bool trap = o.trap && !restart;
        VectorXd b = sources(c, Src::Time, tm + hs), xn;
        bool ok = step(x, bprev, b, hs, trap, xn);
        double err = 0; bool checked = false;
        if (ok && hist.size() >= (trap ? 3u : 2u)) {        // predictor through past points; |x - xP| gives the LTE
            const Pt& p0 = hist[hist.size() - 1]; const Pt& p1 = hist[hist.size() - 2];
            double tn = tm + hs, h1 = p0.t - p1.t, coef;
            VectorXd xP;
            if (trap) {
                const Pt& p2 = hist[hist.size() - 3];
                double h2 = p1.t - p2.t;
                double l0 = (tn - p1.t) * (tn - p2.t) / ((p0.t - p1.t) * (p0.t - p2.t));
                double l1 = (tn - p0.t) * (tn - p2.t) / ((p1.t - p0.t) * (p1.t - p2.t));
                double l2 = (tn - p0.t) * (tn - p1.t) / ((p2.t - p0.t) * (p2.t - p1.t));
                xP = l0 * p0.x + l1 * p1.x + l2 * p2.x;
                coef = hs * hs / (2 * (hs + h1) * (hs + h1 + h2));
            } else {
                xP = p0.x + (p0.x - p1.x) * (hs / h1);
                coef = hs / (hs + h1);
            }
            for (int i = 0; i < c.nodes; i++)               // node voltages only; branch currents are not controlled
                err = std::max(err, std::abs(xn(i) - xP(i)) * coef / (o.abstol + o.reltol * std::max(std::abs(xn(i)), std::abs(x(i)))));
            checked = true;
        }
        double order = trap ? 3.0 : 2.0;                    // exponent: LTE ~ h^(p+1)
        if (!ok || (checked && err > 1)) {                  // reject: retry smaller
            st.rejected++;
            h = !ok ? hs / 8 : hs * std::max(0.25, 0.9 * std::pow(err, -1.0 / order));
            if (h < hmin) throw std::runtime_error(".tran: time step too small at t=" + std::to_string(tm));
            continue;
        }
        tm = land ? nb : tm + hs;
        x = xn; bprev = b; st.accepted++; emit(tm);
        hist.push_back({tm, x}); if (hist.size() > 3) hist.erase(hist.begin());
        if (land && nb < o.tstop) { hist = {{tm, x}}; restart = true; h = std::min(h, h0); continue; }   // corner: drop history, restart small
        restart = false;
        double fct = !checked ? 2.0 : (err > 0 ? std::clamp(0.9 * std::pow(err, -1.0 / order), 0.25, 2.0) : 2.0);
        h = fct >= 2 ? 2 * hs : (fct >= 1 ? hs : hs * fct);  // grow only by exact doubling so the factorisation can be reused
    }

    if (o.raw) { t.rows = raw; return t; }
    int N = (int)std::llround(o.tstop / o.h);               // default: resample onto the k*h grid by linear interpolation
    size_t seg = 0;
    for (int k = 0; k <= N; k++) {
        double tk = std::min(k * o.h, o.tstop);
        while (seg + 2 < raw.size() && raw[seg + 1][0] < tk) seg++;
        const auto& a = raw[seg]; const auto& b2 = raw[seg + 1];
        double w = b2[0] > a[0] ? std::clamp((tk - a[0]) / (b2[0] - a[0]), 0.0, 1.0) : 0.0;
        std::vector<double> row{tk};
        for (size_t j = 1; j < a.size(); j++) row.push_back(a[j] + w * (b2[j] - a[j]));
        t.rows.push_back(row);
    }
    return t;
}

Table tran(const Circuit& c, const Mna& m, double h, double tstop, bool trap, const std::vector<Probe>& p) {
    TranOpts o; o.h = h; o.tstop = tstop; o.trap = trap;
    return tran(c, m, o, p);
}

std::vector<cd> poles(const MatrixXd& G, const MatrixXd& C) {   // s C x = -G x  ->  s = -1 / eig(G^-1 C)
    EigenSolver<MatrixXd> es(PartialPivLU<MatrixXd>(G).solve(C));
    std::vector<cd> p;
    double scale = es.eigenvalues().cwiseAbs().maxCoeff();
    for (int i = 0; i < G.rows(); i++) { cd l = es.eigenvalues()(i); if (std::abs(l) > 1e-12 * scale) p.push_back(-1.0 / l); }
    std::sort(p.begin(), p.end(), [](cd x, cd y) { return std::abs(x) < std::abs(y); });
    return p;
}
std::vector<cd> poles(const Circuit& c, const Mna& m) { return poles(MatrixXd(linearized(c, m)), MatrixXd(m.C)); }

LuStats lu_stats(const Circuit& c, const Mna& m) {
    using clk = std::chrono::steady_clock;
    auto ms = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    LuStats s;
    s.n = m.n; s.nodes = c.nodes; s.branches = c.nbr;
    SpMat A = m.G + m.C; A.makeCompressed();
    s.nnzG = m.G.nonZeros(); s.nnzC = m.C.nonZeros(); s.nnzA = A.nonZeros();
    SparseLU<SpMat> lu;
    auto t0 = clk::now();
    lu.analyzePattern(A); lu.factorize(A);
    auto t1 = clk::now();
    if (lu.info() != Success) throw std::runtime_error("singular matrix (floating node, or loop of voltage sources/inductors?)");
    s.t_factor_ms = ms(t0, t1);
#if EIGEN_VERSION_AT_LEAST(3, 4, 90)
    s.nnzL = lu.nnzL(); s.nnzU = lu.nnzU();
#endif
    VectorXd rhs = VectorXd::Ones(m.n), x;
    auto t2 = clk::now();
    for (int i = 0; i < 10; i++) x = lu.solve(rhs);
    s.t_solve_ms = ms(t2, clk::now()) / 10;
    if (m.n <= 2000) {
        MatrixXd D = MatrixXd(A);
        auto t3 = clk::now();
        PartialPivLU<MatrixXd> dlu(D);
        s.t_dense_ms = ms(t3, clk::now());
    }
    return s;
}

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
