// Transient analysis: fixed step, and adaptive step control from the local truncation error.
#include "analysis.hpp"
#include "analysis_internal.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
using namespace Eigen;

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
