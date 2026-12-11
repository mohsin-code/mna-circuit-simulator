// Self-contained tests: every circuit is an inline netlist with an analytically known answer.
#include <cmath>
#include <iostream>
#include <numbers>
#include <sstream>

#include "analysis.hpp"

static int failures = 0;
#define CHECK_NEAR(name, got, want, tol)                                                          \
    do {                                                                                          \
        double g_ = (got), w_ = (want);                                                           \
        bool ok_ = std::abs(g_ - w_) <= (tol);                                                    \
        std::cout << (ok_ ? "PASS " : "FAIL ") << name << "  got " << g_ << "  want " << w_ << "\n"; \
        if (!ok_) failures++;                                                                     \
    } while (0)

struct Sim {
    Circuit c; Mna m;
    explicit Sim(const std::string& text) { std::istringstream is(text); c = parse(is); m = build(c); }
    double v(const Eigen::VectorXd& x, const std::string& node) const { return x(c.id.at(node) - 1); }
};

static double at(const Table& t, const std::string& col, double x0, const std::string& xcol) {  // value of col where xcol is closest to x0
    auto xs = t.column(xcol), ys = t.column(col);
    size_t best = 0;
    for (size_t i = 0; i < xs.size(); i++) if (std::abs(xs[i] - x0) < std::abs(xs[best] - x0)) best = i;
    return ys[best];
}

static double max_err(const Rom& r) { double e = 0; for (double v : r.resp.column("abs_err")) e = std::max(e, v); return e; }

int main() {
    {   Sim s("V1 in 0 DC 10\nR1 in out 1k\nR2 out 0 3k\n");
        CHECK_NEAR("divider", s.v(op(s.c, s.m), "out"), 7.5, 1e-6); }
    {   Sim s("V1 c 0 DC 1.5\nG1 out 0 c 0 2m\nR1 out 0 1k\n");                     // VCCS: -gm*Vc*R
        CHECK_NEAR("VCCS", s.v(op(s.c, s.m), "out"), -3.0, 1e-6); }
    {   Sim s("V1 in 0 DC 0.3\nE1 out 0 in 0 5\nRL out 0 1k\n");                       // VCVS gain
        CHECK_NEAR("VCVS gain", s.v(op(s.c, s.m), "out"), 1.5, 1e-6); }
    {   Sim s("V1 in 0 DC 1\nRin in n 2k\nRf n out 20k\nE1 out 0 0 n 1e5\n");          // inverting amp, finite gain
        CHECK_NEAR("op-amp (VCVS)", s.v(op(s.c, s.m), "out"), -10.0 / (1 + 11.0 / 1e5), 1e-6); }
    {   Sim s("V1 in 0 DC 5\nR1 in d 1k\nD1 d 0 1e-14 0.026\n");                       // diode KCL residual
        double vd = s.v(op(s.c, s.m), "d");
        CHECK_NEAR("diode KCL residual", (5 - vd) / 1e3 - 1e-14 * (std::exp(vd / 0.026) - 1), 0, 1e-9);
        CHECK_NEAR("diode drop ~0.7 V", vd, 0.7, 0.1); }
    {   Sim s("Vdd d 0 DC 1.8\nVg g 0 DC 1.8\nRd d out 2k\nM1 out g 0 2m 0.4\n");     // triode: 2v^2 - 6.6v + 1.8 = 0
        CHECK_NEAR("NMOS triode", s.v(op(s.c, s.m), "out"), 0.3, 1e-6); }
    {   Sim s("Vdd d 0 DC 3\nVg g 0 DC 1\nRd d out 10k\nM1 out g 0 1m 0.5\n");        // saturation: 3 - 10k*0.5m*0.25
        CHECK_NEAR("NMOS saturation", s.v(op(s.c, s.m), "out"), 1.75, 1e-6); }
    {   Sim s("Vdd d 0 DC 3\nVg g 0 DC 1 AC 1\nRd d out 10k\nM1 out g 0 1m 0.5\n");   // small-signal gain = -gm Rd = -5
        Sweep sw{"lin", 1, 1e3, 1e3};
        Table t = ac(s.c, s.m, sw, resolve(s.c, {"v(out)"}));
        CHECK_NEAR("linearised AC gain", t.rows[0][1], 5.0, 1e-6);
        CHECK_NEAR("linearised AC phase", std::abs(t.rows[0][2]), 180.0, 1e-6); }
    {   Sim s("V1 in 0 DC 1\nR1 in out 2k\nC1 out 0 0.5u\n");                          // pole = -1/RC
        auto p = poles(s.c, s.m);
        CHECK_NEAR("RC pole", p.front().real(), -1000.0, 1e-3); }
    {   Sim s("V1 in 0 AC 1\nR1 in a 10\nL1 a out 1m\nC1 out 0 1u\n");               // |H(j w0)| = Q = sqrt(L/C)/R
        double f0 = 1 / (2 * std::numbers::pi * std::sqrt(1e-3 * 1e-6));
        Table t = ac(s.c, s.m, {"lin", 1, f0, f0}, resolve(s.c, {"v(out)"}));
        CHECK_NEAR("series RLC resonance Q", t.rows[0][1], std::sqrt(1e-3 / 1e-6) / 10, 1e-6); }
    {   Sim s("V1 in 0 AC 1\nR1 in out 1k\nC1 out 0 1u\n");                          // -3 dB at f = 1/(2 pi R C)
        double fc = 1 / (2 * std::numbers::pi * 1e3 * 1e-6);
        Table t = ac(s.c, s.m, {"dec", 20, 1, 1e4}, resolve(s.c, {"v(out)"}));
        CHECK_NEAR("RC low-pass at corner", at(t, "v(out)_mag", fc, "freq"), std::sqrt(0.5), 2e-2); }
    {   Sim s("V1 in 0 PWL(0 0 1m 1 1 1)\nR1 in out 1k\nC1 out 0 1u\n");             // ramp response at t = RC is e^-1
        auto p = resolve(s.c, {"v(out)"});
        Table be = tran(s.c, s.m, 10e-6, 3e-3, false, p), tr = tran(s.c, s.m, 10e-6, 3e-3, true, p);
        CHECK_NEAR("BE ramp response", at(be, "v(out)", 1e-3, "time"), std::exp(-1.0), 3e-3);
        CHECK_NEAR("TR ramp response", at(tr, "v(out)", 1e-3, "time"), std::exp(-1.0), 1e-5);
        double e1 = std::abs(at(be, "v(out)", 1e-3, "time") - std::exp(-1.0));
        Table be2 = tran(s.c, s.m, 5e-6, 3e-3, false, p);
        CHECK_NEAR("BE is first order (error halves)", std::abs(at(be2, "v(out)", 1e-3, "time") - std::exp(-1.0)) / e1, 0.5, 0.05); }
    {   Sim s("V1 in 0 SIN(0 1 1k)\nR1 in out 1k\nC1 out 0 159.155n\n");              // steady-state amplitude 1/sqrt(2)
        Table t = tran(s.c, s.m, 2e-6, 10e-3, true, resolve(s.c, {"v(out)"}));
        double peak = 0; for (auto& r : t.rows) if (r[0] > 8e-3) peak = std::max(peak, r[1]);
        CHECK_NEAR("SIN steady-state amplitude", peak, std::sqrt(0.5), 2e-3); }
    {   Sim s("V1 in 0 DC 0\nR1 in out 1k\nR2 out 0 3k\n");
        Table t = dc(s.c, s.m, "v1", 0, 10, 2.5, resolve(s.c, {"v(out)"}));
        CHECK_NEAR("dc sweep points", (double)t.rows.size(), 5, 0);
        CHECK_NEAR("dc sweep value at 10 V", t.rows.back()[1], 7.5, 1e-6); }
    {   Sim s("V1 in 0 DC 0\nR1 in d 1k\nD1 d 0 1e-14 0.026\n");                     // diode sweep warm-starts Newton
        Table t = dc(s.c, s.m, "v1", 0, 5, 0.5, resolve(s.c, {"v(d)"}));
        CHECK_NEAR("diode sweep at 5 V", t.rows.back()[1], 0.7, 0.1); }
    {   Sim s("V1 in 0 AC 1\nR1 in out 1k\nC1 out 0 1u\n");                          // one RC section: H = 1/(1 + s RC)
        Sweep sw{"dec", 10, 1, 1e5};
        auto out = resolve(s.c, {"v(out)"}).front();
        Rom r = reduce(s.c, s.m, "awe", 1, sw, out);
        CHECK_NEAR("AWE q=1 pole", (r.poles[0].real() + 1000.0) / 1000.0, 0, 1e-9);
        CHECK_NEAR("AWE q=1 response", max_err(r), 0, 1e-12);
        CHECK_NEAR("AWE q=1 stable", r.stable, 1, 0);
        Rom r2 = reduce(s.c, s.m, "awe", 2, sw, out);                                // rank-deficient Hankel: order drops, no NaN
        CHECK_NEAR("AWE q=2 on a 1-pole circuit drops to q=1", r2.q, 1, 0);
        CHECK_NEAR("AWE rank-deficient response is finite", max_err(r2), 0, 1e-12); }
    {   Sim s("V1 in 0 AC 1\nR1 in a 1k\nC1 a 0 1u\nR2 a out 1k\nC2 out 0 1u\n");     // two equal RC stages: s = -(3 +- sqrt5)/(2RC)
        Rom r = reduce(s.c, s.m, "awe", 2, {"dec", 10, 1, 1e5}, resolve(s.c, {"v(out)"}).front());
        CHECK_NEAR("AWE q=2 slow pole", r.poles[0].real(), -(3 - std::sqrt(5.0)) / 2e-3, 1e-5);
        CHECK_NEAR("AWE q=2 fast pole", r.poles[1].real(), -(3 + std::sqrt(5.0)) / 2e-3, 1e-5);
        CHECK_NEAR("AWE q=2 response", max_err(r), 0, 1e-9); }
    {   std::ostringstream n;                                                            // 6-stage RC ladder
        n << "V1 n0 0 AC 1\n";
        for (int i = 1; i <= 6; i++) n << "R" << i << " n" << i - 1 << " n" << i << " 1k\nC" << i << " n" << i << " 0 1n\n";
        Sim s(n.str());
        Sweep sw{"dec", 10, 1e3, 1e8};
        auto out = resolve(s.c, {"v(n6)"}).front();
        Rom p3 = reduce(s.c, s.m, "prima", 3, sw, out);
        CHECK_NEAR("PRIMA q=3 orthogonality error", p3.ortho_err, 0, 1e-12);
        CHECK_NEAR("PRIMA q=3 ROM is stable", p3.stable, 1, 0);
        double mm = 0; for (int k = 0; k < 3; k++) mm = std::max(mm, std::abs(p3.m_exact[k] - p3.m_rom[k]) / std::abs(p3.m_exact[k]));
        CHECK_NEAR("PRIMA q=3 matches the first 3 moments", mm, 0, 1e-8);
        CHECK_NEAR("PRIMA q=3 is a good approximation", max_err(p3), 0, 0.15);
        Rom p6 = reduce(s.c, s.m, "prima", 20, sw, out);                             // full order: Krylov space is exhausted at 6
        CHECK_NEAR("PRIMA full order equals exact", max_err(p6), 0, 1e-9);
        auto full = poles(s.c, s.m);
        double pe = 0; for (size_t i = 0; i < full.size(); i++) pe = std::max(pe, std::abs(full[i] - p6.poles[i]) / std::abs(full[i]));
        CHECK_NEAR("PRIMA full-order poles equal circuit poles", pe, 0, 1e-8);
        Rom a3 = reduce(s.c, s.m, "awe", 3, sw, out);
        double am = 0; for (int k = 0; k < 6; k++) am = std::max(am, std::abs(a3.m_exact[k] - a3.m_rom[k]) / std::abs(a3.m_exact[k]));
        CHECK_NEAR("AWE q=3 matches 2q = 6 moments", am, 0, 1e-6);
        CHECK_NEAR("AWE q=3 poles are stable", a3.stable, 1, 0);
        for (auto& pole : full) if (pole.real() >= 0) { failures++; std::cout << "FAIL unstable circuit pole\n"; } }
    {   std::ostringstream n;                                                            // 1000-stage ladder: sparse solve
        n << "V1 n0 0 DC 1\n";
        for (int i = 1; i <= 1000; i++) n << "R" << i << " n" << i - 1 << " n" << i << " 1\nC" << i << " n" << i << " 0 1p\n";
        n << "RL n1000 0 1000\n";
        Sim s(n.str());
        CHECK_NEAR("1000-stage ladder DC", s.v(op(s.c, s.m), "n1000"), 0.5, 1e-6); }
    {   Sim s("V1 a 0 DC 1\nC1 a b 1n\n");   // node reachable only through a capacitor
        CHECK_NEAR("floating DC node settles to 0 V (GMIN)", s.v(op(s.c, s.m), "b"), 0, 1e-6); }
    {   bool threw = false;
        try { Sim s("V1 a 0 DC 1\nV2 a 0 DC 2\n"); op(s.c, s.m); } catch (...) { threw = true; }
        CHECK_NEAR("conflicting sources are reported", threw, 1, 0); }
    {   std::ostringstream n;                                                            // tridiagonal ladder: no fill-in
        n << "V1 n0 0 DC 1\n";
        for (int i = 1; i <= 1000; i++) n << "R" << i << " n" << i - 1 << " n" << i << " 1\nC" << i << " n" << i << " 0 1p\n";
        n << "RL n1000 0 1000\n";
        Sim s(n.str());
        LuStats st = lu_stats(s.c, s.m);
        CHECK_NEAR("stats: unknowns", st.n, 1002, 0);
        CHECK_NEAR("stats: nnz(G) of a tridiagonal ladder + source", st.nnzG, 3 * 1001 - 2 + 2, 0);
        CHECK_NEAR("stats: nnz(C)", st.nnzC, 1000, 0);
        if (st.nnzL >= 0) CHECK_NEAR("stats: LU has almost no fill-in", st.nnzL + st.nnzU <= 2 * st.nnzA + st.n, 1, 0);
        CHECK_NEAR("stats: timings are measured", st.t_factor_ms > 0 && st.t_dense_ms > 0, 1, 0); }
    {   Sim s("V1 in 0 PWL(0 0 1n 1 1 1)\nR1 in out 1k\nC1 out 0 1u\n");               // step at t=0: v(t) = 1 - exp(-t/RC)
        auto p = resolve(s.c, {"v(out)"});
        TranOpts o; o.h = 20e-6; o.tstop = 3e-3; o.adapt = true; TranStats st;
        Table ad = tran(s.c, s.m, o, p, &st);
        CHECK_NEAR("adaptive: RC step at t = RC", at(ad, "v(out)", 1e-3, "time"), 1 - std::exp(-1.0), 1e-3);
        CHECK_NEAR("adaptive: far fewer steps than a fine fixed grid", st.accepted < 200, 1, 0);
        CHECK_NEAR("adaptive: LU reused between steps", st.factorizations < st.accepted / 3, 1, 0);
        o.raw = true; Table rw = tran(s.c, s.m, o, p);
        bool inc = true; for (size_t i = 1; i < rw.rows.size(); i++) inc = inc && rw.rows[i][0] > rw.rows[i - 1][0];
        CHECK_NEAR("adaptive: raw times strictly increase", inc, 1, 0);
        CHECK_NEAR("adaptive: raw output ends exactly at tstop", rw.rows.back()[0], 3e-3, 1e-15); }
    {   Sim s("V1 in 0 PWL(0 0 0.37m 0 0.371m 1 1 1)\nR1 in out 1k\nC1 out 0 1u\n");   // corner at 0.37 ms
        auto p = resolve(s.c, {"v(out)"});
        TranOpts o; o.h = 50e-6; o.tstop = 2e-3; o.adapt = true; o.raw = true;
        Table rw = tran(s.c, s.m, o, p);
        double best = 1; for (auto& r : rw.rows) best = std::min(best, std::abs(r[0] - 0.37e-3));
        CHECK_NEAR("adaptive: a step lands exactly on the PWL corner", best, 0, 1e-15);
        Table fx = tran(s.c, s.m, 1e-6, 2e-3, true, p);                               // reference: fine fixed step
        o.raw = false; Table ad = tran(s.c, s.m, o, p);
        double d = 0; for (double t0 : {0.5e-3, 1e-3, 1.5e-3}) d = std::max(d, std::abs(at(ad, "v(out)", t0, "time") - at(fx, "v(out)", t0, "time")));
        CHECK_NEAR("adaptive matches a fine fixed-step run", d, 0, 2e-3); }
    {   Sim s("V1 in 0 SIN(0 1 1k)\nR1 in out 1k\nC1 out 0 159.155n\n");              // steady-state amplitude 1/sqrt(2)
        TranOpts o; o.h = 20e-6; o.tstop = 10e-3; o.adapt = true;
        Table t = tran(s.c, s.m, o, resolve(s.c, {"v(out)"}));
        double peak = 0; for (auto& r : t.rows) if (r[0] > 8e-3) peak = std::max(peak, r[1]);
        CHECK_NEAR("adaptive: SIN steady-state amplitude", peak, std::sqrt(0.5), 3e-3); }
    {   Sim s("V1 in 0 SIN(0 5 1k)\nD1 in out 1e-14 0.026\nC1 out 0 10u\nR1 out 0 1k\n");   // nonlinear: rectifier
        TranOpts o; o.h = 20e-6; o.tstop = 5e-3; o.adapt = true;
        Table t = tran(s.c, s.m, o, resolve(s.c, {"v(out)"}));
        double peak = 0; for (auto& r : t.rows) peak = std::max(peak, r[1]);
        CHECK_NEAR("adaptive: rectifier peak is Vpk minus a diode drop", peak, 4.3, 0.15); }
    {   Sim s("V1 a 0 DC 2\nB1 0 out poly 1m a^2\nR1 out 0 1k\n");                    // current 1m*Va^2 = 4 mA into out
        CHECK_NEAR("poly source drives a load", s.v(op(s.c, s.m), "out"), 4.0, 1e-6); }
    {   Sim s("I1 0 a 8m\nB1 a 0 poly 1m a^3\n");                                      // 8 mA = 1m * Va^3  ->  Va = 2
        CHECK_NEAR("poly source solved by Newton", s.v(op(s.c, s.m), "a"), 2.0, 1e-6); }
    {   Sim s("V1 a 0 DC 2\nV2 b 0 DC 3\nB1 out 0 poly 0.5m a^3*b^2 -1m b\nR1 out 0 1k\n");   // I = 0.5m*8*9 - 3m = 33 mA out of out
        CHECK_NEAR("poly source, multi-node terms", s.v(op(s.c, s.m), "out"), -33.0, 1e-6); }
    {   Sim s("V1 a 0 DC 2 AC 1\nB1 0 out poly 1m a^3\nR1 out 0 1k\n");              // small signal: d/dVa (1m Va^3) * R = 12
        Table t = ac(s.c, s.m, {"lin", 1, 1e3, 1e3}, resolve(s.c, {"v(out)"}));
        CHECK_NEAR("poly source small-signal gain", t.rows[0][1], 12.0, 1e-6);
        CHECK_NEAR("poly source small-signal phase", t.rows[0][2], 0.0, 1e-6); }
    std::cout << (failures ? "FAILED\n" : "all tests passed\n");
    return failures ? 1 : 0;
}
