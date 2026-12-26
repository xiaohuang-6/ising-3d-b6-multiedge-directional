// Certified IEEE-754 hardware-directed-rounding interval verifier for 5x5x7
// 3D Ising directional-response bounds (Physics Commons PC-627, Block B6).
//
// Compile: g++ -O2 -std=c++17 -fopenmp -frounding-math -Wall -Wextra -Wpedantic -Werror certify_557.cpp -o certify_557
//
// Soundness design:
//   - No std::pow, no std::sqrt, no floating-point constants that are not exact dyadic rationals.
//   - Every rational r = p/q is enclosed in exact dyadic rationals [r_lo, r_hi] computed by exact
//     integer division/shift (verified in Python Fraction as well).
//   - Every pass executes with FE_DOWNWARD (lo pass) or FE_UPWARD (hi pass) set INSIDE every
//     OpenMP worker thread and verified at runtime by a canary test.
//   - Every value inside the transfer-matrix DP is strictly nonnegative; no subtraction occurs
//     inside any loop. Rescaling uses exact power-of-2 ldexp(x, -k) with subnormal/inf/nan checks.
//   - All outputs are emitted as exact C99 hexfloats (lossless IEEE-754 binary64 -> Python Fraction).

#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <omp.h>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

static inline int vid5(int x, int y) { return y * 5 + x; }
static constexpr int S5 = 1 << 25;

// Exact integer floor(p * 2^52 / q) and ceil(p * 2^52 / q) -> exact dyadic double [lo, hi].
static void exact_dyadic_enclosure(uint64_t num, uint64_t den, double& lo, double& hi) {
    // Use __uint128_t so num * 2^shift never overflows; scale shift so quotient in [2^52, 2^53).
    if (den == 0) { std::fprintf(stderr, "zero den\n"); std::exit(2); }
    // Find k such that 2^k <= num/den < 2^(k+1) (for num >= den) or 2^-k <= num/den < 2^-(k-1) (for num < den).
    if (num >= den) {
        int k = 0;
        while ((static_cast<__uint128_t>(num) >= (static_cast<__uint128_t>(den) << (k + 1)))) ++k;
        int sl = 52 - k;
        __uint128_t q_lo, q_hi;
        if (sl >= 0) {
            __uint128_t scaled = static_cast<__uint128_t>(num) << sl;
            q_lo = scaled / den;
            q_hi = (scaled + den - 1) / den;
            lo = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_lo)), -sl);
            hi = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_hi)), -sl);
        } else {
            __uint128_t ds = static_cast<__uint128_t>(den) << (-sl);
            q_lo = static_cast<__uint128_t>(num) / ds;
            q_hi = (static_cast<__uint128_t>(num) + ds - 1) / ds;
            lo = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_lo)), -sl);
            hi = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_hi)), -sl);
        }
    } else {
        int k = 1;
        while ((static_cast<__uint128_t>(num) << k) < den) ++k;
        int sl = 52 + k;
        __uint128_t scaled = static_cast<__uint128_t>(num) << sl;
        __uint128_t q_lo = scaled / den;
        __uint128_t q_hi = (scaled + den - 1) / den;
        lo = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_lo)), -sl);
        hi = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_hi)), -sl);
    }
    if (!(lo <= hi) || std::isnan(lo) || std::isnan(hi) || std::isinf(lo) || std::isinf(hi)) {
        std::fprintf(stderr, "bad dyadic enclosure\n"); std::exit(2);
    }
}

static void assert_rounding_mode(int mode) {
    if (std::fesetround(mode) != 0 || std::fegetround() != mode) {
        std::fprintf(stderr, "fesetround failed\n"); std::exit(3);
    }
    volatile double one = 1.0;
    volatile double eps = 1e-18;
    volatile double m_one = -1.0;
    volatile double p = one + eps;
    volatile double q = m_one - eps;
    if (mode == FE_DOWNWARD) {
        if (!(p == 1.0 && q < -1.0)) {
            std::fprintf(stderr, "FE_DOWNWARD canary failed: p=%.20g q=%.20g\n", p, q);
            std::exit(3);
        }
    } else if (mode == FE_UPWARD) {
        if (!(p > 1.0 && q == -1.0)) {
            std::fprintf(stderr, "FE_UPWARD canary failed: p=%.20g q=%.20g\n", p, q);
            std::exit(3);
        }
    } else {
        std::fprintf(stderr, "unexpected rounding mode\n"); std::exit(3);
    }
}

// Compute L_leaf = (p^6 + q^6) / (p*q^5 + p^5*q) in exact __uint128_t (works for p, q <= 10!)
static void exact_leaf_enclosure(uint64_t p, uint64_t q, double& lo, double& hi, uint64_t& ln_out, uint64_t& ld_out) {
    auto ipow = [](uint64_t b, int e) -> uint64_t {
        uint64_t r = 1; for (int i = 0; i < e; ++i) r *= b; return r;
    };
    uint64_t num = ipow(p, 6) + ipow(q, 6);
    uint64_t den = p * ipow(q, 5) + ipow(p, 5) * q;
    auto gcd_fn = [](uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; };
    uint64_t g = gcd_fn(num, den);
    ln_out = num / g;
    ld_out = den / g;
    exact_dyadic_enclosure(ln_out, ld_out, lo, hi);
}

static double int_pow_cur(double base, int e) {
    double r = 1.0;
    for (int i = 0; i < e; ++i) r *= base;
    return r;
}

static inline void check_finite_pos(double x, const char* where) {
    if (std::isnan(x) || std::isinf(x) || (x < 0.0)) {
        std::fprintf(stderr, "invalid value %.20g at %s\n", x, where);
        std::exit(4);
    }
}

// Apply exact transfer along z with current thread rounding mode!
// Returns 0; never subtracts; checks finiteness.
static void apply_T5_mode(std::vector<double>& v, double r, int mode, int keep1=-1, int keep2=-1, int skip1=-1, int skip2=-1) {
    for (int bit = 0; bit < 25; ++bit) {
        if (bit == keep1 || bit == keep2) continue;
        int step = 1 << bit;
        bool is_skip = (bit == skip1 || bit == skip2);
        if (S5 / (2 * step) >= 32) {
            #pragma omp parallel
            {
                assert_rounding_mode(mode);
                #pragma omp for schedule(static)
                for (int i = 0; i < S5; i += 2 * step) {
                    if (is_skip) {
                        for (int j = 0; j < step; ++j) {
                            double a = v[i + j], b = v[i + j + step];
                            double s = a + b;
                            v[i + j] = s; v[i + j + step] = s;
                        }
                    } else {
                        for (int j = 0; j < step; ++j) {
                            double a = v[i + j], b = v[i + j + step];
                            double na = r * a + b;
                            double nb = a + r * b;
                            v[i + j] = na; v[i + j + step] = nb;
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < S5; i += 2 * step) {
                #pragma omp parallel
                {
                    assert_rounding_mode(mode);
                    #pragma omp for schedule(static)
                    for (int j = 0; j < step; ++j) {
                        if (is_skip) {
                            double a = v[i + j], b = v[i + j + step];
                            double s = a + b;
                            v[i + j] = s; v[i + j + step] = s;
                        } else {
                            double a = v[i + j], b = v[i + j + step];
                            double na = r * a + b;
                            double nb = a + r * b;
                            v[i + j] = na; v[i + j + step] = nb;
                        }
                    }
                }
            }
        }
    }
}

static void check_vec_safe(const std::vector<double>& v) {
    int bad = 0;
    #pragma omp parallel for reduction(+:bad)
    for (int i = 0; i < S5; ++i) {
        double x = v[i];
        if (std::isnan(x) || std::isinf(x) || x < 0.0) ++bad;
    }
    if (bad) { std::fprintf(stderr, "bad entries in vector: %d\n", bad); std::exit(5); }
}

// Multiply vector by plane z weights (optional deleted vertex del_v, optional contracted edge lists on plane z).
static void mult_plane5_mode(std::vector<double>& v, int z, int Nz, double r, double r_leaf,
                             bool plus_bdry, int lp, int mode,
                             int del_v=-1, const std::vector<std::pair<int,int>>& c_edges={}) {
    assert_rounding_mode(mode);
    double r_ext0[25];
    for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
        int i = vid5(x, y);
        int bxy = (x == 0) + (x == 4) + (y == 0) + (y == 4);
        int bz  = (z == 0) + (z == Nz - 1);
        if (i == del_v || !plus_bdry || (bxy + bz) == 0) r_ext0[i] = 1.0;
        else {
            double re_xy = (lp == -1) ? r : ((((x + y + z) & 1) == lp) ? r_leaf : r);
            r_ext0[i] = int_pow_cur(re_xy, bxy) * int_pow_cur(r, bz);
        }
    }
    if (del_v == -1 && c_edges.empty()) {
        std::vector<double> tlo(1 << 15, 1.0), thi(1 << 10, 1.0);
        for (int m = 0; m < (1 << 15); ++m) {
            double ww = 1.0;
            for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x) {
                int i = vid5(x, y), si = (m >> i) & 1;
                if (!si) ww *= r_ext0[i];
                if (x + 1 < 5 && ((m >> vid5(x + 1, y)) & 1) == si) ww *= r;
                if (y + 1 < 3 && ((m >> vid5(x, y + 1)) & 1) == si) ww *= r;
            }
            tlo[m] = ww;
        }
        for (int m = 0; m < (1 << 10); ++m) {
            double ww = 1.0;
            for (int y = 0; y < 2; ++y) for (int x = 0; x < 5; ++x) {
                int i = y * 5 + x, gi = vid5(x, y + 3), si = (m >> i) & 1;
                if (!si) ww *= r_ext0[gi];
                if (x + 1 < 5 && ((m >> (i + 1)) & 1) == si) ww *= r;
                if (y + 1 < 2 && ((m >> (i + 5)) & 1) == si) ww *= r;
            }
            thi[m] = ww;
        }
        double tmid[1024];
        for (int c = 0; c < 1024; ++c) {
            double ww = 1.0;
            for (int x = 0; x < 5; ++x) if (((c >> x) & 1) == ((c >> (x + 5)) & 1)) ww *= r;
            tmid[c] = ww;
        }
        #pragma omp parallel
        {
            assert_rounding_mode(mode);
            #pragma omp for schedule(static)
            for (int hi = 0; hi < (1 << 10); ++hi) {
                double wh = thi[hi];
                int base = hi << 15;
                int h5 = (hi & 31) << 5;
                for (int lo = 0; lo < (1 << 15); ++lo) {
                    v[base | lo] *= (wh * tlo[lo]) * tmid[h5 | (lo >> 10)];
                }
            }
        }
    } else {
        std::set<std::pair<int,int>> cs;
        for (auto [a, b] : c_edges) cs.insert({std::min(a, b), std::max(a, b)});
        std::vector<std::pair<int,int>> edges;
        for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
            int i = vid5(x, y); if (i == del_v) continue;
            for (auto [nx, ny] : std::vector<std::pair<int,int>>{{x + 1, y}, {x, y + 1}}) if (nx < 5 && ny < 5) {
                int j = vid5(nx, ny); if (j == del_v) continue;
                if (cs.count({std::min(i, j), std::max(i, j)})) continue;
                edges.push_back({i, j});
            }
        }
        #pragma omp parallel
        {
            assert_rounding_mode(mode);
            #pragma omp for schedule(static)
            for (int s = 0; s < S5; ++s) {
                bool ok = true;
                for (auto [a, b] : c_edges) if (((s >> a) & 1) != ((s >> b) & 1)) { ok = false; break; }
                if (!ok) { v[s] = 0.0; continue; }
                double ww = 1.0;
                for (int i = 0; i < 25; ++i) if (i != del_v && !((s >> i) & 1)) ww *= r_ext0[i];
                for (auto [a, b] : edges) if (((s >> a) & 1) == ((s >> b) & 1)) ww *= r;
                v[s] *= ww;
            }
        }
    }
    check_vec_safe(v);
}

static std::string hx(double x) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%a", x);
    return std::string(buf);
}

// Compute exact dyadic enclosure of raw sum G[m] (up to a common power of 2 returned in scale_lo, scale_hi!).
// Actually, to avoid tracking scale mismatch between lo and hi passes, we force BOTH passes to use
// a common fixed shift schedule `shifts` recorded from the first (hi) pass!
// That guarantees exact cancellation of 2^{-sum(shifts)} between lo and hi passes!
struct CaseSpec {
    std::string name;
    int px, py, sx_x, sx_y, sy_x, sy_y;
    std::vector<std::pair<std::pair<int,int>, std::pair<int,int>>> contract_e, del_e;
    int p2x = -1, p2y = -1;
};

struct RawGResult {
    int nW;
    std::vector<int> W_mult;
    std::vector<double> G_lo, G_hi; // common 2^K factor cancels in ratios!
    double Z0_lo, Z0_hi;
    double g_lo, g_hi;
    std::vector<double> U_lo, U_hi; // even subsets only needed, populate all
};

static int compute_shift(const std::vector<double>& v, int mode) {
    double mx = 0.0;
    #pragma omp parallel
    {
        assert_rounding_mode(mode);
        #pragma omp for reduction(max:mx)
        for (int i = 0; i < S5; ++i) if (v[i] > mx) mx = v[i];
    }
    check_finite_pos(mx, "compute_shift");
    int k = 0;
    std::frexp(mx, &k);
    return (k > 60 || k < -60) ? k : 0;
}

static void apply_shift(std::vector<double>& v, int k, int mode) {
    if (k == 0) return;
    #pragma omp parallel
    {
        assert_rounding_mode(mode);
        #pragma omp for schedule(static)
        for (int i = 0; i < S5; ++i) v[i] = std::ldexp(v[i], -k);
    }
}

static RawGResult eval_case_interval(const CaseSpec& sp, int Nz, double r_lo, double r_hi,
                                     double leaf_lo, double leaf_hi, bool plus_bdry, int lp) {
    int oz = Nz / 2;
    int ip = vid5(sp.px, sp.py), ip2 = (sp.p2x >= 0) ? vid5(sp.p2x, sp.p2y) : -1;
    int ix = vid5(sp.sx_x, sp.sx_y), iy = vid5(sp.sy_x, sp.sy_y);
    int uf[25]; for (int i = 0; i < 25; ++i) uf[i] = i;
    std::function<int(int)> find = [&](int a) { return uf[a] == a ? a : uf[a] = find(uf[a]); };
    for (auto [a, b] : sp.contract_e) uf[find(vid5(a.first, a.second))] = find(vid5(b.first, b.second));
    std::set<std::pair<int,int>> de;
    for (auto [a, b] : sp.del_e) {
        int u = vid5(a.first, a.second), v = vid5(b.first, b.second);
        de.insert({std::min(u, v), std::max(u, v)});
    }
    int rx = find(ix), ry = find(iy);
    std::vector<std::pair<int,int>> W;
    std::vector<int> W_mult;
    std::map<std::pair<int,int>, int> wmap;
    auto add_W = [&](int lay, int b, int mult) {
        if (wmap.count({lay, b})) { W_mult[wmap[{lay, b}]] += mult; return; }
        wmap[{lay, b}] = static_cast<int>(W.size());
        W.push_back({lay, b});
        W_mult.push_back(mult);
    };
    add_W(0, rx, 0);
    add_W(0, ry, 0);
    int dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
    for (int p : {ip, ip2}) if (p >= 0) {
        int cx = p % 5, cy = p / 5;
        for (int d = 0; d < 4; ++d) {
            int nx = cx + dx[d], ny = cy + dy[d];
            if (nx < 0 || nx >= 5 || ny < 0 || ny >= 5) continue;
            int v = vid5(nx, ny);
            if (v == ip || v == ip2 || de.count({std::min(p, v), std::max(p, v)})) continue;
            add_W(0, find(v), 1);
        }
        add_W(1, p, 1);
        add_W(2, p, 1);
    }
    int nW = static_cast<int>(W.size());
    int nT = 1 << nW;
    std::vector<std::pair<int,int>> eoz;
    for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
        int i = vid5(x, y); if (i == ip || i == ip2) continue;
        for (auto [nx, ny] : std::vector<std::pair<int,int>>{{x + 1, y}, {x, y + 1}}) if (nx < 5 && ny < 5) {
            int j = vid5(nx, ny); if (j == ip || j == ip2) continue;
            if (de.count({std::min(i, j), std::max(i, j)}) || find(i) == find(j)) continue;
            eoz.push_back({i, j});
        }
    }
    std::vector<std::pair<int,int>> c_pairs;
    for (int i = 0; i < 25; ++i) if (i != find(i)) c_pairs.push_back({i, find(i)});
    std::vector<int> zpins = {ip}; if (ip2 >= 0) zpins.push_back(ip2);
    int nz = static_cast<int>(zpins.size());
    std::vector<int> oz_i, oz_b, z_i(2 * nz, -1);
    for (int i = 0; i < nW; ++i) {
        if (W[i].first == 0) { oz_i.push_back(i); oz_b.push_back(W[i].second); }
        else for (int k = 0; k < nz; ++k) {
            if (W[i].first == 1 && W[i].second == zpins[k]) z_i[k] = i;
            if (W[i].first == 2 && W[i].second == zpins[k]) z_i[nz + k] = i;
        }
    }
    int pmin = (ip2 >= 0) ? std::min(ip, ip2) : ip;
    int pmax = (ip2 >= 0) ? std::max(ip, ip2) : -1;
    int niter = 1 << (25 - nz);
    int nthr = omp_get_max_threads();

    std::vector<int> shifts(oz, 0);
    auto run_pass = [&](int mode, double r, double r_leaf, bool record_shifts) -> std::vector<double> {
        assert_rounding_mode(mode);
        std::vector<double> Lvec(S5, 1.0);
        for (int z = 0; z < oz; ++z) {
            mult_plane5_mode(Lvec, z, Nz, r, r_leaf, plus_bdry, lp, mode);
            if (z == oz - 1) apply_T5_mode(Lvec, r, mode, ip, ip2);
            else             apply_T5_mode(Lvec, r, mode);
            if (record_shifts) shifts[z] = compute_shift(Lvec, mode);
            apply_shift(Lvec, shifts[z], mode);
            check_vec_safe(Lvec);
        }
        double r_ext0[25];
        for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
            int b = (x == 0) + (x == 4) + (y == 0) + (y == 4);
            r_ext0[vid5(x, y)] = (plus_bdry && b) ? int_pow_cur((((x + y + oz) & 1) == lp) ? r_leaf : r, b) : 1.0;
        }
        std::vector<std::vector<double>> Gloc(nthr, std::vector<double>(nT, 0.0));
        #pragma omp parallel num_threads(nthr)
        {
            assert_rounding_mode(mode);
            int tid = omp_get_thread_num();
            double* gl = Gloc[tid].data();
            #pragma omp for schedule(static)
            for (int s0 = 0; s0 < niter; ++s0) {
                int s = ((s0 & ~((1 << pmin) - 1)) << 1) | (s0 & ((1 << pmin) - 1));
                if (pmax >= 0) s = ((s & ~((1 << pmax) - 1)) << 1) | (s & ((1 << pmax) - 1));
                bool ok = true;
                for (auto [a, b] : c_pairs) if (((s >> a) & 1) != ((s >> b) & 1)) { ok = false; break; }
                if (!ok) continue;
                double pw = 1.0;
                for (int i = 0; i < 25; ++i) if (i != ip && i != ip2 && !((s >> i) & 1)) pw *= r_ext0[i];
                for (auto [a, b] : eoz) if (((s >> a) & 1) == ((s >> b) & 1)) pw *= r;
                int om = 0;
                for (size_t j = 0; j < oz_i.size(); ++j) if ((s >> oz_b[j]) & 1) om |= (1 << oz_i[j]);
                for (int zl = 0; zl < (1 << nz); ++zl) {
                    int sl = s, lm = 0;
                    for (int k = 0; k < nz; ++k) if ((zl >> k) & 1) { sl |= (1 << zpins[k]); lm |= (1 << z_i[k]); }
                    double lv = Lvec[sl] * pw;
                    for (int zr = 0; zr < (1 << nz); ++zr) {
                        int sr = s, rm = 0;
                        for (int k = 0; k < nz; ++k) if ((zr >> k) & 1) { sr |= (1 << zpins[k]); rm |= (1 << z_i[nz + k]); }
                        gl[om | lm | rm] += lv * Lvec[sr];
                    }
                }
            }
        }
        assert_rounding_mode(mode);
        std::vector<double> G(nT, 0.0);
        for (int m = 0; m < nT; ++m) {
            double acc = 0.0;
            for (int th = 0; th < nthr; ++th) acc += Gloc[th][m];
            check_finite_pos(acc, "G accum");
            G[m] = acc;
        }
        return G;
    };

    // Pass 1: HI (FE_UPWARD) records power-of-2 shift schedule; Pass 2: LO (FE_DOWNWARD) reuses same shifts.
    RawGResult res;
    res.nW = nW;
    res.W_mult = W_mult;
    res.G_hi = run_pass(FE_UPWARD, r_hi, leaf_hi, true);
    res.G_lo = run_pass(FE_DOWNWARD, r_lo, leaf_lo, false);

    // Derive Z0, g, U intervals strictly using FE_DOWNWARD / FE_UPWARD!
    assert_rounding_mode(FE_DOWNWARD);
    res.Z0_lo = 0.0;
    for (int m = 0; m < nT; ++m) res.Z0_lo += res.G_lo[m];
    assert_rounding_mode(FE_UPWARD);
    res.Z0_hi = 0.0;
    for (int m = 0; m < nT; ++m) res.Z0_hi += res.G_hi[m];

    res.U_lo.assign(nT, 0.0);
    res.U_hi.assign(nT, 0.0);
    for (int T = 0; T < nT; ++T) {
        double pos_lo = 0.0, neg_lo = 0.0, pos_hi = 0.0, neg_hi = 0.0;
        assert_rounding_mode(FE_DOWNWARD);
        for (int m = 0; m < nT; ++m) {
            if ((__builtin_popcount(m & T) & 1) == 0) pos_lo += res.G_lo[m];
            else neg_lo += res.G_lo[m];
        }
        assert_rounding_mode(FE_UPWARD);
        for (int m = 0; m < nT; ++m) {
            if ((__builtin_popcount(m & T) & 1) == 0) pos_hi += res.G_hi[m];
            else neg_hi += res.G_hi[m];
        }
        res.U_hi[T] = (pos_hi - neg_lo) / res.Z0_lo;
        assert_rounding_mode(FE_DOWNWARD);
        res.U_lo[T] = (pos_lo - neg_hi) / res.Z0_hi;
    }
    res.g_lo = res.U_lo[3];
    res.g_hi = res.U_hi[3];
    return res;
}

// Interval evaluator for g_del on 5x5x7 L_free with pin (2,2,3) removed, optional contract/del on oz=3,
// and extra deleted vertex del_w on plane del_wz (2 or 3)!
static std::pair<double,double> g_del_interval(double r_lo, double r_hi,
                                               int sx_x, int sx_y, int sy_x, int sy_y,
                                               const std::vector<std::pair<int,int>>& c_oz,
                                               const std::vector<std::pair<int,int>>& del_oz,
                                               int del_w, int del_wz) {
    int Nz = 7, oz = 3, ip = vid5(2, 2), ix = vid5(sx_x, sx_y), iy = vid5(sy_x, sy_y);
    int dw3 = (del_wz == oz) ? del_w : -1;
    std::set<std::pair<int,int>> de, cs;
    for (auto [a, b] : del_oz) de.insert({std::min(a, b), std::max(a, b)});
    for (auto [a, b] : c_oz) cs.insert({std::min(a, b), std::max(a, b)});
    std::vector<std::pair<int,int>> eoz;
    for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
        int i = vid5(x, y); if (i == ip || i == dw3) continue;
        for (auto [nx, ny] : std::vector<std::pair<int,int>>{{x + 1, y}, {x, y + 1}}) if (nx < 5 && ny < 5) {
            int j = vid5(nx, ny); if (j == ip || j == dw3) continue;
            if (de.count({std::min(i, j), std::max(i, j)}) || cs.count({std::min(i, j), std::max(i, j)})) continue;
            eoz.push_back({i, j});
        }
    }
    int nthr = omp_get_max_threads();
    int step_p = 1 << ip;
    std::vector<int> sL(oz, 0), sR(oz, 0);
    auto run_pass = [&](int mode, double r, bool rec) -> std::array<double,3> {
        assert_rounding_mode(mode);
        std::vector<double> L(S5, 1.0), R(S5, 1.0);
        for (int z = 0; z < oz; ++z) {
            mult_plane5_mode(L, z, Nz, r, r, false, -1, mode, (z == del_wz) ? del_w : -1);
            int s1 = (z == oz - 1) ? ip : -1;
            int s2 = (del_wz >= 0 && (z == del_wz || z == del_wz - 1)) ? del_w : -1;
            apply_T5_mode(L, r, mode, -1, -1, s1, s2);
            if (rec) sL[z] = compute_shift(L, mode);
            apply_shift(L, sL[z], mode);
        }
        for (int z = Nz - 1; z > oz; --z) {
            mult_plane5_mode(R, z, Nz, r, r, false, -1, mode);
            int s1 = (z == oz + 1) ? ip : -1;
            apply_T5_mode(R, r, mode, -1, -1, s1);
            if (rec) sR[Nz - 1 - z] = compute_shift(R, mode);
            apply_shift(R, sR[Nz - 1 - z], mode);
        }
        std::vector<double> pos_l(nthr, 0.0), neg_l(nthr, 0.0);
        #pragma omp parallel num_threads(nthr)
        {
            assert_rounding_mode(mode);
            int tid = omp_get_thread_num();
            double pl = 0.0, nl = 0.0;
            #pragma omp for schedule(static)
            for (int s0 = 0; s0 < (S5 >> 1); ++s0) {
                int s = ((s0 & ~(step_p - 1)) << 1) | (s0 & (step_p - 1));
                if (dw3 >= 0 && ((s >> dw3) & 1)) continue;
                bool ok = true;
                for (auto [a, b] : c_oz) if (((s >> a) & 1) != ((s >> b) & 1)) { ok = false; break; }
                if (!ok) continue;
                double pw = 1.0;
                for (auto [a, b] : eoz) if (((s >> a) & 1) == ((s >> b) & 1)) pw *= r;
                double w = (pw * L[s]) * R[s];
                if ((((s >> ix) & 1) == ((s >> iy) & 1))) pl += w; else nl += w;
            }
            pos_l[tid] = pl; neg_l[tid] = nl;
        }
        assert_rounding_mode(mode);
        double pos = 0.0, neg = 0.0;
        for (int t = 0; t < nthr; ++t) { pos += pos_l[t]; neg += neg_l[t]; }
        return {pos, neg, pos + neg};
    };
    auto hi = run_pass(FE_UPWARD, r_hi, true);
    auto lo = run_pass(FE_DOWNWARD, r_lo, false);
    assert_rounding_mode(FE_DOWNWARD);
    double g_lo = (lo[0] - hi[1]) / hi[2];
    assert_rounding_mode(FE_UPWARD);
    double g_hi = (hi[0] - lo[1]) / lo[2];
    return {g_lo, g_hi};
}

// Interval evaluator for 5-field normalizer^2 on 5x5x7 H_sideleaf centered at w=(2,2,3),
// with ZERO sqrt: returns interval [norm5_lo, norm5_hi] for (E[cosh sum_{5 nbrs} H s_v])^2!
// Uses exact integer field pair (pH, qH) scaled by (pH * qH)^5!
static std::pair<double,double> norm5_interval(uint64_t pH, uint64_t qH, double r_lo, double r_hi,
                                               double leaf_lo, double leaf_hi, int lp, int omitted_arm,
                                               const std::vector<std::tuple<int,int,int>>& c_edges_z={}) {
    int Nz = 7, oz = 3, io = vid5(2, 2);
    int arms[4] = {vid5(3, 2), vid5(1, 2), vid5(2, 3), vid5(2, 1)};
    // Build per-plane contract list
    std::vector<std::vector<std::pair<int,int>>> c_plane(Nz);
    for (auto [u, v, z] : c_edges_z) c_plane[z].push_back({u, v});
    std::set<std::pair<int,int>> cs_oz;
    for (auto [a, b] : c_plane[oz]) cs_oz.insert({std::min(a, b), std::max(a, b)});
    int nthr = omp_get_max_threads();
    double fp_hi = static_cast<double>(pH), fq_hi = static_cast<double>(qH);
    std::vector<int> sL0(oz, 0), sLp(oz, 0), sLm(oz, 0), sR0(oz, 0), sRp(oz, 0), sRm(oz, 0);

    auto run_pass = [&](int mode, double r, double r_leaf, bool rec) -> std::array<double,3> {
        assert_rounding_mode(mode);
        double r_ext0[25];
        for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
            int b = (x == 0) + (x == 4) + (y == 0) + (y == 4);
            r_ext0[vid5(x, y)] = b ? int_pow_cur((((x + y + oz) & 1) == lp) ? r_leaf : r, b) : 1.0;
        }
        auto build_side = [&](bool left, std::vector<int>& s0, std::vector<int>& sp, std::vector<int>& sm,
                              std::vector<double>& v0, std::vector<double>& vp, std::vector<double>& vm) {
            v0.assign(S5, 1.0);
            int zs = left ? 0 : Nz - 1, dz = left ? 1 : -1;
            int idx = 0;
            for (int z = zs; z != oz; z += dz, ++idx) {
                if (z != oz - dz) {
                    // z = 0, 1 (or 6, 5): v0, vp, vm are identically equal! Compute once!
                    mult_plane5_mode(v0, z, Nz, r, r_leaf, true, lp, mode, -1, c_plane[z]);
                    apply_T5_mode(v0, r, mode);
                    if (rec) {
                        int sh = compute_shift(v0, mode);
                        s0[idx] = sp[idx] = sm[idx] = sh;
                    }
                    apply_shift(v0, s0[idx], mode);
                } else {
                    // z == oz - dz: split into v0, vp, vm right before applying (pH, qH) at io!
                    mult_plane5_mode(v0, z, Nz, r, r_leaf, true, lp, mode, -1, c_plane[z]);
                    vp = v0;
                    vm = v0;
                    int oa = left ? 4 : 5;
                    if (omitted_arm != oa) {
                        #pragma omp parallel
                        {
                            assert_rounding_mode(mode);
                            #pragma omp for schedule(static)
                            for (int s = 0; s < S5; ++s) {
                                bool b = (s >> io) & 1;
                                vp[s] *= b ? fq_hi : fp_hi;
                                vm[s] *= b ? fp_hi : fq_hi;
                            }
                        }
                    }
                    apply_T5_mode(v0, r, mode, -1, -1, io);
                    apply_T5_mode(vp, r, mode, -1, -1, io);
                    apply_T5_mode(vm, r, mode, -1, -1, io);
                    if (rec) {
                        s0[idx] = compute_shift(v0, mode);
                        sp[idx] = compute_shift(vp, mode);
                        sm[idx] = compute_shift(vm, mode);
                    }
                    apply_shift(v0, s0[idx], mode);
                    apply_shift(vp, sp[idx], mode);
                    apply_shift(vm, sm[idx], mode);
                }
            }
        };
        std::vector<double> L0, Lp, Lm, R0, Rp, Rm;
        build_side(true, sL0, sLp, sLm, L0, Lp, Lm);
        bool sym_z = c_edges_z.empty() && (omitted_arm < 4);
        if (sym_z) {
            sR0 = sL0; sRp = sLp; sRm = sLm;
            R0 = L0; Rp = Lp; Rm = Lm;
        } else {
            build_side(false, sR0, sRp, sRm, R0, Rp, Rm);
        }

        // Precompute fast 15-bit/10-bit/mid tables for plane oz (zero inner-loop branches!)
        std::vector<double> tlo(1 << 15, 1.0), thi(1 << 10, 1.0);
        double tmid[1024];
        for (int m = 0; m < (1 << 15); ++m) {
            double ww = 1.0;
            for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x) {
                int i = vid5(x, y); if (i == io) continue;
                int si = (m >> i) & 1;
                if (!si) ww *= r_ext0[i];
                if (x + 1 < 5 && vid5(x+1,y) != io && !cs_oz.count({std::min(i,vid5(x+1,y)), std::max(i,vid5(x+1,y))}) && ((m >> vid5(x+1,y)) & 1) == si) ww *= r;
                if (y + 1 < 3 && vid5(x,y+1) != io && !cs_oz.count({std::min(i,vid5(x,y+1)), std::max(i,vid5(x,y+1))}) && ((m >> vid5(x,y+1)) & 1) == si) ww *= r;
            }
            tlo[m] = ww;
        }
        for (int m = 0; m < (1 << 10); ++m) {
            double ww = 1.0;
            for (int y = 0; y < 2; ++y) for (int x = 0; x < 5; ++x) {
                int i = y * 5 + x, gi = vid5(x, y + 3), si = (m >> i) & 1;
                if (!si) ww *= r_ext0[gi];
                if (x + 1 < 5 && !cs_oz.count({std::min(gi,gi+1), std::max(gi,gi+1)}) && ((m >> (i+1)) & 1) == si) ww *= r;
                if (y + 1 < 2 && !cs_oz.count({std::min(gi,gi+5), std::max(gi,gi+5)}) && ((m >> (i+5)) & 1) == si) ww *= r;
            }
            thi[m] = ww;
        }
        for (int c = 0; c < 1024; ++c) {
            double ww = 1.0;
            for (int x = 0; x < 5; ++x) {
                int u = vid5(x, 2), v = vid5(x, 3);
                if (u != io && v != io && !cs_oz.count({u, v}) && ((c >> x) & 1) == ((c >> (x + 5)) & 1)) ww *= r;
            }
            tmid[c] = ww;
        }

        std::vector<double> z0_l(nthr, 0.0), zp_l(nthr, 0.0), zm_l(nthr, 0.0);
        #pragma omp parallel num_threads(nthr)
        {
            assert_rounding_mode(mode);
            int tid = omp_get_thread_num();
            double a0 = 0.0, ap = 0.0, am = 0.0;
            #pragma omp for schedule(static)
            for (int hi = 0; hi < (1 << 10); ++hi) {
                double wh = thi[hi]; int base = hi << 15; int h5 = (hi & 31) << 5;
                for (int lo = 0; lo < (1 << 15); ++lo) {
                    if ((lo >> io) & 1) continue;
                    int s = base | lo;
                    bool ok = true;
                    for (auto [a, b] : c_plane[oz]) if (((s >> a) & 1) != ((s >> b) & 1)) { ok = false; break; }
                    if (!ok) continue;
                    double pw = (wh * tlo[lo]) * tmid[h5 | (lo >> 10)];
                    double fp = 1.0, fm = 1.0;
                    for (int a = 0; a < 4; ++a) if (a != omitted_arm) {
                        bool b = (s >> arms[a]) & 1;
                        fp *= b ? fq_hi : fp_hi;
                        fm *= b ? fp_hi : fq_hi;
                    }
                    a0 += (pw * L0[s]) * R0[s];
                    ap += ((pw * fp) * Lp[s]) * Rp[s];
                    am += ((pw * fm) * Lm[s]) * Rm[s];
                }
            }
            z0_l[tid] = a0; zp_l[tid] = ap; zm_l[tid] = am;
        }
        assert_rounding_mode(mode);
        double Z0 = 0.0, Zp = 0.0, Zm = 0.0;
        for (int t = 0; t < nthr; ++t) { Z0 += z0_l[t]; Zp += zp_l[t]; Zm += zm_l[t]; }
        int sh0 = 0, shp = 0, shm = 0;
        for (int z = 0; z < oz; ++z) { sh0 += sL0[z] + sR0[z]; shp += sLp[z] + sRp[z]; shm += sLm[z] + sRm[z]; }
        Zp = std::ldexp(Zp, shp - sh0);
        Zm = std::ldexp(Zm, shm - sh0);
        return {Z0, Zp, Zm};
    };
    auto hi = run_pass(FE_UPWARD, r_hi, leaf_hi, true);
    auto lo = run_pass(FE_DOWNWARD, r_lo, leaf_lo, false);
    double pq5 = 1.0;
    for (int i = 0; i < 5; ++i) pq5 *= static_cast<double>(pH * qH);
    assert_rounding_mode(FE_UPWARD);
    double s_hi = hi[1] + hi[2];
    double n_hi = (s_hi * s_hi) / ((4.0 * pq5) * (lo[0] * lo[0]));
    assert_rounding_mode(FE_DOWNWARD);
    double s_lo = lo[1] + lo[2];
    double n_lo = (s_lo * s_lo) / ((4.0 * pq5) * (hi[0] * hi[0]));
    return {n_lo, n_hi};
}

// Compute exact free g_ox_L (no pin) AND upper G_{5x5x7, H_sideleaf}(u, v) for DCT R_{e1,e4}, R_{e1,e3}, and R_{e1,e2}!
static void dct_rho_intervals(double rL_lo, double rL_hi, double rH_lo, double rH_hi, double leaf_lo, double leaf_hi,
                              int lp, std::map<std::string, std::pair<double,double>>& out_map) {
    int Nz = 7, oz = 3;
    int io = vid5(2, 2), ix = vid5(3, 2), iz = vid5(1, 2), iy = vid5(2, 3), iym = vid5(1, 3), iyp = vid5(3, 3);
    int nthr = omp_get_max_threads();
    std::vector<int> sh(oz, 0);
    auto run_no_pin = [&](int mode, double r, double r_leaf, bool plus_bdry, bool rec) -> std::array<double, 8> {
        assert_rounding_mode(mode);
        std::vector<double> L(S5, 1.0);
        for (int z = 0; z < oz; ++z) {
            mult_plane5_mode(L, z, Nz, r, r_leaf, plus_bdry, lp, mode);
            apply_T5_mode(L, r, mode);
            if (rec) sh[z] = compute_shift(L, mode);
            apply_shift(L, sh[z], mode);
        }
        double r_ext0[25];
        for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) {
            int b = (x == 0) + (x == 4) + (y == 0) + (y == 4);
            r_ext0[vid5(x, y)] = (plus_bdry && b) ? int_pow_cur((((x + y + oz) & 1) == lp) ? r_leaf : r, b) : 1.0;
        }
        std::vector<double> tlo(1 << 15, 1.0), thi(1 << 10, 1.0);
        for (int m = 0; m < (1 << 15); ++m) {
            double ww = 1.0;
            for (int y = 0; y < 3; ++y) for (int x = 0; x < 5; ++x) {
                int i = vid5(x, y), si = (m >> i) & 1;
                if (!si) ww *= r_ext0[i];
                if (x + 1 < 5 && ((m >> vid5(x + 1, y)) & 1) == si) ww *= r;
                if (y + 1 < 3 && ((m >> vid5(x, y + 1)) & 1) == si) ww *= r;
            }
            tlo[m] = ww;
        }
        for (int m = 0; m < (1 << 10); ++m) {
            double ww = 1.0;
            for (int y = 0; y < 2; ++y) for (int x = 0; x < 5; ++x) {
                int i = y * 5 + x, gi = vid5(x, y + 3), si = (m >> i) & 1;
                if (!si) ww *= r_ext0[gi];
                if (x + 1 < 5 && ((m >> (i + 1)) & 1) == si) ww *= r;
                if (y + 1 < 2 && ((m >> (i + 5)) & 1) == si) ww *= r;
            }
            thi[m] = ww;
        }
        double tmid[1024];
        for (int c = 0; c < 1024; ++c) {
            double ww = 1.0;
            for (int x = 0; x < 5; ++x) if (((c >> x) & 1) == ((c >> (x + 5)) & 1)) ww *= r;
            tmid[c] = ww;
        }
        // Accumulate [Z, eq(o,x), eq(o,y), eq(x,ym), eq(o,ym), eq(x,y), eq(x,yp), eq(o,yp)] — all nonnegative!
        // Note: eq(u,v) => <su sv> = 2*P(eq) - 1!
        std::vector<std::array<double, 8>> acc(nthr);
        for (auto& a : acc) a.fill(0.0);
        int pairs[7][2] = {{io, ix}, {io, iy}, {ix, iym}, {io, iym}, {ix, iy}, {ix, iyp}, {io, iyp}};
        #pragma omp parallel num_threads(nthr)
        {
            assert_rounding_mode(mode);
            int tid = omp_get_thread_num();
            auto& ac = acc[tid];
            #pragma omp for schedule(static)
            for (int hi = 0; hi < (1 << 10); ++hi) {
                double wh = thi[hi]; int base = hi << 15; int h5 = (hi & 31) << 5;
                for (int lo = 0; lo < (1 << 15); ++lo) {
                    int s = base | lo;
                    double w = ((L[s] * L[s]) * (wh * tlo[lo])) * tmid[h5 | (lo >> 10)];
                    ac[0] += w;
                    for (int p = 0; p < 7; ++p)
                        if (((s >> pairs[p][0]) & 1) == ((s >> pairs[p][1]) & 1)) ac[1 + p] += w;
                }
            }
        }
        assert_rounding_mode(mode);
        std::array<double, 8> tot{}; tot.fill(0.0);
        for (int t = 0; t < nthr; ++t) for (int k = 0; k < 8; ++k) tot[k] += acc[t][k];
        (void)iz;
        return tot;
    };
    auto L_hi = run_no_pin(FE_UPWARD, rL_hi, rL_hi, false, true);
    auto L_lo = run_no_pin(FE_DOWNWARD, rL_lo, rL_lo, false, false);
    auto H_hi = run_no_pin(FE_UPWARD, rH_hi, leaf_hi, true, true);
    auto H_lo = run_no_pin(FE_DOWNWARD, rH_lo, leaf_lo, true, false);
    const char* names[7] = {"ox", "oy", "x_ym", "o_ym", "xy", "x_yp", "o_yp"};
    for (int p = 0; p < 7; ++p) {
        assert_rounding_mode(FE_DOWNWARD);
        double lo_v = (2.0 * L_lo[1 + p]) / L_hi[0] - 1.0;
        assert_rounding_mode(FE_UPWARD);
        double hi_v = (2.0 * L_hi[1 + p]) / L_lo[0] - 1.0;
        out_map[std::string("L_") + names[p]] = {lo_v, hi_v};
        assert_rounding_mode(FE_DOWNWARD);
        double hlo_v = (2.0 * H_lo[1 + p]) / H_hi[0] - 1.0;
        assert_rounding_mode(FE_UPWARD);
        double hhi_v = (2.0 * H_hi[1 + p]) / H_lo[0] - 1.0;
        out_map[std::string("H_") + names[p]] = {hlo_v, hhi_v};
    }
}

static void print_json_iv(FILE* fp, double lo, double hi) {
    std::fprintf(fp, "[\"%s\", \"%s\"]", hx(lo).c_str(), hx(hi).c_str());
}

static void print_case_json(FILE* fp, const std::string& key, const RawGResult& r, bool comma) {
    std::fprintf(fp, "  \"%s\": {\n", key.c_str());
    std::fprintf(fp, "    \"nW\": %d,\n", r.nW);
    std::fprintf(fp, "    \"W_mult\": [");
    for (int i = 0; i < r.nW; ++i) std::fprintf(fp, "%s%d", i ? ", " : "", r.W_mult[i]);
    std::fprintf(fp, "],\n    \"Z0\": ");
    print_json_iv(fp, r.Z0_lo, r.Z0_hi);
    std::fprintf(fp, ",\n    \"g\": ");
    print_json_iv(fp, r.g_lo, r.g_hi);
    std::fprintf(fp, ",\n    \"G_lo\": [");
    for (size_t i = 0; i < r.G_lo.size(); ++i) std::fprintf(fp, "%s\"%s\"", i ? ", " : "", hx(r.G_lo[i]).c_str());
    std::fprintf(fp, "],\n    \"G_hi\": [");
    for (size_t i = 0; i < r.G_hi.size(); ++i) std::fprintf(fp, "%s\"%s\"", i ? ", " : "", hx(r.G_hi[i]).c_str());
    std::fprintf(fp, "],\n    \"U_hi\": [");
    for (size_t i = 0; i < r.U_hi.size(); ++i) std::fprintf(fp, "%s\"%s\"", i ? ", " : "", hx(r.U_hi[i]).c_str());
    std::fprintf(fp, "]\n  }%s\n", comma ? "," : "");
}

int main(int argc, char** argv) {
    const char* out_path = (argc > 1) ? argv[1] : "data/cert_557_intervals.json";
    // Quick runtime canary for both modes
    assert_rounding_mode(FE_DOWNWARD);
    assert_rounding_mode(FE_UPWARD);
    if (argc > 2 && std::strcmp(argv[2], "--selftest") == 0) {
        std::printf("SELFTEST OK (FE_DOWNWARD and FE_UPWARD canaries pass)\n");
        return 0;
    }

    FILE* fp = std::fopen(out_path, "w");
    if (!fp) { std::perror("fopen"); return 1; }
    std::fprintf(fp, "{\n");

    struct BoxDef { std::string tag; uint64_t pL, qL, pH, qH; bool full4; };
    std::vector<BoxDef> boxes = {
        {"box_3_2__8_5", 3, 2, 8, 5, true},
        {"box_7_5__17_10", 7, 5, 17, 10, false},
        {"box_4_3__7_4", 4, 3, 7, 4, false},
        {"box_5_4__2_1", 5, 4, 2, 1, false},
    };
    int lp = 0;
    int Nz = 7;

    std::fprintf(fp, "\"meta\": {\"geometry\": \"5x5x7_Lfree_Hsideleaf\", \"Nz\": %d, \"leaf_parity\": %d, \"rounding\": \"IEEE754_binary64_FE_DOWNWARD_FE_UPWARD\"},\n", Nz, lp);
    std::fprintf(fp, "\"boxes\": {\n");

    for (size_t bi = 0; bi < boxes.size(); ++bi) {
        const auto& B = boxes[bi];
        double rL_lo, rL_hi, rH_lo, rH_hi, leaf_lo, leaf_hi;
        uint64_t ln, ld;
        exact_dyadic_enclosure(B.pL, B.qL, rL_lo, rL_hi);
        exact_dyadic_enclosure(B.pH, B.qH, rH_lo, rH_hi);
        exact_leaf_enclosure(B.pH, B.qH, leaf_lo, leaf_hi, ln, ld);
        std::fprintf(stderr, "Box %s: L=%llu/%llu H=%llu/%llu leaf=%llu/%llu\n",
                     B.tag.c_str(), (unsigned long long)B.pL, (unsigned long long)B.qL,
                     (unsigned long long)B.pH, (unsigned long long)B.qH,
                     (unsigned long long)ln, (unsigned long long)ld);

        std::fprintf(fp, "\"%s\": {\n", B.tag.c_str());
        std::fprintf(fp, "  \"pL\": %llu, \"qL\": %llu, \"pH\": %llu, \"qH\": %llu,\n",
                     (unsigned long long)B.pL, (unsigned long long)B.qL,
                     (unsigned long long)B.pH, (unsigned long long)B.qH);
        std::fprintf(fp, "  \"leaf_num\": %llu, \"leaf_den\": %llu,\n", (unsigned long long)ln, (unsigned long long)ld);
        std::fprintf(fp, "  \"rL_iv\": "); print_json_iv(fp, rL_lo, rL_hi); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"rH_iv\": "); print_json_iv(fp, rH_lo, rH_hi); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"leaf_iv\": "); print_json_iv(fp, leaf_lo, leaf_hi); std::fprintf(fp, ",\n");

        // 1. DCT rho intervals
        std::map<std::string, std::pair<double,double>> rho_m;
        dct_rho_intervals(rL_lo, rL_hi, rH_lo, rH_hi, leaf_lo, leaf_hi, lp, rho_m);
        std::fprintf(fp, "  \"rho_G\": {\n");
        size_t rk = 0;
        for (auto& [k, v] : rho_m) {
            std::fprintf(fp, "    \"%s\": ", k.c_str());
            print_json_iv(fp, v.first, v.second);
            std::fprintf(fp, "%s\n", (++rk < rho_m.size()) ? "," : "");
        }
        std::fprintf(fp, "  },\n");

        // 2. norm5 intervals (by exact D4 + z-reflection symmetry: arm0==arm1==arm2==arm3, arm4==arm5, e1c_222==e1c_224)
        std::fprintf(fp, "  \"norm5\": {\n");
        auto n0 = norm5_interval(B.pH, B.qH, rH_lo, rH_hi, leaf_lo, leaf_hi, lp, 0);
        auto n4 = norm5_interval(B.pH, B.qH, rH_lo, rH_hi, leaf_lo, leaf_hi, lp, 4);
        auto n1 = n0, n2 = n0, n3 = n0, n5 = n4;
        auto nc_323 = norm5_interval(B.pH, B.qH, rH_lo, rH_hi, leaf_lo, leaf_hi, lp, 1, {{vid5(1,1), vid5(2,1), 3}});
        auto nc_233 = norm5_interval(B.pH, B.qH, rH_lo, rH_hi, leaf_lo, leaf_hi, lp, 3, {{vid5(2,0), vid5(3,0), 3}});
        auto nc_222 = norm5_interval(B.pH, B.qH, rH_lo, rH_hi, leaf_lo, leaf_hi, lp, 5, {{vid5(2,1), vid5(3,1), 4}});
        auto nc_224 = nc_222;
        std::fprintf(fp, "    \"arm0\": "); print_json_iv(fp, n0.first, n0.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"arm1\": "); print_json_iv(fp, n1.first, n1.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"arm2\": "); print_json_iv(fp, n2.first, n2.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"arm3\": "); print_json_iv(fp, n3.first, n3.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"arm4\": "); print_json_iv(fp, n4.first, n4.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"arm5\": "); print_json_iv(fp, n5.first, n5.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e1c_323\": "); print_json_iv(fp, nc_323.first, nc_323.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e1c_233\": "); print_json_iv(fp, nc_233.first, nc_233.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e1c_222\": "); print_json_iv(fp, nc_222.first, nc_222.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e1c_224\": "); print_json_iv(fp, nc_224.first, nc_224.second); std::fprintf(fp, "\n  },\n");

        // 3. Exact g_del intervals for 1pin, e4|e1=0, e4|e1=1 (all 4 w sites each; z=2 and z=4 are symmetric!)
        std::fprintf(fp, "  \"g_del\": {\n");
        auto gd_1_12 = g_del_interval(rL_lo, rL_hi, 3,2, 2,3, {}, {}, vid5(1,2), 3);
        auto gd_1_21 = g_del_interval(rL_lo, rL_hi, 3,2, 2,3, {}, {}, vid5(2,1), 3);
        auto gd_1_z  = g_del_interval(rL_lo, rL_hi, 3,2, 2,3, {}, {}, vid5(2,2), 2);
        auto gd_0_32 = g_del_interval(rL_lo, rL_hi, 1,2, 2,1, {}, {{vid5(2,1), vid5(3,1)}}, vid5(3,2), 3);
        auto gd_0_23 = g_del_interval(rL_lo, rL_hi, 1,2, 2,1, {}, {{vid5(2,1), vid5(3,1)}}, vid5(2,3), 3);
        auto gd_0_z  = g_del_interval(rL_lo, rL_hi, 1,2, 2,1, {}, {{vid5(2,1), vid5(3,1)}}, vid5(2,2), 2);
        auto gd_c_32 = g_del_interval(rL_lo, rL_hi, 1,2, 2,1, {{vid5(2,1), vid5(3,1)}}, {}, vid5(3,2), 3);
        auto gd_c_23 = g_del_interval(rL_lo, rL_hi, 1,2, 2,1, {{vid5(2,1), vid5(3,1)}}, {}, vid5(2,3), 3);
        auto gd_c_z  = g_del_interval(rL_lo, rL_hi, 1,2, 2,1, {{vid5(2,1), vid5(3,1)}}, {}, vid5(2,2), 2);
        std::fprintf(fp, "    \"1pin_123\": "); print_json_iv(fp, gd_1_12.first, gd_1_12.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"1pin_213\": "); print_json_iv(fp, gd_1_21.first, gd_1_21.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"1pin_z\": ");   print_json_iv(fp, gd_1_z.first, gd_1_z.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e4_0_323\": "); print_json_iv(fp, gd_0_32.first, gd_0_32.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e4_0_233\": "); print_json_iv(fp, gd_0_23.first, gd_0_23.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e4_0_z\": ");   print_json_iv(fp, gd_0_z.first, gd_0_z.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e4_1_323\": "); print_json_iv(fp, gd_c_32.first, gd_c_32.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e4_1_233\": "); print_json_iv(fp, gd_c_23.first, gd_c_23.second); std::fprintf(fp, ",\n");
        std::fprintf(fp, "    \"e4_1_z\": ");   print_json_iv(fp, gd_c_z.first, gd_c_z.second); std::fprintf(fp, "\n  },\n");

        // 4. Full cases (L_free and H_sideleaf)
        std::vector<CaseSpec> specs = {
            {"1pin", 2,2, 3,2, 2,3, {}, {}},
            {"e4_0", 2,2, 1,2, 2,1, {}, {{{2,1},{3,1}}}},
            {"e4_1", 2,2, 1,2, 2,1, {{{2,1},{3,1}}}, {}},
        };
        if (B.full4) {
            specs.push_back({"e2_0",  2,2, 1,2, 2,3, {}, {{{2,3},{1,3}}}, 3,2});
            specs.push_back({"e2_1",  2,2, 1,2, 2,3, {{{2,3},{1,3}}}, {}, 3,2});
            specs.push_back({"e3_00", 2,2, 3,2, 2,1, {}, {{{2,1},{3,1}},{{2,1},{1,1}}}, 1,2});
            specs.push_back({"e3_10", 2,2, 3,2, 2,1, {{{2,1},{3,1}}}, {{{2,1},{1,1}}}, 1,2});
            specs.push_back({"e3_01", 2,2, 3,2, 2,1, {{{2,1},{1,1}}}, {{{2,1},{3,1}}}, 1,2});
            specs.push_back({"e3_11", 2,2, 3,2, 2,1, {{{2,1},{3,1}},{{2,1},{1,1}}}, {}, 1,2});
        }
        std::fprintf(fp, "  \"cases\": {\n");
        for (size_t ci = 0; ci < specs.size(); ++ci) {
            const auto& sp = specs[ci];
            auto rL = eval_case_interval(sp, Nz, rL_lo, rL_hi, rL_lo, rL_hi, false, -1);
            auto rH = eval_case_interval(sp, Nz, rH_lo, rH_hi, leaf_lo, leaf_hi, true, lp);
            print_case_json(fp, sp.name + "_L", rL, true);
            print_case_json(fp, sp.name + "_H", rH, ci + 1 < specs.size());
        }
        std::fprintf(fp, "  }\n");
        std::fprintf(fp, "}%s\n", (bi + 1 < boxes.size()) ? "," : "");
    }
    std::fprintf(fp, "}\n}\n");
    std::fclose(fp);
    std::fprintf(stderr, "Wrote %s\n", out_path);
    return 0;
}
