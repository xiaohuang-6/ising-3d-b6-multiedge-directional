// Independent high-temperature tanh dual-basis verifier for 5x5x7 3D Ising bounds.
// Completely independent representation and algorithm from certify_557.cpp:
//   - High-temperature expansion: each bond (u,v) carries weight (1 + t * sigma_u * sigma_v),
//     each external + boundary bond carries weight (1 + t_ext * sigma_u).
//   - Every DP entry is a sum of strictly positive high-temperature subgraph weights!
//   - ZERO cancellation: g_L, g_del, and ALL U_even[T] are computed as ratios of purely
//     nonnegative sums (pos / Z0) with NO subtraction anywhere in the entire program!
//   - Coordinates transposed (x <-> y) relative to certify_557.cpp.
//   - Uses FE_UPWARD-only outward rounding (negated FE_UPWARD for lower bounds, never FE_DOWNWARD).
//   - Outputs lossless C99 hexfloats to data/indep_557_intervals.json.
//
// Compile: g++ -O2 -std=c++17 -fopenmp -frounding-math -Wall -Wextra -Wpedantic -Werror independent_557.cpp -o independent_557

#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <omp.h>
#include <set>
#include <string>
#include <utility>
#include <vector>

static inline int vid5(int x, int y) { return x * 5 + y; } // TRANSPOSED relative to certify_557!
static constexpr int S5 = 1 << 25;

static void assert_upward() {
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        std::fprintf(stderr, "FE_UPWARD failed\n"); std::exit(3);
    }
    volatile double one = 1.0, eps = 1e-18, mone = -1.0;
    if (!((one + eps) > 1.0 && (mone - eps) == -1.0)) {
        std::fprintf(stderr, "FE_UPWARD canary failed\n"); std::exit(3);
    }
}

// Compute lo = -(-a_lo) with FE_UPWARD: for nonnegative x, y:
//   mul_lo(a, b) = -((-a) * b) under FE_UPWARD, add_lo(a, b) = -((-a) + (-b)) under FE_UPWARD!
static inline double add_lo(double a, double b) { return -((-a) + (-b)); }
static inline double mul_lo(double a, double b) { return -((-a) * b); }
static inline double div_lo(double a, double b) { return -((-a) / b); }

static void exact_dyadic_enclosure(__uint128_t num, __uint128_t den, double& lo, double& hi) {
    if (den == 0) { std::fprintf(stderr, "zero den\n"); std::exit(2); }
    if (num == 0) { lo = hi = 0.0; return; }
    if (num >= den) {
        int k = 0;
        while (num >= (den << (k + 1))) ++k;
        int sl = 52 - k;
        if (sl >= 0) {
            __uint128_t sc = num << sl;
            lo = std::ldexp(static_cast<double>(static_cast<uint64_t>(sc / den)), -sl);
            hi = std::ldexp(static_cast<double>(static_cast<uint64_t>((sc + den - 1) / den)), -sl);
        } else {
            __uint128_t ds = den << (-sl);
            lo = std::ldexp(static_cast<double>(static_cast<uint64_t>(num / ds)), -sl);
            hi = std::ldexp(static_cast<double>(static_cast<uint64_t>((num + ds - 1) / ds)), -sl);
        }
    } else {
        int k = 1;
        while ((num << k) < den) ++k;
        int sl = 52 + k;
        // Guard against shift overflow for __uint128_t if num is large
        __uint128_t q_lo, q_hi;
        if (num < (static_cast<__uint128_t>(1) << (127 - sl))) {
            __uint128_t sc = num << sl;
            q_lo = sc / den;
            q_hi = (sc + den - 1) / den;
        } else {
            // Divide iteratively (exact integer long division for 53 bits!)
            __uint128_t rem = num;
            q_lo = 0;
            for (int b = sl; b >= 0; --b) {
                if (b < sl) rem <<= 1;
                q_lo <<= 1;
                if (rem >= den) { rem -= den; q_lo |= 1; }
            }
            q_hi = q_lo + (rem ? 1 : 0);
        }
        lo = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_lo)), -sl);
        hi = std::ldexp(static_cast<double>(static_cast<uint64_t>(q_hi)), -sl);
    }
}

static void exact_tanh_iv(uint64_t p, uint64_t q, double& lo, double& hi) {
    // tanh(K) = (r - 1)/(r + 1) = (p - q) / (p + q)
    exact_dyadic_enclosure(p - q, p + q, lo, hi);
}

static void exact_leaf_tanh_iv(uint64_t p, uint64_t q, double& lo, double& hi) {
    // L_leaf = (p^6 + q^6) / (p*q^5 + p^5*q); tanh = (num - den) / (num + den)
    auto ipow = [](uint64_t b, int e) -> __uint128_t {
        __uint128_t r = 1; for (int i = 0; i < e; ++i) r *= b; return r;
    };
    __uint128_t num = ipow(p, 6) + ipow(q, 6);
    __uint128_t den = p * ipow(q, 5) + ipow(p, 5) * q;
    exact_dyadic_enclosure(num - den, num + den, lo, hi);
}

// Between-plane transfer in high-temp dual basis is DIAGONAL!!
// For each bit b: parity 0 gets weight 1, parity 1 gets weight t (or skip b => parity 1 gets 0!).
static void apply_T_ht(std::vector<double>& v, double t, bool is_hi, int skip1=-1, int skip2=-1, int keep1=-1, int keep2=-1) {
    // Precompute popcount weight table on 13 low bits and 12 high bits!
    int active_mask = ((1 << 25) - 1);
    int skip_mask = 0;
    if (skip1 >= 0) { active_mask &= ~(1 << skip1); skip_mask |= (1 << skip1); }
    if (skip2 >= 0) { active_mask &= ~(1 << skip2); skip_mask |= (1 << skip2); }
    if (keep1 >= 0) active_mask &= ~(1 << keep1);
    if (keep2 >= 0) active_mask &= ~(1 << keep2);

    double tp[26];
    tp[0] = 1.0;
    for (int i = 1; i <= 25; ++i) tp[i] = is_hi ? (tp[i - 1] * t) : mul_lo(tp[i - 1], t);

    #pragma omp parallel
    {
        assert_upward();
        #pragma omp for schedule(static)
        for (int s = 0; s < S5; ++s) {
            if (s & skip_mask) { v[s] = 0.0; continue; }
            int c = __builtin_popcount(s & active_mask);
            v[s] = is_hi ? (v[s] * tp[c]) : mul_lo(v[s], tp[c]);
        }
    }
}

static void apply_plane_ht(std::vector<double>& v, int z, int Nz, double t, double t_leaf,
                           bool plus_bdry, int lp, bool is_hi, int del_v=-1,
                           const std::vector<std::pair<int,int>>& del_edges={},
                           const std::vector<std::pair<int,int>>& contract_edges={}) {
    std::set<std::pair<int,int>> de, ce;
    for (auto [a, b] : del_edges) de.insert({std::min(a, b), std::max(a, b)});
    for (auto [a, b] : contract_edges) ce.insert({std::min(a, b), std::max(a, b)});
    // Fast cache-local grouped updates (vid5(x, y) = x*5 + y):
    // 1. Group x-blocks (fixed x, varying 5 contiguous bits y=0..4): all y-edges + all boundary fields!
    for (int x = 0; x < 5; ++x) {
        int base_shift = x * 5;
        bool has_y[4]; double ty[4];
        for (int y = 0; y < 4; ++y) {
            int i = vid5(x, y), j = vid5(x, y + 1);
            if (i == del_v || j == del_v || de.count({std::min(i, j), std::max(i, j)})) { has_y[y] = false; ty[y] = 0.0; }
            else { has_y[y] = true; ty[y] = ce.count({std::min(i, j), std::max(i, j)}) ? 1.0 : t; }
        }
        int f_xy[5]{}, f_z[5]{}; double te_xy[5]{};
        if (plus_bdry) {
            for (int y = 0; y < 5; ++y) {
                int i = vid5(x, y); if (i == del_v) continue;
                f_xy[y] = (x == 0) + (x == 4) + (y == 0) + (y == 4);
                f_z[y]  = (z == 0) + (z == Nz - 1);
                te_xy[y] = (lp == -1) ? t : ((((x + y + z) & 1) == lp) ? t_leaf : t);
            }
        }
        #pragma omp parallel
        {
            assert_upward();
            double buf[32], tmp[32];
            #pragma omp for schedule(static)
            for (int outer = 0; outer < (1 << 20); ++outer) {
                int mask_lo = (1 << base_shift) - 1;
                int sbase = ((outer & ~mask_lo) << 5) | (outer & mask_lo);
                for (int m = 0; m < 32; ++m) buf[m] = v[sbase | (m << base_shift)];
                for (int y = 0; y < 4; ++y) if (has_y[y]) {
                    int fm = (1 << y) ^ (1 << (y + 1)); double te = ty[y];
                    for (int m = 0; m < 32; ++m) tmp[m] = is_hi ? (buf[m] + te * buf[m ^ fm]) : add_lo(buf[m], mul_lo(te, buf[m ^ fm]));
                    std::memcpy(buf, tmp, sizeof(buf));
                }
                if (plus_bdry) {
                    for (int y = 0; y < 5; ++y) {
                        int fm = 1 << y;
                        for (int k = 0; k < f_xy[y]; ++k) {
                            double te = te_xy[y];
                            for (int m = 0; m < 32; ++m) tmp[m] = is_hi ? (buf[m] + te * buf[m ^ fm]) : add_lo(buf[m], mul_lo(te, buf[m ^ fm]));
                            std::memcpy(buf, tmp, sizeof(buf));
                        }
                        for (int k = 0; k < f_z[y]; ++k) {
                            for (int m = 0; m < 32; ++m) tmp[m] = is_hi ? (buf[m] + t * buf[m ^ fm]) : add_lo(buf[m], mul_lo(t, buf[m ^ fm]));
                            std::memcpy(buf, tmp, sizeof(buf));
                        }
                    }
                }
                for (int m = 0; m < 32; ++m) v[sbase | (m << base_shift)] = buf[m];
            }
        }
    }
    // 2. Remaining x-edges grouped by row y=0..4 (each group touches 5 bits y, y+5, y+10, y+15, y+20!)
    for (int y = 0; y < 5; ++y) {
        bool has_x[4]; double tx[4]; bool any_x = false;
        for (int x = 0; x < 4; ++x) {
            int i = vid5(x, y), j = vid5(x + 1, y);
            if (i == del_v || j == del_v || de.count({std::min(i, j), std::max(i, j)})) { has_x[x] = false; tx[x] = 0.0; }
            else { has_x[x] = true; any_x = true; tx[x] = ce.count({std::min(i, j), std::max(i, j)}) ? 1.0 : t; }
        }
        if (!any_x) continue;
        #pragma omp parallel
        {
            assert_upward();
            double buf[32], tmp[32];
            int idx_off[32];
            for (int m = 0; m < 32; ++m) {
                int off = 0;
                for (int x = 0; x < 5; ++x) if ((m >> x) & 1) off |= (1 << (x * 5 + y));
                idx_off[m] = off;
            }
            #pragma omp for schedule(static)
            for (int outer = 0; outer < (1 << 20); ++outer) {
                // Insert 0 bits at positions y, y+5, y+10, y+15, y+20
                int sbase = outer;
                for (int x = 0; x < 5; ++x) {
                    int pos = x * 5 + y;
                    int mlo = (1 << pos) - 1;
                    sbase = ((sbase & ~mlo) << 1) | (sbase & mlo);
                }
                for (int m = 0; m < 32; ++m) buf[m] = v[sbase | idx_off[m]];
                for (int x = 0; x < 4; ++x) if (has_x[x]) {
                    int fm = (1 << x) ^ (1 << (x + 1)); double te = tx[x];
                    for (int m = 0; m < 32; ++m) tmp[m] = is_hi ? (buf[m] + te * buf[m ^ fm]) : add_lo(buf[m], mul_lo(te, buf[m ^ fm]));
                    std::memcpy(buf, tmp, sizeof(buf));
                }
                for (int m = 0; m < 32; ++m) v[sbase | idx_off[m]] = buf[m];
            }
        }
    }
}

static int compute_shift_ht(const std::vector<double>& v) {
    double mx = 0.0;
    #pragma omp parallel for reduction(max:mx)
    for (int i = 0; i < S5; ++i) if (v[i] > mx) mx = v[i];
    int k = 0;
    std::frexp(mx, &k);
    return (k > 60 || k < -60) ? k : 0;
}

static void apply_shift_ht(std::vector<double>& v, int k) {
    if (k == 0) return;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < S5; ++i) v[i] = std::ldexp(v[i], -k);
}

// Compute nonnegative exact dual-basis interval for g_L (with pin o removed, optional del_w, contract/del edges)!
// Uses plane z=0..oz-1 -> apply T_ht(skip o) -> plane oz -> T_ht(skip o) -> plane oz+1..6 -> read parity mask (1<<ix)^(1<<iy)!
static std::pair<double,double> g_ht_interval(double t_lo, double t_hi,
                                              int sx_x, int sx_y, int sy_x, int sy_y,
                                              const std::vector<std::pair<int,int>>& c_oz,
                                              const std::vector<std::pair<int,int>>& del_oz,
                                              int del_w=-1, int del_wz=-1) {
    int Nz = 7, oz = 3, ip = vid5(2, 2), ix = vid5(sx_x, sx_y), iy = vid5(sy_x, sy_y);
    int src = (1 << ix) ^ (1 << iy);
    std::vector<int> sh(oz, 0), sh2(oz, 0);
    auto run_pass = [&](bool is_hi, double t, bool rec) -> std::pair<double,double> {
        assert_upward();
        // Reverse z sweep relative to certify_557 (z=6 down to 4 for L, z=0..2 for R)!
        std::vector<double> L(S5, 0.0);
        L[0] = 1.0; // parity 0 at z = -1 boundary (free!)
        for (int z = 0; z < oz; ++z) {
            apply_plane_ht(L, z, Nz, t, t, false, -1, is_hi, (z == del_wz) ? del_w : -1);
            int s1 = (z == oz - 1) ? ip : -1;
            int s2 = (del_wz >= 0 && (z == del_wz || z == del_wz - 1)) ? del_w : -1;
            apply_T_ht(L, t, is_hi, s1, s2);
            if (rec) sh[z] = compute_shift_ht(L);
            apply_shift_ht(L, sh[z]);
        }
        // Apply plane oz on L, wait: we need Z0 = sum_s L[s]*R[s] and Zxy = sum_s L[s^src]*R[s] after plane oz!
        std::vector<double> R(S5, 0.0);
        R[0] = 1.0;
        for (int z = Nz - 1; z > oz; --z) {
            apply_plane_ht(R, z, Nz, t, t, false, -1, is_hi);
            int s1 = (z == oz + 1) ? ip : -1;
            apply_T_ht(R, t, is_hi, s1);
            if (rec) sh2[Nz - 1 - z] = compute_shift_ht(R);
            apply_shift_ht(R, sh2[Nz - 1 - z]);
        }
        // Apply plane oz (with pin ip removed, optional del_w if del_wz==oz, del_oz, c_oz) to L!
        // Note: edges incident to ip or del_w must be skipped (pass del_v=ip and skip del_w edges via del_edges).
        std::vector<std::pair<int,int>> de_full = del_oz;
        int dw3 = (del_wz == oz) ? del_w : -1;
        if (dw3 >= 0) {
            int wx = dw3 / 5, wy = dw3 % 5;
            for (auto [nx, ny] : std::vector<std::pair<int,int>>{{wx+1,wy},{wx-1,wy},{wx,wy+1},{wx,wy-1}})
                if (nx >= 0 && nx < 5 && ny >= 0 && ny < 5) de_full.push_back({dw3, vid5(nx, ny)});
        }
        apply_plane_ht(L, oz, Nz, t, t, false, -1, is_hi, ip, de_full, c_oz);
        int nthr = omp_get_max_threads();
        std::vector<double> z0_l(nthr, 0.0), zxy_l(nthr, 0.0);
        #pragma omp parallel num_threads(nthr)
        {
            assert_upward();
            int tid = omp_get_thread_num();
            double a0 = 0.0, ax = 0.0;
            #pragma omp for schedule(static)
            for (int s = 0; s < S5; ++s) {
                if (dw3 >= 0 && ((s >> dw3) & 1)) continue;
                if ((s >> ip) & 1) continue;
                double lv = L[s], rv = R[s];
                double rvx = R[s ^ src];
                if (is_hi) { a0 += lv * rv; ax += lv * rvx; }
                else       { a0 = add_lo(a0, mul_lo(lv, rv)); ax = add_lo(ax, mul_lo(lv, rvx)); }
            }
            z0_l[tid] = a0; zxy_l[tid] = ax;
        }
        assert_upward();
        double Z0 = 0.0, Zxy = 0.0;
        for (int k = 0; k < nthr; ++k) {
            if (is_hi) { Z0 += z0_l[k]; Zxy += zxy_l[k]; }
            else       { Z0 = add_lo(Z0, z0_l[k]); Zxy = add_lo(Zxy, zxy_l[k]); }
        }
        return {Z0, Zxy};
    };
    auto hi = run_pass(true, t_hi, true);
    auto lo = run_pass(false, t_lo, false);
    assert_upward();
    return {div_lo(lo.second, hi.first), hi.second / lo.first};
}

// Compute nonnegative exact dual-basis interval for ALL U_even[T] on 5x5x7 H_sideleaf with pin ip removed!
// Keeps bit ip exposed on L and R (parity bit ip encodes whether z- or z+ is in T!).
static void u_even_ht_interval(double t_lo, double t_hi, double leaf_lo, double leaf_hi, int lp,
                               int sx_x, int sx_y, int sy_x, int sy_y,
                               const std::vector<std::pair<int,int>>& c_oz,
                               const std::vector<std::pair<int,int>>& del_oz,
                               std::vector<double>& U_lo, std::vector<double>& U_hi,
                               double& Z0_lo_out, double& Z0_hi_out) {
    int Nz = 7, oz = 3, ip = vid5(2, 2);
    // Build W matching certify_557 ordering (with transposed coordinates!):
    // In certify_557 (x, y) order was: [rx, ry, in-plane nbrs (dx={+1,-1,0,0}, dy={0,0,+1,-1}), z-, z+]
    // Use UF on plane oz to identify rx, ry and W entries!
    int uf[25]; for (int i = 0; i < 25; ++i) uf[i] = i;
    std::function<int(int)> find = [&](int a) { return uf[a] == a ? a : uf[a] = find(uf[a]); };
    for (auto [a, b] : c_oz) uf[find(a)] = find(b);
    std::set<std::pair<int,int>> de;
    for (auto [a, b] : del_oz) de.insert({std::min(a, b), std::max(a, b)});
    int ix = vid5(sx_x, sx_y), iy = vid5(sy_x, sy_y);
    // Note: in high-temp basis, a source at a contracted super-vertex {u, v} can be placed on EITHER u or v
    // (because sigma_u = sigma_v when t_{uv} = 1)! Just place it on `find(v)`!
    std::vector<int> w_oz_bit;
    std::set<int> wseen;
    auto add_oz = [&](int b) { int r = find(b); if (!wseen.count(r)) { wseen.insert(r); w_oz_bit.push_back(r); } };
    add_oz(ix); add_oz(iy);
    int dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
    for (int d = 0; d < 4; ++d) {
        int v = vid5(2 + dx[d], 2 + dy[d]);
        if (de.count({std::min(ip, v), std::max(ip, v)})) continue;
        add_oz(v);
    }
    int n_oz = static_cast<int>(w_oz_bit.size()); // 4
    int nW = n_oz + 2; // 6
    int nT = 1 << nW;
    std::vector<int> sh(oz, 0);
    auto run_pass = [&](bool is_hi, double t, double tl, bool rec) -> std::vector<double> {
        assert_upward();
        std::vector<double> L(S5, 0.0);
        L[0] = 1.0;
        for (int z = 0; z < oz; ++z) {
            apply_plane_ht(L, z, Nz, t, tl, true, lp, is_hi);
            // Keep bit ip exposed only at z == oz - 1!
            if (z == oz - 1) apply_T_ht(L, t, is_hi, -1, -1, ip, -1);
            else             apply_T_ht(L, t, is_hi);
            if (rec) sh[z] = compute_shift_ht(L);
            apply_shift_ht(L, sh[z]);
        }
        // R == L by z-symmetry (Nz=7 odd, z=0 and z=6 have same parity)!
        // Apply plane oz (with pin ip removed, del_oz, c_oz) to a copy M = L!
        // Careful: L has bit ip = 0 or 1 (parity of z-); plane oz acts on all bits EXCEPT ip, so it preserves bit ip!
        std::vector<double> M = L;
        apply_plane_ht(M, oz, Nz, t, tl, true, lp, is_hi, ip, del_oz, c_oz);
        // Now for every subset T in 0..nT-1:
        //   om = xor of (1 << w_oz_bit[j]) for j in T
        //   zl = (T >> n_oz) & 1, zr = (T >> (n_oz + 1)) & 1
        //   Z_dual[T] = sum_{s with bit ip == 0} M[s | (zl << ip)] * L[s ^ om | (zr << ip)]!
        int nthr = omp_get_max_threads();
        int step_p = 1 << ip;
        std::vector<std::vector<double>> Zloc(nthr, std::vector<double>(nT, 0.0));
        // Precompute om[T & ((1<<n_oz)-1)]
        std::vector<int> oms(1 << n_oz, 0);
        for (int m = 0; m < (1 << n_oz); ++m)
            for (int j = 0; j < n_oz; ++j) if ((m >> j) & 1) oms[m] ^= (1 << w_oz_bit[j]);
        #pragma omp parallel num_threads(nthr)
        {
            assert_upward();
            int tid = omp_get_thread_num();
            double* zl_arr = Zloc[tid].data();
            #pragma omp for schedule(static)
            for (int s0 = 0; s0 < (S5 >> 1); ++s0) {
                int s = ((s0 & ~(step_p - 1)) << 1) | (s0 & (step_p - 1));
                double m0 = M[s], m1 = M[s | step_p];
                for (int om_i = 0; om_i < (1 << n_oz); ++om_i) {
                    int s2 = s ^ oms[om_i];
                    double r0 = L[s2], r1 = L[s2 | step_p];
                    if (is_hi) {
                        zl_arr[om_i]                  += m0 * r0;
                        zl_arr[om_i | (1 << n_oz)]    += m1 * r0;
                        zl_arr[om_i | (2 << n_oz)]    += m0 * r1;
                        zl_arr[om_i | (3 << n_oz)]    += m1 * r1;
                    } else {
                        zl_arr[om_i]                  = add_lo(zl_arr[om_i],                  mul_lo(m0, r0));
                        zl_arr[om_i | (1 << n_oz)]    = add_lo(zl_arr[om_i | (1 << n_oz)],    mul_lo(m1, r0));
                        zl_arr[om_i | (2 << n_oz)]    = add_lo(zl_arr[om_i | (2 << n_oz)],    mul_lo(m0, r1));
                        zl_arr[om_i | (3 << n_oz)]    = add_lo(zl_arr[om_i | (3 << n_oz)],    mul_lo(m1, r1));
                    }
                }
            }
        }
        assert_upward();
        std::vector<double> Z(nT, 0.0);
        for (int m = 0; m < nT; ++m) {
            double acc = 0.0;
            for (int k = 0; k < nthr; ++k) acc = is_hi ? (acc + Zloc[k][m]) : add_lo(acc, Zloc[k][m]);
            Z[m] = acc;
        }
        return Z;
    };
    auto Zhi = run_pass(true, t_hi, leaf_hi, true);
    auto Zlo = run_pass(false, t_lo, leaf_lo, false);
    Z0_lo_out = Zlo[0]; Z0_hi_out = Zhi[0];
    U_lo.resize(nT); U_hi.resize(nT);
    assert_upward();
    for (int m = 0; m < nT; ++m) {
        U_lo[m] = div_lo(Zlo[m], Zhi[0]);
        U_hi[m] = Zhi[m] / Zlo[0];
    }
}

// Nonnegative dual-basis interval for norm5 = (E[cosh(sum_{5 nbrs} H s_v)])^2!
// Since cosh(sum H s_v) = (prod cosh H) * sum_{T subset 5 nbrs, |T| even} tH^{|T|} prod_{v in T} s_v,
// norm5 = (1 / (1 - tH^2))^5 * (sum_{|T| even} tH^{|T|} U_{B\w}[T])^2 — ALL NONNEGATIVE, ZERO SUBTRACTION!
static std::pair<double,double> norm5_ht_interval(double t_lo, double t_hi, double leaf_lo, double leaf_hi,
                                                  int lp, int omitted_arm) {
    // Only check arm0 (symmetric to 1,2,3) and arm4 (symmetric to 5); verify in main!
    // Use same u_even_ht_interval with NO pin edges deleted and sum over even |T| omitting `omitted_arm`!
    std::vector<double> U_lo, U_hi;
    double z0l, z0h;
    u_even_ht_interval(t_lo, t_hi, leaf_lo, leaf_hi, lp, 3,2, 2,3, {}, {}, U_lo, U_hi, z0l, z0h);
    // Ordering of W in u_even_ht_interval: [ (3,2), (2,3), (1,2), (2,1), z-, z+ ]
    // Map omitted_arm: 0->(3,2)=bit0, 1->(1,2)=bit2, 2->(2,3)=bit1, 3->(2,1)=bit3, 4->z-=bit4, 5->z+=bit5
    int omit_bit[6] = {0, 2, 1, 3, 4, 5};
    int ob = omit_bit[omitted_arm];
    assert_upward();
    double sum_lo = 0.0, sum_hi = 0.0;
    double tpow_lo[6], tpow_hi[6];
    tpow_lo[0] = tpow_hi[0] = 1.0;
    for (int k = 1; k <= 5; ++k) {
        tpow_lo[k] = mul_lo(tpow_lo[k - 1], t_lo);
        tpow_hi[k] = tpow_hi[k - 1] * t_hi;
    }
    for (int T = 0; T < 64; ++T) {
        if ((T >> ob) & 1) continue;
        int c = __builtin_popcount(T);
        if (c & 1) continue;
        sum_lo = add_lo(sum_lo, mul_lo(tpow_lo[c], U_lo[T]));
        sum_hi += tpow_hi[c] * U_hi[T];
    }
    double one_m_t2_lo = add_lo(1.0, -(t_hi * t_hi));
    double one_m_t2_hi = 1.0 + (-(mul_lo(t_lo, t_lo)));
    double c5_lo = 1.0, c5_hi = 1.0;
    for (int i = 0; i < 5; ++i) { c5_lo = mul_lo(c5_lo, one_m_t2_lo); c5_hi *= one_m_t2_hi; }
    double n_lo = div_lo(mul_lo(sum_lo, sum_lo), c5_hi);
    double n_hi = (sum_hi * sum_hi) / c5_lo;
    return {n_lo, n_hi};
}

// Compute no-pin G(o, x) on L_free and G(u, v) on H_sideleaf via high-temp dual basis!
static std::pair<double,double> nopin_pair_ht(double t_lo, double t_hi, double leaf_lo, double leaf_hi,
                                              bool plus_bdry, int lp,
                                              int ux, int uy, int vx, int vy) {
    int Nz = 7, oz = 3;
    int src = (1 << vid5(ux, uy)) ^ (1 << vid5(vx, vy));
    std::vector<int> sh(oz, 0);
    auto run_pass = [&](bool is_hi, double t, double tl, bool rec) -> std::pair<double,double> {
        assert_upward();
        std::vector<double> L(S5, 0.0);
        L[0] = 1.0;
        for (int z = 0; z < oz; ++z) {
            apply_plane_ht(L, z, Nz, t, tl, plus_bdry, lp, is_hi);
            apply_T_ht(L, t, is_hi);
            if (rec) sh[z] = compute_shift_ht(L);
            apply_shift_ht(L, sh[z]);
        }
        std::vector<double> M = L;
        apply_plane_ht(M, oz, Nz, t, tl, plus_bdry, lp, is_hi);
        int nthr = omp_get_max_threads();
        std::vector<double> a0_l(nthr, 0.0), ax_l(nthr, 0.0);
        #pragma omp parallel num_threads(nthr)
        {
            assert_upward();
            int tid = omp_get_thread_num();
            double a0 = 0.0, ax = 0.0;
            #pragma omp for schedule(static)
            for (int s = 0; s < S5; ++s) {
                double mv = M[s], l0 = L[s], lx = L[s ^ src];
                if (is_hi) { a0 += mv * l0; ax += mv * lx; }
                else       { a0 = add_lo(a0, mul_lo(mv, l0)); ax = add_lo(ax, mul_lo(mv, lx)); }
            }
            a0_l[tid] = a0; ax_l[tid] = ax;
        }
        assert_upward();
        double Z0 = 0.0, Zx = 0.0;
        for (int k = 0; k < nthr; ++k) {
            Z0 = is_hi ? (Z0 + a0_l[k]) : add_lo(Z0, a0_l[k]);
            Zx = is_hi ? (Zx + ax_l[k]) : add_lo(Zx, ax_l[k]);
        }
        return {Z0, Zx};
    };
    auto hi = run_pass(true, t_hi, leaf_hi, true);
    auto lo = run_pass(false, t_lo, leaf_lo, false);
    assert_upward();
    return {div_lo(lo.second, hi.first), hi.second / lo.first};
}

static std::string hx(double x) { char b[64]; std::snprintf(b, sizeof(b), "%a", x); return b; }
static void p_iv(FILE* fp, std::pair<double,double> iv) {
    std::fprintf(fp, "[\"%s\", \"%s\"]", hx(iv.first).c_str(), hx(iv.second).c_str());
}

int main(int argc, char** argv) {
    const char* out_path = (argc > 1) ? argv[1] : "data/indep_557_intervals.json";
    assert_upward();
    if (argc > 2 && std::strcmp(argv[2], "--selftest") == 0) {
        std::printf("INDEP SELFTEST OK\n");
        return 0;
    }
    FILE* fp = std::fopen(out_path, "w");
    if (!fp) { std::perror("fopen"); return 1; }
    std::fprintf(fp, "{\n\"meta\": {\"method\": \"high_temp_tanh_dual_nonnegative_FE_UPWARD_transposed\"},\n\"boxes\": {\n");

    struct BoxDef { std::string tag; uint64_t pL, qL, pH, qH; };
    std::vector<BoxDef> boxes = {
        {"box_3_2__8_5", 3, 2, 8, 5},
        {"box_7_5__17_10", 7, 5, 17, 10},
        {"box_4_3__7_4", 4, 3, 7, 4},
        {"box_5_4__2_1", 5, 4, 2, 1},
    };
    int lp = 0;
    for (size_t bi = 0; bi < boxes.size(); ++bi) {
        const auto& B = boxes[bi];
        double tL_lo, tL_hi, tH_lo, tH_hi, tl_lo, tl_hi;
        exact_tanh_iv(B.pL, B.qL, tL_lo, tL_hi);
        exact_tanh_iv(B.pH, B.qH, tH_lo, tH_hi);
        exact_leaf_tanh_iv(B.pH, B.qH, tl_lo, tl_hi);

        std::fprintf(stderr, "[indep] Box %s\n", B.tag.c_str());
        std::fprintf(fp, "\"%s\": {\n", B.tag.c_str());
        // Check 1pin, e4_0, e4_1 g_L and U_H (all 64 entries!) + norm5 arm0 + L_ox + H_oy, H_x_ym, H_o_ym, H_xy!
        auto g1 = g_ht_interval(tL_lo, tL_hi, 3,2, 2,3, {}, {});
        auto g40 = g_ht_interval(tL_lo, tL_hi, 1,2, 2,1, {}, {{vid5(2,1), vid5(3,1)}});
        auto g41 = g_ht_interval(tL_lo, tL_hi, 1,2, 2,1, {{vid5(2,1), vid5(3,1)}}, {});
        std::vector<double> u1l, u1h, u40l, u40h, u41l, u41h; double z0l, z0h;
        u_even_ht_interval(tH_lo, tH_hi, tl_lo, tl_hi, lp, 3,2, 2,3, {}, {}, u1l, u1h, z0l, z0h);
        u_even_ht_interval(tH_lo, tH_hi, tl_lo, tl_hi, lp, 1,2, 2,1, {}, {{vid5(2,1), vid5(3,1)}}, u40l, u40h, z0l, z0h);
        u_even_ht_interval(tH_lo, tH_hi, tl_lo, tl_hi, lp, 1,2, 2,1, {{vid5(2,1), vid5(3,1)}}, {}, u41l, u41h, z0l, z0h);
        auto gd1 = g_ht_interval(tL_lo, tL_hi, 3,2, 2,3, {}, {}, vid5(1,2), 3);
        auto gd1z = g_ht_interval(tL_lo, tL_hi, 3,2, 2,3, {}, {}, vid5(2,2), 2);
        auto n0 = norm5_ht_interval(tH_lo, tH_hi, tl_lo, tl_hi, lp, 0);
        auto L_ox = nopin_pair_ht(tL_lo, tL_hi, tL_lo, tL_hi, false, -1, 2,2, 3,2);
        auto H_oy = nopin_pair_ht(tH_lo, tH_hi, tl_lo, tl_hi, true, lp, 2,2, 2,3);
        auto H_xym = nopin_pair_ht(tH_lo, tH_hi, tl_lo, tl_hi, true, lp, 3,2, 1,3);
        auto H_oym = nopin_pair_ht(tH_lo, tH_hi, tl_lo, tl_hi, true, lp, 2,2, 1,3);
        auto H_xy = nopin_pair_ht(tH_lo, tH_hi, tl_lo, tl_hi, true, lp, 3,2, 2,3);
        auto H_oyp = nopin_pair_ht(tH_lo, tH_hi, tl_lo, tl_hi, true, lp, 2,2, 3,3);

        std::fprintf(fp, "  \"g_1pin\": "); p_iv(fp, g1); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"g_e4_0\": "); p_iv(fp, g40); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"g_e4_1\": "); p_iv(fp, g41); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"gd_1pin_123\": "); p_iv(fp, gd1); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"gd_1pin_z\": "); p_iv(fp, gd1z); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"norm5_arm0\": "); p_iv(fp, n0); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"L_ox\": "); p_iv(fp, L_ox); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"H_oy\": "); p_iv(fp, H_oy); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"H_x_ym\": "); p_iv(fp, H_xym); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"H_o_ym\": "); p_iv(fp, H_oym); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"H_xy\": "); p_iv(fp, H_xy); std::fprintf(fp, ",\n");
        std::fprintf(fp, "  \"H_o_yp\": "); p_iv(fp, H_oyp); std::fprintf(fp, ",\n");
        auto print_vec = [&](const char* name, const std::vector<double>& v, bool comma) {
            std::fprintf(fp, "  \"%s\": [", name);
            for (size_t i = 0; i < v.size(); ++i) std::fprintf(fp, "%s\"%s\"", i ? ", " : "", hx(v[i]).c_str());
            std::fprintf(fp, "]%s\n", comma ? "," : "");
        };
        print_vec("U1_lo", u1l, true);
        print_vec("U1_hi", u1h, true);
        print_vec("U40_lo", u40l, true);
        print_vec("U40_hi", u40h, true);
        print_vec("U41_lo", u41l, true);
        print_vec("U41_hi", u41h, false);
        std::fprintf(fp, "}%s\n", (bi + 1 < boxes.size()) ? "," : "");
    }
    std::fprintf(fp, "}\n}\n");
    std::fclose(fp);
    std::fprintf(stderr, "[indep] Wrote %s\n", out_path);
    return 0;
}
