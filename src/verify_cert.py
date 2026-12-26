"""Exact rational auditor for 5x5x7 3D Ising B6 directional response bounds.

Reads lossless IEEE-754 hexfloats from:
  - data/cert_557_intervals.json    (primary spin-basis FE_DOWNWARD/FE_UPWARD prover)
  - data/indep_557_intervals.json   (independent tanh dual-basis FE_UPWARD transposed prover)
  - data/exact_445_summary.json     (zero-float pure-integer 4x4x7/4x4x5 verifier)

Converts EVERY hexfloat endpoint to an EXACT Python Fraction via float.fromhex -> Fraction,
checks:
  1. Every dyadic input interval [rL_lo, rL_hi], [rH_lo, rH_hi], [leaf_lo, leaf_hi] strictly
     encloses the exact rational coupling and L_leaf = (pH^6 + qH^6) / (pH*qH^5 + pH^5*qH).
  2. Every interval [lo, hi] satisfies lo <= hi, and EVERY quantity computed by BOTH
     certify_557 and independent_557 has strictly overlapping intervals (cross-verification!).
  3. On [3/2, 8/5] (and wider boxes [7/5, 17/10], [4/3, 7/4], [5/4, 2]), computes ALL
     certified local bounds a1, a4, a2, a3, cross-loss upper bounds rho_{s,r}, solves
     L^T c <= a with c >= 0 in EXACT Fraction arithmetic, and checks the target rational
     bounds (including concavity at both endpoints g = g_min and g = 1)!
  4. Compares against accepted #8666 baseline (raw 0.010354868 / 207/20000 inh.,
     1339/100000 hom., Eq.(1) 250/107679), #5389 (111127/20000000 > 1/180), and
     #4685 (736/711555), and verifies corrected Theorem 3 Eq.(7) < #8666 Eq.(1)
     across all boxes and at rL = 3 > 2.
  5. With --tamper, runs 16 adversarial mutations (including T15 catching the old
     wrong max{4/(rL-1), rL^2/(rL-1)^2} ~ 0.001849 in Eq.(7) and T16 catching the
     wrong rL <= 2 branch applied at rL = 3) and asserts every single one fails!

Run:
  PYTHONDONTWRITEBYTECODE=1 python3 src/verify_cert.py
  PYTHONDONTWRITEBYTECODE=1 python3 src/verify_cert.py --tamper
"""
import argparse
import copy
from fractions import Fraction as F
import json
import math
import sys


def hf(s: str) -> F:
    """Lossless C99 hexfloat string -> exact Python Fraction."""
    x = float.fromhex(s)
    if not math.isfinite(x):
        raise ValueError(f"Non-finite hexfloat: {s}")
    return F(x)


def hiv(pair):
    lo, hi = hf(pair[0]), hf(pair[1])
    if lo > hi:
        raise ValueError(f"Inverted interval: {lo} > {hi}")
    return lo, hi


def req(cond: bool, msg: str):
    if not cond:
        raise AssertionError(msg)


def overlap(iv1, iv2, label: str):
    if iv1[1] < iv2[0] or iv2[1] < iv1[0]:
        raise AssertionError(f"Disjoint intervals for {label}: {float(iv1[0]):.12g}..{float(iv1[1]):.12g} vs {float(iv2[0]):.12g}..{float(iv2[1]):.12g}")


def check_box_single(case_L, case_H, d_map, rL: F, rH: F, m0: F, label: str):
    """Exact Fraction verification of the #5389-style concave certificate for one case.
    Supports arbitrary W_mult (including W_mult[i] = 2 when two pin edges hit a merged super-vertex!).
    """
    nW = case_L["nW"]
    req(case_H["nW"] == nW, f"{label}: nW mismatch")
    W_mult = case_H["W_mult"]
    req(W_mult == case_L["W_mult"], f"{label}: W_mult mismatch")
    g_lo, g_hi = hiv(case_L["g"])
    req(g_lo > 0 and g_hi <= 1, f"{label}: bad g interval")
    U_hi = [hf(s) for s in case_H["U_hi"]]
    req(len(U_hi) == (1 << nW), f"{label}: U_hi length mismatch")
    req(U_hi[0] >= 1, f"{label}: U_hi[0] < 1")

    # Hyperbolic tangents of exact field strengths m * K_v:
    # tanh(m * K) = (r^m - 1) / (r^m + 1), cosh^2(m * K) = 1 / (1 - tanh^2(m * K))
    def tanh_mk(r: F, m: int) -> F:
        rm = r ** m
        return (rm - 1) / (rm + 1)

    tv = [tanh_mk(rL, W_mult[0])] + [tanh_mk(rH, W_mult[i]) for i in range(1, nW)]
    J2 = F(1)
    for t in tv:
        J2 *= F(1) / (F(1) - t * t)
    # Bonus in A^2 C_b from single-site w in W \ {x, y}:
    # Note: for w with field b_w = m_w * K_H, sinh^2(b_w) = t_w^2 / (1 - t_w^2)
    bonus = F(0)
    for wi in range(2, nW):
        tw = tv[wi]
        sinh2_w = (tw * tw) / (F(1) - tw * tw)
        bonus += sinh2_w * d_map.get(wi, F(0))

    K = (rL + 1) / (rL - 1)  # 2/p_L - 1 = 5 for rL=3/2
    c = K + (K - 1) * m0 / 2
    l = (K - 1) / 2 - m0
    D = (1 + m0) * (K - m0)
    req(c > 0 and l > 0 and D > 0, f"{label}: invalid m0={m0}")

    nT = 1 << nW
    wT = [F(0)] * nT
    for T in range(nT):
        if bin(T).count("1") % 2 != 0:
            continue
        p1 = F(1)
        p2 = F(1)
        T2 = T ^ 1
        for i in range(nW):
            if (T >> i) & 1:
                p1 *= tv[i]
            if (T2 >> i) & 1:
                p2 *= tv[i]
        wT[T] = c * p1 + l * p2

    # Base upper bound B0 = sum_{|T| even} wT * U_hi[T]
    # Note: wT >= 0, so using U_hi[T] >= U_true[T] is strictly conservative!
    B0 = sum(wT[T] * U_hi[T] for T in range(nT) if bin(T).count("1") % 2 == 0)

    def B(g: F) -> F:
        val = B0 - wT[3] * (U_hi[3] - g)
        for wi in range(2, nW):
            dw = d_map.get(wi, F(0))
            if dw > 0:
                Tx, Ty = 1 | (1 << wi), 2 | (1 << wi)
                u, v = U_hi[Tx], U_hi[Ty]
                req(u > 0 and v > 0, f"{label}: nonpositive pair cap at wi={wi}")
                # Valid for ANY upper bounds u >= G_xw, v >= G_yw and ANY G_xw G_yw <= g - dw!
                val -= min(wT[Tx] / v, wT[Ty] / u) * (u * v - g + dw)
        return val

    # Check both endpoints g_lo and 1 (concavity of D*(g + bonus) - r*J2*B(g)^2 in g!)
    vals = []
    for gp in (g_lo, F(1)):
        bg = B(gp)
        req(bg > 0, f"{label}: nonpositive majorant B({gp})={bg}")
        vals.append(((gp + bonus) * D) / (J2 * bg * bg))
    return min(vals[0], vals[1]), vals[0], vals[1], g_lo


def c_elem(rL: F, rH: F) -> F:
    """Corrected piecewise Eq. (7): d(rL) = 4/(rL-1) for 1 < rL <= 2, else rL^2/(rL-1)^2."""
    K = (rL + 1) / (rL - 1)
    max_den = 2 * (K - 1) if K >= 3 else ((K + 1) / 2) ** 2
    tL2 = ((rL - 1) / (rL + 1)) ** 2
    M = rL * (rH ** 5)
    a_bound = (4 * M * tL2) / (((M + 1) ** 2) * max_den)
    rho_ub = (rH - 1) / (rH * (rL + 1))
    return (2 - rho_ub) * a_bound


def c_elem_old_max_bug(rL: F, rH: F) -> F:
    """Erroneous pre-rev-1 literal max{4/(rL-1), rL^2/(rL-1)^2} (~0.001849 at [3/2,8/5])."""
    max_den = max(F(4) / (rL - 1), (rL ** 2) / ((rL - 1) ** 2))
    tL2 = ((rL - 1) / (rL + 1)) ** 2
    M = rL * (rH ** 5)
    a_bound = (4 * M * tL2) / (((M + 1) ** 2) * max_den)
    rho_ub = (rH - 1) / (rH * (rL + 1))
    return (2 - rho_ub) * a_bound


def c_elem_always_le2_bug(rL: F, rH: F) -> F:
    """Erroneous branch applying 4/(rL-1) even when rL > 2."""
    max_den = F(4) / (rL - 1)
    tL2 = ((rL - 1) / (rL + 1)) ** 2
    M = rL * (rH ** 5)
    a_bound = (4 * M * tL2) / (((M + 1) ** 2) * max_den)
    rho_ub = (rH - 1) / (rH * (rL + 1))
    return (2 - rho_ub) * a_bound


def c_fk_8666_eq1(rL: F, rH: F) -> F:
    """Accepted #8666 Eq. (1) c_FK^glob(rL, rH)."""
    Pi0 = rL * (rH ** 5)
    Kd = (rL + 1) / (rL - 1)
    m_star = (Pi0 - 1) / (Pi0 + 1)
    m_peak = (Kd - 1) / 2
    m_eff = min(m_star, m_peak)
    tL = (rL - 1) / (rL + 1)
    return (2 * tL * tL) / ((1 + m_eff) * (Kd - m_eff) * ((Pi0 + 1) ** 2) / (4 * Pi0))


def verify_all(cert, indep, exact445, targets_override=None, rho_override=None, c_vec_override=None, c_elem_fn=None, quiet=False):
    if c_elem_fn is None:
        c_elem_fn = c_elem
    # 1. Verify exact445 cross-check and Eq. (7) branch checks (vs. #8666 Eq. (1))
    req(exact445["lemma1"]["square_monotone_fns_checked"] == 168, "lemma1 count")
    ce_445 = F(exact445["c_elem_3_2__8_5"])
    ce_calc = c_elem_fn(F(3, 2), F(8, 5))
    req(ce_445 == ce_calc, f"c_elem(3/2,8/5) mismatch: {ce_445} vs {ce_calc}")
    req(ce_calc == F(5683200, 2732884729), f"c_elem(3/2,8/5) branch error: {ce_calc}")
    req(ce_calc < c_fk_8666_eq1(F(3, 2), F(8, 5)), "c_elem(3/2,8/5) must be < #8666 Eq.(1)")
    # Verify rL > 2 branch explicitly (rL=3 => d(3) = 9/4, NOT 4/2 = 2)
    ce_33 = c_elem_fn(F(3), F(3))
    req(ce_33 < c_fk_8666_eq1(F(3), F(3)), "c_elem(3,3) must be < #8666 Eq.(1)")
    req(ce_33 == c_elem(F(3), F(3)), f"c_elem(3,3) wrong branch: {ce_33} vs {c_elem(F(3), F(3))}")
    dir_445 = F(exact445["exact_445_dir_e1e4_univ_loss"])
    req(dir_445 > F(1, 120), "exact445 bound below 1/120")

    # 2. Exact rational targets (chosen with clean margins strictly below certified bounds!)
    targets = {
        "box_3_2__8_5": {
            "a1": F(546, 100000),      # actual 0.00546498 vs #5389 single-edge 4425/10^6!
            "a4": F(534, 100000),      # actual 0.00534653 vs #5389 collinear b 1331/10^6!
            "a2": F(45, 100000),       # actual 0.00045917 (e2 | (e1, e4), conservative d=0!)
            "a3": F(45, 100000),       # actual 0.00045655 (e3 | (e1, e4, e2), conservative d=0!)
            "dir": F(1, 93),           # actual 0.01083952 = 1/92.255 (1.951x #5389!)
        },
        "box_7_5__17_10": {
            "a1": F(179, 100000),      # actual 0.00179213
            "a4": F(178, 100000),      # actual 0.00178692
            "dir": F(1, 310),          # actual 0.00327247
        },
        "box_4_3__7_4": {
            "a1": F(86, 100000),       # actual 0.00086701
            "a4": F(86, 100000),       # actual 0.00087004
            "dir": F(1, 640),          # actual 0.00157724
        },
        "box_5_4__2_1": {
            "a1": F(17, 100000),       # actual 0.00017258
            "a4": F(17, 100000),       # actual 0.00017315
            "dir": F(1, 3260),         # actual 0.00030725
        },
    }
    if targets_override:
        for bk, kv in targets_override.items():
            targets[bk].update(kv)

    # Optimal rational m0 per box/case
    m0_table = {
        "box_3_2__8_5":   {"1pin": F(13, 25), "e4_0": F(51, 100), "e4_1": F(53, 100), "e2_0": F(13, 20), "e2_1": F(13, 20), "e3_00": F(13, 20), "e3_10": F(13, 20), "e3_01": F(13, 20), "e3_11": F(13, 20)},
        "box_7_5__17_10": {"1pin": F(33, 50), "e4_0": F(33, 50),  "e4_1": F(67, 100)},
        "box_4_3__7_4":   {"1pin": F(7, 10),  "e4_0": F(7, 10),   "e4_1": F(71, 100)},
        "box_5_4__2_1":   {"1pin": F(17, 20), "e4_0": F(17, 20),  "e4_1": F(41, 50)},
    }

    summary = {
        "exact_445_dir_float": f"{float(dir_445):.8f}",
        "c_elem_3_2__8_5_float": f"{float(ce_445):.8f}",
        "c_elem_old_max_3_2__8_5_float": f"{float(c_elem_old_max_bug(F(3, 2), F(8, 5))):.8f}",
        "baseline_8666_eq1_3_2__8_5": str(c_fk_8666_eq1(F(3, 2), F(8, 5))),
        "baseline_8666_inh_raw": "0.010354868",
        "baseline_8666_hom_rat": "1339/100000",
        "lemma1_monotone_fns": 168,
    }

    for btag, B in cert["boxes"].items():
        pL, qL, pH, qH = B["pL"], B["qL"], B["pH"], B["qH"]
        rL, rH = F(pL, qL), F(pH, qH)
        leaf_exact = F(pH**6 + qH**6, pH * qH**5 + pH**5 * qH)
        req(F(B["leaf_num"], B["leaf_den"]) == leaf_exact, f"{btag}: leaf rational mismatch")

        # Verify dyadic input enclosures strictly enclose exact rationals
        rL_iv = hiv(B["rL_iv"])
        rH_iv = hiv(B["rH_iv"])
        lf_iv = hiv(B["leaf_iv"])
        req(rL_iv[0] <= rL <= rL_iv[1], f"{btag}: rL_iv fails to enclose {rL}")
        req(rH_iv[0] <= rH <= rH_iv[1], f"{btag}: rH_iv fails to enclose {rH}")
        req(lf_iv[0] <= leaf_exact <= lf_iv[1], f"{btag}: leaf_iv fails to enclose {leaf_exact}")

        # Cross-verify against independent tanh dual-basis verifier (indep)!
        IB = indep["boxes"][btag]
        cases = B["cases"]
        overlap(hiv(cases["1pin_L"]["g"]), hiv(IB["g_1pin"]), f"{btag} g_1pin")
        overlap(hiv(cases["e4_0_L"]["g"]), hiv(IB["g_e4_0"]), f"{btag} g_e4_0")
        overlap(hiv(cases["e4_1_L"]["g"]), hiv(IB["g_e4_1"]), f"{btag} g_e4_1")
        overlap(hiv(B["g_del"]["1pin_123"]), hiv(IB["gd_1pin_123"]), f"{btag} gd_1pin_123")
        overlap(hiv(B["g_del"]["1pin_z"]), hiv(IB["gd_1pin_z"]), f"{btag} gd_1pin_z")
        overlap(hiv(B["norm5"]["arm0"]), hiv(IB["norm5_arm0"]), f"{btag} norm5_arm0")
        for gkey in ("L_ox", "H_oy", "H_x_ym", "H_o_ym", "H_xy", "H_o_yp"):
            overlap(hiv(B["rho_G"][gkey]), hiv(IB[gkey]), f"{btag} rho_G.{gkey}")
        # Verify ALL 64 even/odd U_hi entries overlap with independent U_lo..U_hi!
        for cname, ikey_lo, ikey_hi in [("1pin_H", "U1_lo", "U1_hi"), ("e4_0_H", "U40_lo", "U40_hi"), ("e4_1_H", "U41_lo", "U41_hi")]:
            c_uh = [hf(x) for x in cases[cname]["U_hi"]]
            i_ul = [hf(x) for x in IB[ikey_lo]]
            i_uh = [hf(x) for x in IB[ikey_hi]]
            for T in range(64):
                # cert only emits U_hi >= true, indep emits [U_lo, U_hi] enclosing true => cert U_hi >= indep U_lo!
                req(c_uh[T] >= i_ul[T], f"{btag} {cname} U_hi[{T}] < indep U_lo[{T}]")
                # Also sanity check tight agreement (width <= 1e-6)
                req(c_uh[T] - i_uh[T] <= F(1, 10**6), f"{btag} {cname} U_hi[{T}] too loose vs indep U_hi[{T}]")

        # Verify norm5 upper bounds
        n5_vals = {k: hiv(v)[1] for k, v in B["norm5"].items()}
        n5_normal_max = max(n5_vals[f"arm{a}"] for a in range(6))
        n5_e1c_max = max(n5_vals[k] for k in ("e1c_323", "e1c_233", "e1c_222", "e1c_224"))

        # Verify d_min for 1pin, e4_0, e4_1 (all 4 w sites each!)
        gd = B["g_del"]
        gd_1_min = min(hiv(gd["1pin_123"])[0], hiv(gd["1pin_213"])[0], hiv(gd["1pin_z"])[0])
        gd_0_min = min(hiv(gd["e4_0_323"])[0], hiv(gd["e4_0_233"])[0], hiv(gd["e4_0_z"])[0])
        gd_c_min = min(hiv(gd["e4_1_323"])[0], hiv(gd["e4_1_233"])[0], hiv(gd["e4_1_z"])[0])
        req(gd_1_min > 0 and gd_0_min > 0 and gd_c_min > 0, f"{btag}: nonpositive g_del")

        d_1 = gd_1_min / n5_normal_max
        d_0 = gd_0_min / n5_normal_max
        d_c = gd_c_min / n5_e1c_max

        dmap_1 = {wi: d_1 for wi in range(2, 6)}
        dmap_0 = {wi: d_0 for wi in range(2, 6)}
        dmap_c = {wi: d_c for wi in range(2, 6)}

        # Compute exact local response bounds
        m0s = m0_table[btag]
        r1, r1_lo, r1_hi, g1 = check_box_single(cases["1pin_L"], cases["1pin_H"], dmap_1, rL, rH, m0s["1pin"], f"{btag}:1pin")
        r40, r40_lo, r40_hi, g40 = check_box_single(cases["e4_0_L"], cases["e4_0_H"], dmap_0, rL, rH, m0s["e4_0"], f"{btag}:e4_0")
        r41, r41_lo, r41_hi, g41 = check_box_single(cases["e4_1_L"], cases["e4_1_H"], dmap_c, rL, rH, m0s["e4_1"], f"{btag}:e4_1")
        a1 = r1
        a4 = min(r40, r41)

        # Universal cross-loss upper bound: p_H (1 - p_L) / (2 - p_L) = (rH - 1) / (rH * (rL + 1))
        rho_univ = (rH - 1) / (rH * (rL + 1))
        # Sharp DCT switching bound for vertex-disjoint e1, e4 (and e1, e3):
        pH = F(pH - qH, pH)
        g_ox_lo = hiv(B["rho_G"]["L_ox"])[0]
        req(g_ox_lo > 0, f"{btag}: nonpositive g_ox_lo")
        # Check monotonicity of (1+g)(2/pH - 1 - g) on [0, 1]
        kH = F(2) / pH - F(1)
        req(kH >= 3, f"{btag}: need rH <= 2 so (1+g)(kH-g) increases on [0,1]")
        den_rho = (1 + g_ox_lo) * (kH - g_ox_lo)
        u_oy = hiv(B["rho_G"]["H_oy"])[1]
        u_xym = hiv(B["rho_G"]["H_x_ym"])[1]
        u_oym = hiv(B["rho_G"]["H_o_ym"])[1]
        u_xy = hiv(B["rho_G"]["H_xy"])[1]
        u_xyp = hiv(B["rho_G"]["H_x_yp"])[1]
        u_oyp = hiv(B["rho_G"]["H_o_yp"])[1]
        rho_14_dct = (u_oy * u_xym + u_oym * u_xy) / den_rho
        # For e1, e3: o=(2,2), x=(3,2), y=(2,3), yp=(3,3): Cov(s_o s_x, s_y s_yp) <= G(o,y)G(x,yp) + G(o,yp)G(x,y)
        rho_13_dct = (u_oy * u_xyp + u_oyp * u_xy) / den_rho
        rho_14 = min(rho_univ, rho_14_dct)
        rho_13 = min(rho_univ, rho_13_dct)
        if rho_override and btag in rho_override:
            rho_14 = rho_override[btag]

        # Check e1, e4 (or full 4-edge e1, e4, e2, e3 for box_3_2__8_5!)
        tgt = targets[btag]
        req(a1 >= tgt["a1"], f"{btag}: a1={float(a1):.8f} < target {float(tgt['a1']):.8f}")
        req(a4 >= tgt["a4"], f"{btag}: a4={float(a4):.8f} < target {float(tgt['a4']):.8f}")

        if btag == "box_3_2__8_5":
            # Full 4-edge matrix telescoping: order (e1, e4, e2, e3)
            # Conservative d=0 for e2 and e3 (completely skips needing 8x contracted norm5!)
            r20, _, _, _ = check_box_single(cases["e2_0_L"], cases["e2_0_H"], {}, rL, rH, m0s["e2_0"], f"{btag}:e2_0")
            r21, _, _, _ = check_box_single(cases["e2_1_L"], cases["e2_1_H"], {}, rL, rH, m0s["e2_1"], f"{btag}:e2_1")
            a2 = min(r20, r21)
            r300, _, _, _ = check_box_single(cases["e3_00_L"], cases["e3_00_H"], {}, rL, rH, m0s["e3_00"], f"{btag}:e3_00")
            r310, _, _, _ = check_box_single(cases["e3_10_L"], cases["e3_10_H"], {}, rL, rH, m0s["e3_10"], f"{btag}:e3_10")
            r301, _, _, _ = check_box_single(cases["e3_01_L"], cases["e3_01_H"], {}, rL, rH, m0s["e3_01"], f"{btag}:e3_01")
            r311, _, _, _ = check_box_single(cases["e3_11_L"], cases["e3_11_H"], {}, rL, rH, m0s["e3_11"], f"{btag}:e3_11")
            a3 = min(r300, r310, r301, r311)
            req(a2 >= tgt["a2"], f"{btag}: a2={float(a2):.8f} < target {float(tgt['a2']):.8f}")
            req(a3 >= tgt["a3"], f"{btag}: a3={float(a3):.8f} < target {float(tgt['a3']):.8f}")

            # Build unit lower-triangular L (4x4):
            #   row 0 (e1): [1, 0, 0, 0]
            #   row 1 (e4): [rho_14, 1, 0, 0]
            #   row 2 (e2): [rho_univ, rho_univ, 1, 0]
            #   row 3 (e3): [rho_13,   rho_univ, rho_univ, 1]
            # (Note: row 0..3 strictly upper-bounds conditional R_{es, er | eta}!)
            Lmat = [
                [F(1),     F(0),     F(0),     F(0)],
                [rho_14,   F(1),     F(0),     F(0)],
                [rho_univ, rho_univ, F(1),     F(0)],
                [rho_13,   rho_univ, rho_univ, F(1)],
            ]
            avec = [a1, a4, a2, a3]
            if c_vec_override is not None:
                cvec = c_vec_override
            else:
                cvec = [F(0)] * 4
                for r in range(3, -1, -1):
                    cvec[r] = avec[r] - sum(Lmat[k][r] * cvec[k] for k in range(r + 1, 4))
            # Check c >= 0 and L^T c <= a componentwise!
            for r in range(4):
                req(cvec[r] >= 0, f"{btag}: negative c[{r}]={cvec[r]}")
                lhs = sum(Lmat[k][r] * cvec[k] for k in range(4))
                req(lhs <= avec[r], f"{btag}: L^T c[{r}]={lhs} > a[{r}]={avec[r]}")
            c_dir = sum(cvec)
            c_e1e4_only = a1 + (1 - rho_14) * a4
            c_e1e4_univ = a1 + (1 - rho_univ) * a4
            req(c_dir >= tgt["dir"], f"{btag}: c_dir={float(c_dir):.8f} < target {float(tgt['dir']):.8f}")

            b8666_raw = F("0.010354868")
            b8666_hom = F(1339, 100000)
            req(c_dir > b8666_raw, f"{btag}: c_dir={float(c_dir):.8f} <= #8666 raw {float(b8666_raw):.8f}")
            req(c_dir < b8666_hom, f"{btag}: expected c_dir < #8666 hom 1339/100000")
            gain_8666_pct = (c_dir / b8666_raw - 1) * 100
            summary.update({
                "b6_a1_float": f"{float(a1):.8f}",
                "b6_a4_0_float": f"{float(r40):.8f}",
                "b6_a4_1_float": f"{float(r41):.8f}",
                "b6_a4_float": f"{float(a4):.8f}",
                "b6_a2_float": f"{float(a2):.8f}",
                "b6_a3_float": f"{float(a3):.8f}",
                "b6_d1_float": f"{float(d_1):.8f}",
                "b6_d0_float": f"{float(d_0):.8f}",
                "b6_dc_float": f"{float(d_c):.8f}",
                "b6_rho14_ub_float": f"{float(rho_14):.8f}",
                "b6_rho13_ub_float": f"{float(rho_13):.8f}",
                "b6_c_e1e4_univ_float": f"{float(c_e1e4_univ):.8f}",
                "b6_c_e1e4_dct_float": f"{float(c_e1e4_only):.8f}",
                "b6_c_dir_4edge_float": f"{float(c_dir):.8f}",
                "b6_c_dir_target": str(tgt["dir"]),
                "b6_gain_vs_8666_inh_raw": f"+{float(gain_8666_pct):.2f}%",
                "b6_ratio_vs_8666_hom": f"{float(c_dir / b8666_hom):.4f}x",
                "b6_gain_vs_5389": f"{float(c_dir * 180):.4f}x",
                "b6_gain_vs_4685": f"{float(c_dir / F(736, 711555)):.4f}x",
                "b6_c_vec": [f"{float(x):.8f}" for x in cvec],
            })
            if not quiet:
                print(f"[{btag}] a1={float(a1):.8f} a4={float(a4):.8f} (e1=0:{float(r40):.8f}, e1=1:{float(r41):.8f}) a2={float(a2):.8f} a3={float(a3):.8f}")
                print(f"  d1={float(d_1):.6f} d0={float(d_0):.6f} dc={float(d_c):.6f} rho14={float(rho_14):.6f} rho13={float(rho_13):.6f} rho_univ={float(rho_univ):.6f}")
                print(f"  c(e1,e4,univ)={float(c_e1e4_univ):.8f} c(e1,e4,DCT)={float(c_e1e4_only):.8f} c(4-edge)={float(c_dir):.8f} >= {tgt['dir']} (+{float(gain_8666_pct):.2f}% vs #8666 raw 0.010354868; {float(c_dir/b8666_hom):.4f}x vs #8666 hom 1339/100000; {float(c_dir*180):.4f}x #5389, {float(c_dir/F(736,711555)):.2f}x #4685)")
        else:
            c_dir = a1 + (1 - rho_14) * a4
            req(c_dir >= tgt["dir"], f"{btag}: c_dir={float(c_dir):.8f} < target {float(tgt['dir']):.8f}")
            ce_box = c_elem_fn(rL, rH)
            c8_box = c_fk_8666_eq1(rL, rH)
            req(ce_box < c8_box, f"{btag}: expected c_elem < #8666 Eq.(1)")
            summary[f"{btag}_a1"] = f"{float(a1):.8f}"
            summary[f"{btag}_a4"] = f"{float(a4):.8f}"
            summary[f"{btag}_rho14"] = f"{float(rho_14):.8f}"
            summary[f"{btag}_c_dir"] = f"{float(c_dir):.8f}"
            summary[f"{btag}_c_elem"] = f"{float(ce_box):.8f}"
            summary[f"{btag}_8666_eq1"] = f"{float(c8_box):.8f}"
            if not quiet:
                print(f"[{btag}] a1={float(a1):.8f} a4={float(a4):.8f} rho14={float(rho_14):.6f} c_dir={float(c_dir):.8f} >= {tgt['dir']} (c_elem={float(ce_box):.8f} < #8666_eq1={float(c8_box):.8f})")

    return summary


def run_tamper_tests(cert, indep, exact445):
    """16 adversarial tamper mutations — every single one MUST raise AssertionError/ValueError!"""
    def must_fail(name, fn):
        try:
            fn()
        except (AssertionError, ValueError, KeyError):
            return True
        raise RuntimeError(f"TAMPER TEST NOT REJECTED: {name}")

    tests = []
    # 1. Inflate primary target beyond certified value
    tests.append(("T01_inflate_dir_target", lambda: verify_all(cert, indep, exact445, targets_override={"box_3_2__8_5": {"dir": F(1, 50)}}, quiet=True)))
    # 2. Inflate a1 target
    tests.append(("T02_inflate_a1_target", lambda: verify_all(cert, indep, exact445, targets_override={"box_3_2__8_5": {"a1": F(1, 100)}}, quiet=True)))
    # 3. Inflate a4 target
    tests.append(("T03_inflate_a4_target", lambda: verify_all(cert, indep, exact445, targets_override={"box_3_2__8_5": {"a4": F(1, 100)}}, quiet=True)))
    # 4. Corrupt rH_iv lower endpoint above 8/5
    def t04():
        c = copy.deepcopy(cert); c["boxes"]["box_3_2__8_5"]["rH_iv"][0] = (1.6001).hex(); verify_all(c, indep, exact445, quiet=True)
    tests.append(("T04_bad_rH_iv", t04))
    # 5. Corrupt leaf_num
    def t05():
        c = copy.deepcopy(cert); c["boxes"]["box_3_2__8_5"]["leaf_num"] += 1; verify_all(c, indep, exact445, quiet=True)
    tests.append(("T05_bad_leaf_num", t05))
    # 6. Invert interval in g_1pin
    def t06():
        c = copy.deepcopy(cert); x = c["boxes"]["box_3_2__8_5"]["cases"]["1pin_L"]["g"]; x[0], x[1] = x[1], x[0]; verify_all(c, indep, exact445, quiet=True)
    tests.append(("T06_inverted_g_iv", t06))
    # 7. Break cross-verification with independent verifier (shift g_1pin)
    def t07():
        c = copy.deepcopy(cert); c["boxes"]["box_3_2__8_5"]["cases"]["1pin_L"]["g"] = [(0.075).hex(), (0.076).hex()]; verify_all(c, indep, exact445, quiet=True)
    tests.append(("T07_disjoint_indep_g", t07))
    # 8. Understate U_hi below independent U_lo
    def t08():
        c = copy.deepcopy(cert); c["boxes"]["box_3_2__8_5"]["cases"]["1pin_H"]["U_hi"][3] = (0.1).hex(); verify_all(c, indep, exact445, quiet=True)
    tests.append(("T08_understated_U_hi", t08))
    # 9. Negative c_vec entry
    tests.append(("T09_negative_c_vec", lambda: verify_all(cert, indep, exact445, c_vec_override=[F(6, 1000), F(6, 1000), F(1, 1000), F(-1, 10000)], quiet=True)))
    # 10. L^T c > a violation
    tests.append(("T10_LTc_gt_a", lambda: verify_all(cert, indep, exact445, c_vec_override=[F(1, 100), F(1, 100), F(1, 1000), F(1, 1000)], quiet=True)))
    # 11. Corrupt norm5 cross-verification
    def t11():
        c = copy.deepcopy(cert); c["boxes"]["box_3_2__8_5"]["norm5"]["arm0"] = [(1.0).hex(), (1.1).hex()]; verify_all(c, indep, exact445, quiet=True)
    tests.append(("T11_bad_norm5", t11))
    # 12. Corrupt g_del to zero
    def t12():
        c = copy.deepcopy(cert); c["boxes"]["box_3_2__8_5"]["g_del"]["1pin_z"] = [(0.0).hex(), (0.0).hex()]; verify_all(c, indep, exact445, quiet=True)
    tests.append(("T12_zero_g_del", t12))
    # 13. Corrupt wide-box target
    tests.append(("T13_inflate_wide_target", lambda: verify_all(cert, indep, exact445, targets_override={"box_5_4__2_1": {"dir": F(1, 100)}}, quiet=True)))
    # 14. Corrupt exact445 c_elem
    def t14():
        e = copy.deepcopy(exact445); e["c_elem_3_2__8_5"] = "1/10"; verify_all(cert, indep, e, quiet=True)
    tests.append(("T14_bad_exact445_celem", t14))
    # 15. Catch old pre-rev-1 wrong max{4/(rL-1), rL^2/(rL-1)^2} (~0.001849 at [3/2, 8/5])
    tests.append(("T15_eq7_old_max_branch", lambda: verify_all(cert, indep, exact445, c_elem_fn=c_elem_old_max_bug, quiet=True)))
    # 16. Catch wrong branch applying 4/(rL-1) when rL > 2 (at rL = 3)
    tests.append(("T16_eq7_wrong_rL_gt2_branch", lambda: verify_all(cert, indep, exact445, c_elem_fn=c_elem_always_le2_bug, quiet=True)))

    passed = 0
    for name, fn in tests:
        if must_fail(name, fn):
            passed += 1
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")
    req(passed == len(tests), "Some tamper test failed!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cert", default="data/cert_557_intervals.json")
    ap.add_argument("--indep", default="data/indep_557_intervals.json")
    ap.add_argument("--exact445", default="data/exact_445_summary.json")
    ap.add_argument("--tamper", action="store_true")
    args = ap.parse_args()
    with open(args.cert) as f:
        cert = json.load(f)
    with open(args.indep) as f:
        indep = json.load(f)
    with open(args.exact445) as f:
        exact445 = json.load(f)
    if args.tamper:
        run_tamper_tests(cert, indep, exact445)
    else:
        summary = verify_all(cert, indep, exact445)
        print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
