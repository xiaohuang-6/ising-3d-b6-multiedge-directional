# Multi-Edge Matrix-Telescoping Directional Response Bounds for the Anisotropic 3D Ising Model

Partial result for [Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · Block B6 of the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/B6/).

**Headline bound (vs. accepted `#8666` baseline).** On any simple-cubic torus $\mathbb{T}_N^3$ of side $N \ge 8$ with zero external field, spins $\pm 1$, and **independent** nearest-neighbor couplings $3/2 \le e^{2K_e} \le 8/5$, let $\phi$ be the $q=2$ Fortuin–Kasteleyn random-cluster law and set $D_i = \sum_{e \parallel i} \partial_{K_e} \phi(F)$. Building on the vertex-disjoint diagonal-pair conditioning of accepted [Bai #8666, Lemma 5](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md), for every parameter-independent increasing bond function $F$ and all distinct axes $i \ne j$,

$$
D_j \;\ge\; 0.01083952\,D_i \;>\; \frac{1}{93}\,D_i,
$$

improving the accepted baseline **[Bai #8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666)** (`207/20000 > 1/97`, raw floor `0.010354868`, single-edge `494/100000` / raw `0.004942279`) by **`+4.68%`** (`+0.000484652`, ratio `1.0468×`; `1/93` vs. `207/20000` is `+3.89%`; single-edge `0.00546498` is `+10.58%` over raw `0.004942279`), as well as earlier [Kuang #5389](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/proof.md) (`111127/20000000 = 0.00555635 > 1/180`, `1.9508×`) and [Yu #4685](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md) (`736/711555 ≈ 0.00103435`, `10.48×`).

**Where accepted `#8666` is stronger (explicit comparison):**
- **Homogeneous FK box:** On direction-dependent homogeneous couplings $K_e = K_{a(e)}$ in $[3/2, 8/5]$, **`#8666`'s `1339/100000 > 1/75`** (raw floor `0.013399675`) is **larger** than our `0.01083952` (`0.8095×` of `1339/100000`, `19.05%` smaller).
- **Spin-correlation class & infinite-volume corollaries (Theorem 4 withdrawn as an upgrade):** `#8666` Theorem 1 and Theorem 3 already cover infinite-volume cone monotonicity, thermal powers, $\beta_c$ shifts, elasticities, and centered pressure remainders with **strictly larger spin-correlation constants**: `149/5000 = 0.0298` (inhomogeneous) and `2/59 ≈ 0.033898` (homogeneous) on $[3/2, 8/5]$ vs. our `1/93`, and `#8666`'s closed-form spin bound $c_{\mathrm{spin}}^{\mathrm{simple}}$ (Eq. (4)) also exceeds our certified FK constants on all three wider boxes (`0.011066502` vs. `0.00327247` on $[7/5, 17/10]$, `0.007121340` vs. `0.00157724` on $[4/3, 7/4]$, and `0.002136087` vs. `0.00030725` on $[5/4, 2]$).
- **Closed-form all-box FK formula (Theorem 3, Eq. (7) corrected):** The corrected piecewise formula (7) gives `5683200/2732884729 ≈ 0.00207956` on $[3/2, 8/5]$ (fixing a prior `\max` typo in (7) that erroneously gave `15155200/8198654187 ≈ 0.001849`), and **`#8666` Eq. (1)** ($c_{\mathrm{FK}}^{\mathrm{glob}}$, e.g. `250/107679 ≈ 0.00232172` on $[3/2, 8/5]$) is **strictly stronger than corrected Eq. (7) on every box $[r_L, r_H]$** ($1 < r_L \le r_H < \infty$).
- **Weaker auxiliary certificates here:** Our `(e_1, e_4)` DCT-only bound (`0.01021832`) and standalone zero-float `4×4×7 / 4×4×5` bound (`0.00855723 > 1/120`) are both smaller than `#8666`'s `0.010354868`; only the full 4-edge completion `(e_1, e_4, e_2, e_3)` with switching-lemma cross-losses, `5×5×7` bricks, and explicit $e_1$-contracted normalizers achieves `0.01083952 > 0.010354868`.

Additional contributions on the **all-increasing $q=2$ FK bond observable class**:
- **Zero-float pure-integer/Fraction `4×4×7 / 4×4×5` cross-check:** $D_j \ge 0.00855723\,D_i > D_i / 120$ (`1.540×` `#5389`, `0.826×` `#8666`, zero floating point).
- **Three wider certified FK boxes** up to $H/L \approx 3.11$ (all-increasing FK class, beyond `#8666` Eq. (1)): $[7/5, 17/10]$ (`0.00327247 >= 1/310` vs. `#8666` Eq. (1) `0.00104438`), $[4/3, 7/4]$ (`0.00157724 >= 1/640` vs. `0.00058600`), and $[5/4, 2]$ (`0.00030725 >= 1/3260` vs. `0.00014964`).

**Honest scope.** Neither existence of critical exponents as limits nor equality of critical exponents across distinct fixed coupling ratios $(J_1 : J_2 : J_3) \ne (J_1' : J_2' : J_3')$ is proved. PC-627 remains open.

## Files

- [proof.md](proof.md) — Complete proofs of Theorems 1–3 (Theorem 3 Eq. (7) corrected and compared to `#8666` Eq. (1); Theorem 4 withdrawn as an upgrade), embedding check, results table, and heuristic MC context.
- [consequences.md](consequences.md) — Notes on Theorem 4 (withdrawn as an upgraded result; already covered by `#8666` Theorem 3 with strictly larger spin-correlation constants; retained only as a self-contained FK-cone remark).
- [literature.md](literature.md) — Verified prior-submission comparison (`#8666` primary baseline, `#5389`, `#4685`) and primary literature.
- [log.md](log.md) — Research, iteration, and `rev-1` revision log.
- `src/certify_557.cpp` — Primary $5\times 5\times 7$ spin-basis prover with hardware IEEE-754 `FE_DOWNWARD`/`FE_UPWARD` (`-frounding-math`) directed rounding and zero `sqrt`/`pow`.
- `src/independent_557.cpp` — Independent transposed high-temperature $\tanh$ dual-basis prover (`FE_UPWARD`-only, strictly nonnegative sums, zero subtraction).
- `src/verify_exact_445.py` — Standalone zero-float pure-integer/`Fraction` verifier (Lemma 1 exhaustive on all 168 monotone functions, corrected Theorem 3 vs. `#8666` Eq. (1), and `4×4×7/4×4×5` diagonal-pair certificate).
- `src/verify_cert.py` — Exact Python `Fraction` auditor (lossless hexfloat parsing, cross-verification of all primary/independent intervals, exact $M^\top c \le a$ checks, `#8666` comparisons, and 16-case `--tamper` suite including regression checks catching the old wrong `\max` branch `0.001849` in Eq. (7) and the `r_L > 2` branch).
- `data/cert_557_intervals.json`, `data/indep_557_intervals.json`, `data/exact_445_summary.json` — Certified outputs.
- `verify.sh` — Full compile + regenerate + `diff -u` + audit + `--tamper` pipeline (`PYTHONDONTWRITEBYTECODE=1`).
- `check_output.txt` — Canonical replay output from `verify.sh`.
- `trace/events.jsonl` — Sanitized session provenance log.

## Reproduce

Requires `g++` (C++17 + OpenMP), Python 3.8+ (standard library only), and ~1 GB RAM (~14 min on 16 CPU cores):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

## License

Code under Apache-2.0 (`LICENSE`); text and data under CC BY 4.0.
