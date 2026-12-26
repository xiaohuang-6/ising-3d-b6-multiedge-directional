# Multi-Edge Matrix-Telescoping Directional Response Bounds for the Anisotropic 3D Ising Model

Partial result for [Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · Block B6 of the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/B6/).

**Headline bound.** On any simple-cubic torus $\mathbb{T}_N^3$ of side $N \ge 8$ with zero external field, spins $\pm 1$, and independent nearest-neighbor couplings $3/2 \le e^{2K_e} \le 8/5$, let $\phi$ be the $q=2$ Fortuin–Kasteleyn random-cluster law and set $D_i = \sum_{e \parallel i} \partial_{K_e} \phi(F)$. For every parameter-independent increasing bond function $F$ and all distinct axes $i \ne j$,

$$
D_j \;\ge\; 0.01083952\,D_i \;>\; \frac{1}{93}\,D_i,
$$

strictly improving [Kuang #5389](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/proof.md) ($111127/20000000 \approx 0.00555635 > 1/180$) by **$1.9511\times$** and [Yu #4685](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md) ($736/711555 \approx 0.00103435$) by **$10.48\times$** on the exact same observable class and domain.

In addition, we prove:
- **Zero-float pure-integer/Fraction `4×4×7 / 4×4×5` bound:** $D_j \ge 0.00855723\,D_i > D_i / 120$ ($1.540\times$ `#5389`, zero floating point).
- **Closed-form all-box Theorem 3:** explicit rational formula $c_{\mathrm{elem}}(r_L, r_H) > 0$ valid for all $1 < r_L \le r_H < \infty$ and all $N \ge 4$; gives $5683200/2732884729 \approx 0.00207956 > 2 \times 736/711555$ on $[3/2, 8/5]$ with zero computation.
- **Three strictly wider certified boxes** up to $H/L \approx 3.11$: $[7/5, 17/10]$ ($\ge 1/310$), $[4/3, 7/4]$ ($\ge 1/640$), and $[5/4, 2]$ ($\ge 1/3260$).
- **Upgraded critical-point corollaries** (`consequences.md`): wider open approach cones $\mathcal{C}_c$ for $m^+$, $\chi$, $\xi_b$, and centered pressure remainders $B(tv)$, tightened $\beta_c$ finite-difference bounds, and uniform critical-surface elasticity brackets.

**Honest scope.** Neither existence of critical exponents as limits nor equality of critical exponents across distinct fixed coupling ratios $(J_1 : J_2 : J_3) \ne (J_1' : J_2' : J_3')$ is proved. PC-627 remains open.

## Files

- [proof.md](proof.md) — Complete proofs of Theorems 1–3, embedding check, results table, and heuristic MC context.
- [consequences.md](consequences.md) — Theorem 4: infinite-volume cone monotonicity, thermal powers, $\beta_c$ shifts, elasticities, and centered pressure remainder.
- [literature.md](literature.md) — Verified prior-submission and primary-literature comparison.
- [log.md](log.md) — Research and iteration log (including caught issues and fixes).
- `src/certify_557.cpp` — Primary $5\times 5\times 7$ spin-basis prover with hardware IEEE-754 `FE_DOWNWARD`/`FE_UPWARD` (`-frounding-math`) directed rounding and zero `sqrt`/`pow`.
- `src/independent_557.cpp` — Independent transposed high-temperature $\tanh$ dual-basis prover (`FE_UPWARD`-only, strictly nonnegative sums, zero subtraction).
- `src/verify_exact_445.py` — Standalone zero-float pure-integer/`Fraction` verifier (Lemma 1 exhaustive on all 168 monotone functions, Theorem 3, and `4×4×7/4×4×5` diagonal-pair certificate).
- `src/verify_cert.py` — Exact Python `Fraction` auditor (lossless hexfloat parsing, cross-verification of all primary/independent intervals, exact $M^\top c \le a$ checks, and 14-case `--tamper` suite).
- `data/cert_557_intervals.json`, `data/indep_557_intervals.json`, `data/exact_445_summary.json` — Certified outputs.
- `verify.sh` — Full compile + regenerate + `diff -u` + audit + `--tamper` pipeline (`PYTHONDONTWRITEBYTECODE=1`).
- `check_output.txt` — Canonical replay output from `verify.sh`.
- `trace/events.jsonl` — Sanitized session provenance log.

## Reproduce

Requires `g++` (C++17 + OpenMP), Python 3.8+ (standard library only), and ~1 GB RAM (~10 min on 16 CPU cores):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

## License

Code under Apache-2.0 (`LICENSE`); text and data under CC BY 4.0.
