# Multi-Edge Matrix-Telescoping Directional Response Bounds for the Anisotropic 3D Ising Model

This is a **partial result** for [Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/), Block B6 of the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/B6/). It does **not** prove existence of critical exponents as limits or equality of critical exponents across distinct fixed coupling ratios $(J_1 : J_2 : J_3) \ne (J_1' : J_2' : J_3')$; that full universality conjecture remains open.

Using accepted **[Bai #8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666)** ([pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md), posted before our submission and accepted AI-checked) as the primary baseline — alongside earlier accepted [Kuang #5389](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/proof.md) and [Yu #4685](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md) — we establish:

1. **Theorem 1 (General $m$-edge matrix-telescoping FK inequality & switching-lemma cross-loss bounds).** Extends single-edge regression (`#4685`), collinear two-edge conditioning (`#5389`), and the **vertex-disjoint diagonal-pair conditioning of the same four incident edges introduced in `#8666` Lemma 5** to any finite ordered tuple $(e_1, \dots, e_m)$ of edges, completing the diagonal pair $(e_1, e_4) = ((o, o+e_i), (y, y-e_i))$ (which matches `{e_2, e_3}` in `#8666`'s labeling) to all four incident edges $(e_1, e_4, e_2, e_3)$ and adding random-current switching upper bounds on $\rho_{1,4}$ and $\rho_{1,3}$ below the universal $3/20$.
2. **Theorem 2 (Sharper uniform directional response bound on the independent-coupling FK box $3/2 \le e^{2K_e} \le 8/5$).** On any simple-cubic torus $\mathbb{T}_N^3$ of side $N \ge 8$ with zero external field and independent edge couplings $3/2 \le e^{2K_e} \le 8/5$, for every parameter-independent increasing $q=2$ FK bond observable $F$ and all distinct axes $i \ne j$,
   $$
   \boxed{\; D_j \;\ge\; c_{\mathrm{B6}}\, D_i \;\ge\; \frac{1}{93}\,D_i \;>\; \frac{207}{20000}\,D_i. \;} \tag{1}
   $$
   Certified in two independent ways: (a) a hardware-directed-rounding (`FE_DOWNWARD`/`FE_UPWARD`, `-frounding-math`) spin-basis C++17 prover (`src/certify_557.cpp`) on $5\times 5\times 7$ bricks, cross-verified by a completely independent nonnegative high-temperature $\tanh$ dual-basis prover (`src/independent_557.cpp`) and audited in exact Python `Fraction` arithmetic (`src/verify_cert.py`), yielding $c_{\mathrm{B6}} = 0.01083952 > 1/93$ — **`+4.68%`** (`+0.000484652`, `1.0468×`) over `#8666`'s independent-coupling FK raw floor `0.010354868` (`207/20000 > 1/97`; `1/93` vs. `207/20000` is `+3.89%`), `1.9508×` `#5389`'s `111127/20000000`, and `10.48×` `#4685`'s `736/711555`. On the **homogeneous** box $K_e = K_{a(e)} \in [K_L, K_H]$, **`#8666`'s `1339/100000 > 1/75`** (raw floor `0.013399675`) is **larger** than our `0.01083952` (`0.8095×` of `1339/100000`, `19.05%` smaller). (b) A **zero-float pure-integer/`Fraction`** certificate (`src/verify_exact_445.py`) on $4\times 4\times 7 / 4\times 4\times 5$ bricks independently certifies $D_j \ge 0.00855723\,D_i > D_i/120$ (`1.540×` `#5389`, smaller than `#8666`'s `0.010354868`).
3. **Theorem 3 (Corrected closed-form all-box FK bound — strictly weaker than `#8666` Eq. (1) — & wider certified $5\times 5\times 7$ FK boxes up to $H/L \approx 3.11$).** Gives a corrected piecewise rational formula $c_{\mathrm{elem}}(r_L, r_H) > 0$ valid for every $1 < r_L \le r_H < \infty$ and every torus $N \ge 4$ (fixing a prior `\max` typo in (7) that erroneously gave `15155200/8198654187 ≈ 0.001849` at $[3/2, 8/5]$ instead of the code/proof value `5683200/2732884729 ≈ 0.002080`), while explicitly showing that **equation (1) of `#8666` ($c_{\mathrm{FK}}^{\mathrm{glob}}$) is strictly stronger than corrected formula (7) on every box $[r_L, r_H]$**. Also reports certified $5\times 5\times 7$ all-increasing FK bounds on $[7/5, 17/10]$, $[4/3, 7/4]$, and $[5/4, 2]$ (all larger than `#8666` Eq. (1) for general FK observables, though smaller than `#8666`'s closed-form spin-correlation bound $c_{\mathrm{spin}}^{\mathrm{simple}}$).
4. **Theorem 4 (Withdrawn as an upgraded result; already covered by `#8666` Theorem 3).** The infinite-volume consequences in [consequences.md](consequences.md) (cone monotonicity of $m^+, G, \chi, \xi_b$, thermal powers, $\beta_c$ shifts, elasticities, and centered pressure remainders) are **withdrawn as an upgraded result** because `#8666` Theorem 3 already establishes them with strictly larger spin-correlation constants (`149/5000` inh. and `2/59` hom. on $[3/2, 8/5]$ vs. our `1/93`, and `#8666` Eq. (4) $c_{\mathrm{spin}}^{\mathrm{simple}}$ exceeding our certified FK constants on all three wider boxes).

---

## 1. Setup and Matrix-Telescoping Inequality (Theorem 1)

Let $G = (V, E)$ be a finite simple graph with ferromagnetic couplings $K_e \in [L, H]$ ($0 < L \le H$), $r_e = e^{2K_e} \in [r_L, r_H]$, and $p_e = 1 - e^{-2K_e} = (r_e - 1)/r_e \in [p_L, p_H]$. The $q = 2$ Fortuin–Kasteleyn (FK) random-cluster measure on $\{0, 1\}^E$ is

$$
\phi(\omega) = \frac{1}{Z} 2^{k(\omega)} \prod_{e : \omega_e = 1} (r_e - 1),
$$

where $k(\omega)$ counts connected components including isolated vertices. Writing $I_e(\omega) = \omega_e$, for any real parameter-independent increasing function $F : \{0, 1\}^E \to \mathbb{R}$, set $D_e = \partial_{K_e} \phi(F) = \frac{2}{p_e} \operatorname{Cov}_\phi(F, I_e)$. On the simple-cubic torus $\mathbb{T}_N^3$, put $D_i = \sum_{e \parallel i} D_e$.

**Lemma 1 (Matrix Telescoping Total-Covariance Inequality).** Fix a target edge $f \in E$ and an ordered tuple of distinct edges $(e_1, \dots, e_m)$ in $E \setminus \{f\}$. Let $\mathcal{F}_r = \sigma(I_{e_1}, \dots, I_{e_r})$ ($\mathcal{F}_0$ trivial). For each $r \in \{1, \dots, m\}$ and every assignment $\eta \in \{0, 1\}^{r-1}$ of $(I_{e_1}, \dots, I_{e_{r-1}})$, denote the conditional law by $\phi_\eta(\cdot) = \phi(\cdot \mid I_{e_1..e_{r-1}} = \eta)$, and set

$$
R_{e, g \mid \eta} := \frac{p_e}{p_g} \frac{\operatorname{Cov}_\eta(I_g, I_e)}{\operatorname{Var}_\eta(I_e)}.
$$

Suppose constants $a_r \ge 0$ and $\rho_{s, r} \ge 0$ ($1 \le s < r \le m$) satisfy

$$
R_{e_r, f \mid \eta} \ge a_r \quad (\forall\, \eta \in \{0,1\}^{r-1}), \qquad
R_{e_s, e_r \mid \eta} \le \rho_{s, r} \quad (\forall\, \eta \in \{0,1\}^{s-1}).
$$

Let $M \in \mathbb{R}^{m \times m}$ be unit lower triangular with $M_{rr} = 1$, $M_{rs} = \rho_{s,r}$ for $s < r$, and $M_{rs} = 0$ for $s > r$. Then for every vector $c \in \mathbb{R}_{\ge 0}^m$ satisfying $M^\top c \le a$ componentwise,

$$
D_f \;\ge\; \sum_{r=1}^{m} c_r D_{e_r}. \tag{2}
$$

*Proof.* For any assignment $\eta$, $\phi_\eta$ is the $q=2$ FK measure on the graph $G_\eta$ obtained by deleting each edge with $\eta_e = 0$ and contracting each edge with $\eta_e = 1$ (self-loops cancel, and parallel edges simply sum couplings). Because $k(\omega)$ is supermodular, $\phi_\eta$ is positively associated (FKG), and finite energy guarantees $\operatorname{Var}_\eta(I_e) > 0$. Define

$$
\widetilde{D}_r := \frac{2}{p_{e_r}} \mathbb{E}\!\left[\operatorname{Cov}(F, I_{e_r} \mid \mathcal{F}_{r-1})\right] \;\ge\; 0.
$$

For any $Y \in L^2(\phi)$ and any $1 \le k \le m$, iterating the law of total covariance along $\mathcal{F}_0 \subset \mathcal{F}_1 \subset \dots \subset \mathcal{F}_k$ yields

$$
\operatorname{Cov}(F, Y) = \sum_{s=1}^{k} \mathbb{E}\!\left[\operatorname{Cov}\!\left(\mathbb{E}[F \mid \mathcal{F}_s], \mathbb{E}[Y \mid \mathcal{F}_s] \mid \mathcal{F}_{s-1}\right)\right] + \mathbb{E}\!\left[\operatorname{Cov}(F, Y \mid \mathcal{F}_k)\right].
$$

Because $I_{e_s} \in \{0, 1\}$, on each atom $\eta$ of $\mathcal{F}_{s-1}$ both conditional expectations are affine in $I_{e_s}$, giving

$$
\operatorname{Cov}_\eta\!\left(\mathbb{E}[F \mid \mathcal{F}_s], \mathbb{E}[Y \mid \mathcal{F}_s]\right)
= \frac{\operatorname{Cov}_\eta(Y, I_{e_s})}{\operatorname{Var}_\eta(I_{e_s})} \operatorname{Cov}_\eta(F, I_{e_s}).
$$

Setting $Y = I_f$, $k = m$, multiplying by $2/p_f$, dropping $\mathbb{E}[\operatorname{Cov}(F, I_f \mid \mathcal{F}_m)] \ge 0$ (by FKG), and using $\operatorname{Cov}_\eta(F, I_{e_r}) \ge 0$ yields

$$
D_f \;\ge\; \sum_{r=1}^{m} \frac{2}{p_{e_r}} \mathbb{E}\!\left[R_{e_r, f \mid \mathcal{F}_{r-1}} \operatorname{Cov}(F, I_{e_r} \mid \mathcal{F}_{r-1})\right]
\;\ge\; \sum_{r=1}^{m} a_r \widetilde{D}_r = a^\top \widetilde{D}.
$$

Setting $Y = I_{e_r}$, $k = r - 1$, multiplying by $2/p_{e_r}$, and using $\operatorname{Cov}_\eta(F, I_{e_s}) \ge 0$ yields

$$
D_{e_r} = \sum_{s=1}^{r-1} \frac{2}{p_{e_s}} \mathbb{E}\!\left[R_{e_s, e_r \mid \mathcal{F}_{s-1}} \operatorname{Cov}(F, I_{e_s} \mid \mathcal{F}_{s-1})\right] + \widetilde{D}_r
\;\le\; \sum_{s=1}^{r-1} \rho_{s,r} \widetilde{D}_s + \widetilde{D}_r = (M \widetilde{D})_r.
$$

Therefore, for any $c \in \mathbb{R}_{\ge 0}^m$ with $M^\top c \le a$, since $\widetilde{D} \ge 0$,

$$
D_f \;\ge\; a^\top \widetilde{D} \;\ge\; (M^\top c)^\top \widetilde{D} \;=\; c^\top (M \widetilde{D}) \;\ge\; c^\top D = \sum_{r=1}^{m} c_r D_{e_r}. \qquad \square
$$

Note that for $m = 1$ this recovers `#4685`, for $m = 2$ with collinear $(e, h)$ sharing $o$ it recovers `#5389, (4)`, and for the vertex-disjoint diagonal pairs of the four incident $i$-edges it gives a sequential matrix-telescoping form of the two-stage diagonal-pair conditioning introduced in **`#8666`, Lemma 5**. We verify Lemma 1 exhaustively across all $168$ monotone Boolean functions on a non-homogeneous $4$-edge square in `src/verify_exact_445.py`.

### Geometric Choice: The Diagonal Pair $(e_1, e_4)$ (Crediting `#8666` Lemma 5) and 4-Edge Completion $(e_1, e_4, e_2, e_3)$

Fix distinct axes $i \ne j$, origin $o = (0,0,0)$, and target edge $f = (o, y)$ with $y = e_j$. Order the **four** $i$-edges incident to $f$ as:

$$
e_1 = (o, x), \qquad e_4 = (y, y - e_i), \qquad e_2 = (o, z), \qquad e_3 = (y, y + e_i),
$$

where $x = e_i$ and $z = -e_i$. Summing (2) over all $o \in \mathbb{T}_N^3$ counts every undirected $j$-edge once and every undirected $i$-edge exactly once in each offset role $r = 1, \dots, 4$, giving $D_j \ge (\sum_{r=1}^m c_r) D_i$.

**Prior credit for the diagonal pair (`#8666`, Lemma 5).** Conditioning on the **vertex-disjoint diagonal pairs** of these same four $i$-edges was introduced in accepted **[Bai #8666, Lemma 5](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md)** (where $S_0 = \{e_2, e_3\}$ and $S_1 = \{e_1, e_4\}$ in `#8666`'s coordinates denote the two vertex-disjoint diagonal pairs of the same four edges incident to $f$, corresponding to our $\{e_1, e_4\}$ and $\{e_2, e_3\}$ up to reflection). As observed there, whereas `#5389`'s collinear pair forces pinning $P = \{o, z\}$ ($|W| = 10$, $A_H \approx 2.96$, collapsing the second-edge bound to $b = 1331/10^6$), the vertex-disjoint diagonal edge $e_4 = (y, y - e_i)$ shares $y$ with $f$ and avoids $e_1 = (o, x)$:
- On $I_{e_1} = 0$, $e_1$ is deleted; both $o$ and $y - e_i$ stay free, and the entire shortest path $(y - e_i) - (o - e_i) - o$ remains intact, with single pin $P = \{y\}$ ($|W| = 6$, $A_H \approx 1.51$).
- On $I_{e_1} = 1$, $e_1$ is contracted into a super-vertex $\{o, x\}$ (not adjacent to $y$ twice, since the cubic lattice is triangle-free); $P = \{y\}$ still has $|W| = 6$, $A_H \approx 1.59$, and $g$ actually *increases*.
- Hence $a_4 = \min_{s \in \{0, 1\}} R_{e_4, f \mid I_{e_1} = s} \approx a_1$ (`~4×` larger than `#5389`'s collinear `b`).

What we add beyond `#8666` Lemma 5 is: (i) ordering the four edges sequentially as $(e_1, e_4, e_2, e_3)$ via unit-lower-triangular matrix telescoping (Lemma 1), so $a_1$ (unconditioned) and $a_4$ (single-conditioned) are separated rather than conflated; (ii) tightening the cross-losses $\rho_{1,4}$ and $\rho_{1,3}$ below the universal $3/20$ using the random-current switching lemma (Section 1 below); and (iii) upgrading from the $63$-site radius-3 ball to $5\times 5\times 7$ bricks (`L_free` + `#4685`-style `H_sideleaf`) with optimized tangent $m_0$ and explicit $e_1$-contracted normalizers on `e4_1`.

For $e_2 = (o, z)$ conditioned on $(I_{e_1}, I_{e_4})$, pinning $o$ and adding a plus pin at $x$ on the $I_{e_1} = 0$ slice (valid by GHS/GKS since $e_1$ shares $o$) collapses $I_{e_1} \in \{0, 1\}$ to $P = \{o, x\}$, leaving only $2$ slices $I_{e_4} \in \{0, 1\}$. Symmetrically, for $e_3 = (y, y+e_i)$ conditioned on $(I_{e_1}, I_{e_4}, I_{e_2})$, collapsing $I_{e_4} \in \{0, 1\}$ into $P = \{y, y - e_i\}$ leaves $4$ slices $(I_{e_1}, I_{e_2}) \in \{0, 1\}^2$. (When $I_{e_2} = 1$, the contracted cluster $\{o, z\}$ connects to both $y$ and $y - e_i$, giving field multiplicity $2$ on that super-vertex — tracked explicitly by `W_mult` in `src/certify_557.cpp` and `src/verify_cert.py`.)

### Cross-Loss Upper Bounds $\rho_{s, r}$

1. **Universal finite-energy bound.** Conditional on all edges except $e_s, e_r$ (and any prior slice $\eta$), $I_{e_r}$ opens with probability $p_{e_r}$ (if endpoints connected) or $p_{e_r}/(2 - p_{e_r})$ (if disconnected). Hence

   $$
   R_{e_s, e_r \mid \eta}
   = \frac{p_{e_s}}{p_{e_r}} \big(\phi_\eta(I_{e_r}=1 \mid I_{e_s}=1) - \phi_\eta(I_{e_r}=1 \mid I_{e_s}=0)\big)
   \;\le\; p_{e_s} \frac{1 - p_{e_r}}{2 - p_{e_r}}
   \;\le\; \frac{p_H(1 - p_L)}{2 - p_L}
   = \frac{r_H - 1}{r_H(r_L + 1)}. \tag{3}
   $$

   On $[3/2, 8/5]$, this equals $3/20 = 0.15$.

2. **Random-current switching bound for disjoint unconditioned pairs.** For any two distinct edges $e = (a, b)$ and $h = (c, d)$ on a zero-field ferromagnet with $u_e = \phi(I_e) = \frac{p_e}{2}(1 + \langle \sigma_a \sigma_b \rangle)$, spin-to-bond conditioning gives $\operatorname{Cov}(I_e, I_h) = \frac{p_e p_h}{4} \operatorname{Cov}(\sigma_a \sigma_b, \sigma_c \sigma_d)$, so

   $$
   R_{e, h} = \frac{\operatorname{Cov}(\sigma_a \sigma_b, \sigma_c \sigma_d)}{(1 + \langle \sigma_a \sigma_b \rangle)(2/p_e - 1 - \langle \sigma_a \sigma_b \rangle)}.
   $$

   By the random-current switching lemma (Section 2 of Duminil-Copin and Tassion, [arXiv:1502.03050](https://arxiv.org/abs/1502.03050), citing Aizenman 1982, Lemma 3.2), for distinct vertices $a, b, c, d$, write

   $$
   Z^2 \operatorname{Cov}(\sigma_a\sigma_b, \sigma_c\sigma_d) = \sum_{\partial n_1=\{a,b,c,d\},\, \partial n_2=\emptyset} w(n_1) w(n_2) - \sum_{\partial n_1=\{a,b\},\, \partial n_2=\{c,d\}} w(n_1) w(n_2).
   $$

   Every term in the second sum satisfies $c \leftrightarrow d$ in $n_1 + n_2$, so switching along $\{c, d\}$ cancels the event $\{c \leftrightarrow d \text{ in } n_1 + n_2\}$ identically between the two sums, leaving only $\{c \not\leftrightarrow d \text{ in } n_1 + n_2\}$ in the first sum. On that event, since every cluster of $n_1$ meets $\{a, b, c, d\}$ in an even number of vertices, the events $\{a \leftrightarrow c,\, b \leftrightarrow d,\, c \not\leftrightarrow d\}$ and $\{a \leftrightarrow d,\, b \leftrightarrow c,\, c \not\leftrightarrow d\}$ (both measurable in $n_1 + n_2$) form a disjoint partition. Switching along $\{a, c\}$ on the first and $\{a, d\}$ on the second gives

   $$
   Z^2 \operatorname{Cov}(\sigma_a\sigma_b, \sigma_c\sigma_d) = \sum_{\partial n_1=\{b,d\},\,\partial n_2=\{a,c\}} w(n_1)w(n_2)\,\mathbf{1}[c\not\leftrightarrow d] + \sum_{\partial n_1=\{b,c\},\,\partial n_2=\{a,d\}} w(n_1)w(n_2)\,\mathbf{1}[c\not\leftrightarrow d],
   $$

   and dropping the indicators (both sums are nonnegative) yields

   $$
   0 \;\le\; \operatorname{Cov}(\sigma_a \sigma_b, \sigma_c \sigma_d) \;\le\; G(a, c) G(b, d) + G(a, d) G(b, c). \tag{4}
   $$

   For $r_H \le 2$ (so $2/p_H - 1 = (r_H+1)/(r_H-1) \ge 3$), the function $g \mapsto (1+g)(2/p_H - 1 - g)$ is strictly increasing on $[0, 1]$. Bounding the numerator from above by $5\times 5\times 7$ `H_sideleaf` two-point functions (by GKS) and bounding $\langle \sigma_o \sigma_x \rangle$ from below by $g_{ox, L}$ on $5\times 5\times 7$ `L_free` yields strictly tighter certified upper bounds on $\rho_{1,4}$ and $\rho_{1,3}$ (reported in Section 3).

---

## 2. Punctured-Lattice Covariance Framework & $5\times 5\times 7$ Embedding

Following `#5389, §§3–5` (with exact GKS and GHS proofs recalled verbatim from `#5389`'s Appendix; also in `#8666, §4.2`), when $e_r$ and $f$ share a vertex $v_0$, let $P$ be the pin set ($P = \{v_0\}$ for `1pin`, `e4_0`, `e4_1`; $P = \{v_0, v_1\}$ for `e2_0`, `e2_1`, `e3_00..11`), let $B$ be the remaining zero-field graph with $P$ deleted, and let $W$ be the exterior neighbors of $P$. Let $s_x, s_y \in W$ be the two measured spins (with field $b_{s_x} = L$ and all other pin fields raised to $m_w H$, where $m_w \in \{1, 2\}$ counts pin edges into $w$). Writing $A = E_B \cosh S$, $X = E_B[\sigma_{s_x} \sinh S]$, $g = E_B[\sigma_{s_x} \sigma_{s_y}]$, and $K = 2/p_L - 1 = (r_L + 1)/(r_L - 1)$,

$$
R_{e_r, f \mid \eta} \;\ge\; \frac{A^2 C_b}{(A + X)(KA - X)}.
$$

**General parabola tangent identity.** For any $m_0 \in (0, (K-1)/2)$, setting $c = K + \frac{K-1}{2} m_0$, $\ell = \frac{K-1}{2} - m_0$, and $D = (1 + m_0)(K - m_0)$, one checks directly that

$$
D(A + X)(KA - X) = (cA + \ell X)^2 - \left(\frac{K+1}{2}\right)^2 (X - m_0 A)^2 \;\le\; (cA + \ell X)^2. \tag{5}
$$

This generalizes `#5389`'s fixed $(K=5, m_0=3/5)$ identity to arbitrary coupling lower endpoints $r_L$ and allows optimizing $m_0$ (dropping $m_0$ from $0.60$ toward $0.51\text{--}0.53$ on $[3/2, 8/5]$).

**Two-copy numerator & pair-deficit majorant.** Writing $t_v = \tanh b_v = (r_v^{m_v} - 1)/(r_v^{m_v} + 1)$ and $J^2 = \prod_{v \in W} (1 - t_v^2)^{-1}$, the affine majorant

$$
B(g) = \sum_{|T|\text{ even}} w_T U_T - w_{xy}(U_{xy} - g) - \sum_{w \in W \setminus \{s_x, s_y\}} \min\!\left\{\frac{w_{xw}}{U_{yw}}, \frac{w_{yw}}{U_{xw}}\right\}(U_{xw} U_{yw} - g + d_w)
$$

(with $w_T = c \prod_{v \in T} t_v + \ell \prod_{v \in T \triangle \{s_x\}} t_v$) and the numerator lower bound $A^2 C_b \ge g + \sum_{w \in W \setminus \{s_x, s_y\}} \sinh^2(b_w)\, d_w$ prove $R_{e_r, f \mid \eta} \ge \alpha$ whenever $D[g + \sum \sinh^2(b_w) d_w] - \alpha J^2 B(g)^2 \ge 0$ at both endpoints $g = g_{\min}$ and $g = 1$ (by concavity in $g$). Each single-site deficit satisfies

$$
d_w \;\ge\; \frac{G_{s_x s_y}^{B \setminus \{w\}, L,\text{free}}}{\big(E_{B \setminus \{w\}, H,\text{upper}} \cosh \sum_{v \sim w,\, v \in B} K_{wv} \sigma_v\big)^2}. \tag{6}
$$

For `e4_1`, where $e_1 = (o, x)$ is contracted in $B$, we explicitly compute the $5$-field normalizer in (6) **with $e_1$ contracted** for all four sites $w \in W \setminus \{y-e_i, o\}$ (`e1c_323`, `e1c_233`, `e1c_222`, `e1c_224`). For `e2_0..1` and `e3_00..11`, we set $d_w = 0$ conservatively.

**Legal $N \ge 8$ torus embedding of $5\times 5\times 7$ bricks.** Every brick uses vertex set $Q = \{0,1,2,3,4\}^2 \times \{0,1,2,3,4,5,6\}$ centered at $(2,2,3)$:
- For `L_free` lower bounds ($g, g_{\mathrm{del}}, g_{ox,L}$), all edges outside $Q$ are deleted; $Q$ has spans $5, 5, 7 < 8$, so it embeds injectively with no wraparound on every torus $\mathbb{T}_N^3$ with $N \ge 8$.
- For `H_sideleaf` upper bounds ($U_T$, `norm5`, `rho_G`), all bonds outside $Q$ are raised to $H$. Along the four $x, y$ side faces ($x \in \{0, 4\}$ or $y \in \{0, 4\}$), outward neighbors at $x, y \in \{-1, 5\}$ span $7 < 8$ (strictly disjoint on $N \ge 8$); sites whose inside endpoint has $(x+y+z) \bmod 2 = 0$ are retained as fluctuating leaves (same parity, mutually non-adjacent, effective coupling ratio $L_{\mathrm{leaf}} = (r_H^6 + 1)/(r_H + r_H^5) < r_H$, as in `#4685`), while opposite-parity side neighbors and the two $z$-face neighbors ($z = -1, 7$, at distance $4$ from $z = 3$) are pinned directly $+$. (Even at $N = 8$, where $z = -1 \equiv 7$, both $z$-faces map to the single pinned $+$ vertex.)
- Note for $w$-centered normalizer bricks in `e4_1`: the contracted edge $e_1 = (o, x)$ lies at offset $\le 2$ from every $w \in W \setminus \{y-e_i, o\}$, hence strictly inside $Q$ centered at $w$.

---

## 3. Certified Results & Comparison with Accepted `#8666` Baseline

| Box $[r_L, r_H]$ | $H/L$ | Single-edge $a_1$ | Diagonal $a_4$ ($e_1=0 / e_1=1$) | $\rho_{1,4}$ | Certified FK $D_j / D_i$ | Target | Corrected $c_{\mathrm{elem}}$ (7) | `#8666` Eq. (1) $c_{\mathrm{FK}}^{\mathrm{glob}}$ | `#8666` Eq. (4) $c_{\mathrm{spin}}^{\mathrm{simple}}$ (spin only) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $[3/2, 8/5]$ (4-edge) | $1.159$ | $0.00546498$ | $0.00534653 / 0.00592179$ | $0.110948$ | **$0.01083952$** | $1/93$ | $0.00207956$ | $0.00232172$ | $0.02125035$ |
| $[3/2, 8/5]$ ($e_1, e_4$ DCT) | $1.159$ | $0.00546498$ | $0.00534653$ | $0.110948$ | $0.01021832$ | — | $0.00207956$ | $0.00232172$ | $0.02125035$ |
| $[3/2, 8/5]$ ($e_1, e_4$ univ.) | $1.159$ | $0.00546498$ | $0.00534653$ | $0.150000$ | $0.01000953$ | — | $0.00207956$ | $0.00232172$ | $0.02125035$ |
| $[3/2, 8/5]$ (`4×4×7/4×4×5` exact) | $1.159$ | $0.00505726$ | $0.00423683 / 0.00411761$ | $0.150000$ | $0.00855723$ | $1/120$ | $0.00207956$ | $0.00232172$ | $0.02125035$ |
| $[7/5, 17/10]$ ($e_1, e_4$) | $1.577$ | $0.00179213$ | $0.00178692$ | $0.171569$ | $0.00327247$ | $1/310$ | $0.00092647$ | $0.00104438$ | $0.01106650$ |
| $[4/3, 7/4]$ ($e_1, e_4$) | $1.945$ | $0.00086701$ | $0.00087004$ | $0.183673$ | $0.00157724$ | $1/640$ | $0.00051634$ | $0.00058600$ | $0.00712134$ |
| $[5/4, 2]$ ($e_1, e_4$) | $3.106$ | $0.00017258$ | $0.00017315$ | $0.222222$ | $0.00030725$ | $1/3260$ | $0.00013056$ | $0.00014964$ | $0.00213609$ |

For $[3/2, 8/5]$ (4-edge completion $(e_1, e_4, e_2, e_3)$ with conservative $d_w = 0$ on $e_2, e_3$), the certified auxiliary parameters are:
- $d_1 = 0.033848$, $d_0 = 0.032968$, $d_c = 0.035288$ (with `norm5` $= 1.939963$ normal, $2.047004$ for $e_1$-contracted);
- $a_2 = 0.00045917$ (`e2_0`: $0.000459$, `e2_1`: $0.004389$), $a_3 = 0.00045655$ (`e3_00`: $0.000457$, `e3_10`: $0.004680$, `e3_01`: $0.000510$, `e3_11`: $0.003952$);
- $\rho_{1,4} = 0.110948$, $\rho_{1,3} = 0.119283$, and universal $\rho = 3/20 = 0.150000$ for all other pairs;
- Solved weights $c = (0.00477284,\; 0.00521944,\; 0.00039069,\; 0.00045655) \ge 0$, summing to **$0.01083952 \ge 1/93$** (**`+4.68%`** over `#8666`'s raw independent-coupling FK floor `0.010354868`, `1.9508×` `#5389`'s `111127/20000000`, and `10.48×` `#4685`'s `736/711555`).

Exact comparison against accepted submissions on $3/2 \le e^{2K_e} \le 8/5$ ($N \ge 8$, $h = 0$, all increasing $q=2$ FK bond observables):

| Submission | Coupling box | Single-edge $a_1$ | Second-edge conditional | Directional $D_j / D_i$ | Ratio vs. `#8666` inh. raw |
|---|---|---:|---:|---:|---:|
| Yu `#4685` | homogeneous | $736/711555 \approx 0.001034$ | — | $736/711555 \approx 0.001034$ | $0.100\times$ |
| Kuang `#5389` | independent | $4425/10^6 = 0.004425$ | $1331/10^6 = 0.001331$ (collinear) | $111127/20000000 \approx 0.005556$ | $0.537\times$ |
| **Bai `#8666` Eq. (1) ($c_{\mathrm{FK}}^{\mathrm{glob}}$, $N \ge 4$)** | **independent** | $0.001161$ | $0.001161$ (diagonal, Lemma 5) | $250/107679 \approx 0.002322$ | $0.224\times$ |
| **Bai `#8666` Theorem 2(3) (baseline)** | **independent** | $494/10^5$ (raw $0.004942$) | diagonal (Lemma 5) | **$207/20000 > 1/97$ (raw $0.010354868$)** | **$1.000\times$** |
| **Bai `#8666` Theorem 2(4) (stronger hom.)** | **homogeneous** | — | diagonal (Lemma 5) | **$1339/100000 > 1/75$ (raw $0.013399675$)** | **$1.294\times$** |
| Ours — Theorem 3 corrected (7) ($N \ge 4$) | independent | $0.001124$ | $0.001124$ (diagonal) | $5683200/2732884729 \approx 0.002080$ | $0.201\times$ (weaker than `#8666` Eq. (1)) |
| Ours — Zero-float `4×4×7/4×4×5` (`verify_exact_445.py`) | independent | $0.005057$ | $0.004118$ (diagonal, $d=0$) | $0.008557 > 1/120$ | $0.826\times$ (`1.540×` `#5389`) |
| **Ours — Certified `5×5×7` 4-edge (`verify_cert.py`)** | **independent** | **$0.005465$** | **$0.005347$** (diagonal) | **$0.01083952 > 1/93$** | **$1.0468\times$ (`+4.68%`; `0.8095×` hom. `#8666`)** |

*Note on the narrower spin-correlation class:* `#8666` Theorem 1 gives `149/5000 = 0.0298` (inhomogeneous, raw `0.029840058`) and `2/59 ≈ 0.033898` (homogeneous, raw `0.033923357`) on $[3/2, 8/5]$, and its closed-form $c_{\mathrm{spin}}^{\mathrm{simple}}$ (Eq. (4)) exceeds our certified FK constants on all four boxes above (last column of first table). Those bounds do not apply to general increasing $q=2$ FK bond observables, so the two results are strictly complementary on the FK vs. spin observable classes, while for the infinite-volume spin corollaries (Theorem 4) `#8666` Theorem 3 is strictly stronger.

### Three-Layer Soundness Architecture

1. **Primary prover (`src/certify_557.cpp`, compiled with `-O3 -std=c++17 -fopenmp -frounding-math -Wall -Wextra -Wpedantic -Werror`).** Spin-basis $5\times 5\times 7$ transfer matrix with NO `std::pow`, NO `std::sqrt`, exact dyadic enclosures of every rational constant $(r_L, r_H, L_{\mathrm{leaf}})$, exact `ldexp` power-of-2 rescaling with shared shift schedules across passes, and hardware `FE_DOWNWARD`/`FE_UPWARD` rounding set and canary-verified inside every OpenMP thread. Every DP loop contains only additions and multiplications of nonnegative numbers. Outputs lossless C99 hexfloats to `data/cert_557_intervals.json`.
2. **Independent dual-basis prover (`src/independent_557.cpp`).** Completely independent representation (high-temperature $\tanh$ subgraph expansion where **every** DP entry and **every** correlation $g_L, g_{\mathrm{del}}, U_T$, `norm5`, `rho_G` is computed as a ratio of purely nonnegative sums with **zero subtraction**), transposed $(x \leftrightarrow y)$ coordinates, and `FE_UPWARD`-only negated outward rounding (`FE_DOWNWARD` never used). Outputs `data/indep_557_intervals.json`.
3. **Exact pure-integer `Fraction` layer (`src/verify_exact_445.py` & `src/verify_cert.py`).**
   - `verify_exact_445.py` uses **zero floating point**: verifies Lemma 1 across all $168$ monotone Boolean functions on a non-homogeneous $4$-edge square, verifies corrected Theorem 3's closed-form $c_{\mathrm{elem}}(3/2, 8/5) = 5683200/2732884729 < 250/107679$ (`#8666` Eq. (1)), checks the `r_L > 2` branch, and certifies a standalone zero-float $4\times 4\times 7 / 4\times 4\times 5$ diagonal-pair bound (`0.00855723 > 1/120`, smaller than `#8666`'s `0.010354868`).
   - `verify_cert.py` parses every hexfloat losslessly via `float.fromhex` into exact Python `Fraction`, verifies strict rational enclosures of inputs, verifies strict interval overlap between `certify_557` and `independent_557` on all primary quantities and all $64$ `U_hi` entries of `1pin`, `e4_0`, `e4_1`, checks all endpoints $g = g_{\min}$ and $g = 1$, checks $c \ge 0$ and $M^\top c \le a$ in exact `Fraction`, asserts `c_elem < c_FK^glob` (`#8666` Eq. (1)) on all boxes and at `(3, 3)`, and rejects `16/16` adversarial mutations under `--tamper` (including `T15_eq7_old_max_branch` catching the old erroneous `0.001849` `\max` expression in Eq. (7) and `T16_eq7_wrong_rL_gt2_branch` catching misapplication of the $r_L \le 2$ branch at $r_L = 3$).

---

## 4. Corrected Closed-Form All-Box Bound (Theorem 3 — Strictly Weaker than `#8666` Eq. (1))

**Theorem 3 (Corrected Eq. (7)).** For **every** $1 < r_L \le r_H < \infty$, on every simple-cubic torus $\mathbb{T}_N^3$ of side $N \ge 4$ with zero external field and independent edge couplings $e^{2K_e} \in [r_L, r_H]$, for every parameter-independent increasing $q=2$ FK bond observable $F$ and all $i \ne j$,

$$
D_j \;\ge\; c_{\mathrm{elem}}(r_L, r_H)\,D_i, \qquad
c_{\mathrm{elem}}(r_L, r_H) := \left(2 - \frac{r_H - 1}{r_H(r_L + 1)}\right) \frac{4 r_L r_H^5 (r_L - 1)^2}{(r_L + 1)^2 (r_L r_H^5 + 1)^2 \cdot d(r_L)} > 0, \tag{7}
$$

where the piecewise denominator factor is

$$
d(r_L) := \begin{cases} \dfrac{4}{r_L - 1}, & 1 < r_L \le 2, \\[8pt] \dfrac{r_L^2}{(r_L - 1)^2}, & r_L > 2. \end{cases}
$$

*Proof.* Apply Lemma 1 to the diagonal pair $(e_1, e_4)$ (`#8666` Lemma 5) with universal cross-loss (3): $\rho_{1,4} \le (r_H - 1)/(r_H(r_L + 1))$. In each of the three punctured graphs (`1pin`, `e4_0`, `e4_1`), $|W| = 6$ with one edge at field $L$ and five edges at field $\le H$, so $A = E_B \cosh S \le \cosh(L + 5H) = \frac{1}{2}(\sqrt{r_L r_H^5} + 1/\sqrt{r_L r_H^5})$, giving $A^2 \le (r_L r_H^5 + 1)^2 / (4 r_L r_H^5)$. Keeping only the single 2-edge path connecting $s_x$ to $s_y$ in $B$ (`x - (1,1,0) - y` for `1pin`; `(y - e_i) - (o - e_i) - o` for `e4_0` and `e4_1`, disjoint from $e_1$) gives $A^2 C_b \ge g \ge \tanh^2 L = (r_L - 1)^2/(r_L + 1)^2$ by GKS. Finally, with $K = (r_L+1)/(r_L-1)$, the maximum of $(1+m)(K-m)$ over $m \in [0, 1]$ is $2(K-1) = 4/(r_L-1)$ if $K \ge 3$ ($1 < r_L \le 2$) and $((K+1)/2)^2 = r_L^2/(r_L-1)^2$ if $K < 3$ ($r_L > 2$), i.e. $d(r_L)$. Substituting $c_1 = a - \rho_{1,4} a$, $c_4 = a$ proves (7). All vertices lie in $\{-1,0,1\} \times \{0,1\} \times \{0\}$, embedding on every torus $N \ge 4$. $\square$

**Correction note (`rev-1`).** An earlier draft of (7) mistakenly printed $\max\{4/(r_L-1),\, r_L^2/(r_L-1)^2\}$ in place of $d(r_L)$. At $r_L = 3/2$, that literal `\max` equals $\max\{8, 9\} = 9$ rather than $d(3/2) = 8$, giving $15155200/8198654187 \approx 0.001849$ instead of the code/proof value $c_{\mathrm{elem}}(3/2, 8/5) = 5683200/2732884729 \approx 0.002080$. The code and proof text always used the piecewise factor $d(r_L)$; tamper test `T15_eq7_old_max_branch` in `src/verify_cert.py` now explicitly rejects the erroneous `\max` value.

**Dominance of `#8666` Eq. (1) on every box $[r_L, r_H]$.** Equation (1) of accepted `#8666` ($c_{\mathrm{FK}}^{\mathrm{glob}}$) is **strictly stronger than corrected (7) on every box $1 < r_L \le r_H < \infty$**. Indeed, writing $\Pi_0 = r_L r_H^5 > 1$, $K_d = (r_L+1)/(r_L-1)$, $m_* = (\Pi_0-1)/(\Pi_0+1) \in (0, 1)$, $m_{\mathrm{peak}} = (K_d-1)/2$, and $m_{\mathrm{eff}} = \min(m_*, m_{\mathrm{peak}})$:
- Every factor $4 \Pi_0 (r_L - 1)^2 / ((r_L + 1)^2 (\Pi_0 + 1)^2)$ is identical in both formulas;
- `#8666`'s numerator prefactor $2$ strictly exceeds our $2 - (r_H-1)/(r_H(r_L+1))$ (since `#8666` Lemma 5(1) drops no subtraction term on $S_0$);
- Because $m_* < 1$, we have $m_{\mathrm{eff}} < 1 \le m_{\mathrm{peak}}$ when $1 < r_L \le 2$ and $m_{\mathrm{eff}} \le m_{\mathrm{peak}}$ when $r_L > 2$, so $(1 + m_{\mathrm{eff}})(K_d - m_{\mathrm{eff}}) \le d(r_L)$ (strictly when $r_L \le 2$).

Specifically: `[3/2, 8/5]`: `250/107679 ≈ 0.002322` vs. `0.002080` (`1.116×`); `[7/5, 17/10]`: `0.001044` vs. `0.000926` (`1.127×`); `[4/3, 7/4]`: `0.000586` vs. `0.000516` (`1.135×`); `[5/4, 2]`: `0.000150` vs. `0.000131` (`1.146×`).

---

## 5. Heuristic Numerical Context (NOT Used in Any Proof)

For orientation only (no proof step depends on Monte Carlo data), a single-cluster Wolff simulation on $\mathbb{T}_{10}^3$ at isotropic $K = (L, L, L)$ with $F = I_{e_0}$ (a single $i$-edge) yielded $D_j / D_i \approx 0.0936$ (and $0.196$ at $(H,L,L)$, $0.353$ at $K \approx 0.22165$, $0.365$ at $(H,H,H)$), while the local ratios at $(L, L, L)$ were $R_{e_1, f} \approx 0.0106$, $R_{e_1, e_2} \approx 0.00365$, $R_{e_1, e_3} \approx 0.00826$, and $R_{e_1, e_4} \approx 0.00100$. (The true optimal uniform constant over all increasing bond functions $F$ is smaller than $0.0936$, since $F = I_{e_0}$ is not proved extremal for the directional sum.)
