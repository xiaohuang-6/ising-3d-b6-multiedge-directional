# Multi-Edge Matrix-Telescoping Directional Response Bounds for the Anisotropic 3D Ising Model

This is a **partial result** for [Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/), Block B6 of the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/B6/). It does **not** prove existence of critical exponents as limits or equality of critical exponents across distinct fixed coupling ratios $(J_1 : J_2 : J_3) \ne (J_1' : J_2' : J_3')$; that full universality conjecture remains open.

Building on [Yu #4685](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md) and [Kuang #5389](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/proof.md), we establish:

1. **Theorem 1 (General $m$-edge matrix-telescoping FK inequality & cross-loss upper bounds).** Extends single-edge regression (`#4685`) and collinear two-edge conditioning (`#5389`) to any finite ordered tuple $(e_1, \dots, e_m)$ of edges, introducing the **vertex-disjoint diagonal pair** $(e_1, e_4) = ((o, o+e_i), (y, y-e_i))$ and its 4-edge completion $(e_1, e_4, e_2, e_3)$, together with random-current switching upper bounds on $\rho_{1,4}$ and $\rho_{1,3}$.
2. **Theorem 2 (Sharper uniform directional response bound on $3/2 \le e^{2K_e} \le 8/5$).** On any simple-cubic torus $\mathbb{T}_N^3$ of side $N \ge 8$ with zero external field and independent edge couplings $3/2 \le e^{2K_e} \le 8/5$, for every parameter-independent increasing $q=2$ FK bond observable $F$ and all distinct axes $i \ne j$,
   $$
   \boxed{\; D_j \;\ge\; c_{\mathrm{B6}}\, D_i \;\ge\; \frac{1}{93}\,D_i \;>\; 1.95 \times \frac{1}{180}\,D_i. \;} \tag{1}
   $$
   Certified in two independent ways: (a) a hardware-directed-rounding (`FE_DOWNWARD`/`FE_UPWARD`, `-frounding-math`) spin-basis C++17 prover (`src/certify_557.cpp`) on $5\times 5\times 7$ bricks, cross-verified by a completely independent nonnegative high-temperature $\tanh$ dual-basis prover (`src/independent_557.cpp`) and audited in exact Python `Fraction` arithmetic (`src/verify_cert.py`), yielding $c_{\mathrm{B6}} = 0.01083952 > 1/93$ ($1.9511\times$ `#5389`'s $1/180$ and $10.48\times$ `#4685`'s $736/711555$); and (b) a **zero-float pure-integer/Fraction** certificate (`src/verify_exact_445.py`) on $4\times 4\times 7 / 4\times 4\times 5$ bricks independently certifying $D_j \ge 0.00855723\,D_i > D_i/120$ ($1.540\times$ `#5389`).
3. **Theorem 3 (Closed-form all-box bound & wider certified boxes up to $H/L \approx 3.11$).** Gives an explicit zero-computer closed-form positive lower bound $c_{\mathrm{elem}}(r_L, r_H) > 0$ valid for every $1 < r_L \le r_H < \infty$ and every torus $N \ge 4$ (yielding $c_{\mathrm{elem}}(3/2, 8/5) = 5683200/2732884729 \approx 0.00207956 > 2 \times 736/711555$ with zero computation!), plus certified $5\times 5\times 7$ directional bounds on $[7/5, 17/10]$, $[4/3, 7/4]$, and $[5/4, 2]$.
4. **Theorem 4 (Critical-cone, temperature-shift, elasticity, and centered-pressure corollaries).** See [consequences.md](consequences.md).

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

Note that for $m = 1$ this recovers `#4685`, and for $m = 2$ with collinear $(e, h)$ sharing $o$ it recovers `#5389, (4)`. We verify Lemma 1 exhaustively across all $168$ monotone Boolean functions on a non-homogeneous $4$-edge square in `src/verify_exact_445.py`.

### Geometric Choice: The Diagonal Pair $(e_1, e_4)$ and 4-Edge Star $(e_1, e_4, e_2, e_3)$

Fix distinct axes $i \ne j$, origin $o = (0,0,0)$, and target edge $f = (o, y)$ with $y = e_j$. Order the **four** $i$-edges incident to $f$ as:

$$
e_1 = (o, x), \qquad e_4 = (y, y - e_i), \qquad e_2 = (o, z), \qquad e_3 = (y, y + e_i),
$$

where $x = e_i$ and $z = -e_i$. Summing (2) over all $o \in \mathbb{T}_N^3$ counts every undirected $j$-edge once and every undirected $i$-edge exactly once in each offset role $r = 1, \dots, 4$, giving $D_j \ge (\sum_{r=1}^m c_r) D_i$.

**Why the diagonal pair $(e_1, e_4)$ gives a ~4× jump on the second edge.** In `#5389`, $e_2$ shares vertex $o$ with $e_1$, so reducing both slices $I_{e_1} \in \{0, 1\}$ requires pinning $P = \{o, z\}$ ($|W| = 10$ exterior neighbors, $A_H \approx 2.96$, $A_H^2 \approx 8.75$), collapsing the second-edge bound to $b = 1331/10^6$. By contrast, $e_4 = (y, y - e_i)$ is **vertex-disjoint** from $e_1 = (o, x)$ and shares $y$ with $f$:
- On $I_{e_1} = 0$, $e_1$ is deleted; both $o$ and $y - e_i$ stay free, and the entire shortest path $(y - e_i) - (o - e_i) - o$ remains intact, with single pin $P = \{y\}$ ($|W| = 6$, $A_H \approx 1.51$).
- On $I_{e_1} = 1$, $e_1$ is contracted into a super-vertex $\{o, x\}$ (not adjacent to $y$ twice, since the cubic lattice is triangle-free); $P = \{y\}$ still has $|W| = 6$, $A_H \approx 1.59$, and $g$ actually *increases*!
- Hence $a_4 = \min_{s \in \{0, 1\}} R_{e_4, f \mid I_{e_1} = s} \approx a_1$ (`~4×` larger than `#5389`'s `b`!).

For $e_2 = (o, z)$ conditioned on $(I_{e_1}, I_{e_4})$, pinning $o$ and adding a plus pin at $x$ on the $I_{e_1} = 0$ slice (valid by GHS/GKS since $e_1$ shares $o$) collapses $I_{e_1} \in \{0, 1\}$ to $P = \{o, x\}$, leaving only $2$ slices $I_{e_4} \in \{0, 1\}$. Symmetrically, for $e_3 = (y, y+e_i)$ conditioned on $(I_{e_1}, I_{e_4}, I_{e_2})$, collapsing $I_{e_4} \in \{0, 1\}$ into $P = \{y, y - e_i\}$ leaves $4$ slices $(I_{e_1}, I_{e_2}) \in \{0, 1\}^2$. (When $I_{e_2} = 1$, the contracted cluster $\{o, z\}$ connects to both $y$ and $y - e_i$, giving field multiplicity $2$ on that super-vertex — tracked explicitly by `W_mult` in `src/certify_557.cpp` and `src/verify_cert.py`!)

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

Following `#5389, §§3–5` (with exact GKS and GHS proofs recalled verbatim from `#5389`'s Appendix), when $e_r$ and $f$ share a vertex $v_0$, let $P$ be the pin set ($P = \{v_0\}$ for `1pin`, `e4_0`, `e4_1`; $P = \{v_0, v_1\}$ for `e2_0`, `e2_1`, `e3_00..11`), let $B$ be the remaining zero-field graph with $P$ deleted, and let $W$ be the exterior neighbors of $P$. Let $s_x, s_y \in W$ be the two measured spins (with field $b_{s_x} = L$ and all other pin fields raised to $m_w H$, where $m_w \in \{1, 2\}$ counts pin edges into $w$). Writing $A = E_B \cosh S$, $X = E_B[\sigma_{s_x} \sinh S]$, $g = E_B[\sigma_{s_x} \sigma_{s_y}]$, and $K = 2/p_L - 1 = (r_L + 1)/(r_L - 1)$,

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

## 3. Certified Results & Verification Architecture

| Box $[r_L, r_H]$ | $H/L$ | Single-edge $a_1$ | Diagonal $a_4$ ($e_1=0 / e_1=1$) | $\rho_{1,4}$ | Certified $D_j / D_i$ | Target | Closed-form $c_{\mathrm{elem}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $[3/2, 8/5]$ (4-edge) | $1.159$ | $0.00546498$ | $0.00534653 / 0.00592179$ | $0.110948$ | **$0.01083952$** | $1/93$ | $0.00207956$ |
| $[3/2, 8/5]$ ($e_1, e_4$ DCT) | $1.159$ | $0.00546498$ | $0.00534653$ | $0.110948$ | $0.01021832$ | — | $0.00207956$ |
| $[3/2, 8/5]$ ($e_1, e_4$ univ.) | $1.159$ | $0.00546498$ | $0.00534653$ | $0.150000$ | $0.01000953$ | — | $0.00207956$ |
| $[3/2, 8/5]$ (`4×4×7/4×4×5` exact) | $1.159$ | $0.00505726$ | $0.00423683 / 0.00411761$ | $0.150000$ | $0.00855723$ | $1/120$ | $0.00207956$ |
| $[7/5, 17/10]$ ($e_1, e_4$) | $1.577$ | $0.00179213$ | $0.00178692$ | $0.171569$ | $0.00327247$ | $1/310$ | $0.00092647$ |
| $[4/3, 7/4]$ ($e_1, e_4$) | $1.945$ | $0.00086701$ | $0.00087004$ | $0.183673$ | $0.00157724$ | $1/640$ | $0.00051634$ |
| $[5/4, 2]$ ($e_1, e_4$) | $3.106$ | $0.00017258$ | $0.00017315$ | $0.222222$ | $0.00030725$ | $1/3260$ | $0.00013056$ |

For $[3/2, 8/5]$ (4-edge completion $(e_1, e_4, e_2, e_3)$ with conservative $d_w = 0$ on $e_2, e_3$), the certified auxiliary parameters are:
- $d_1 = 0.033848$, $d_0 = 0.032968$, $d_c = 0.035288$ (with `norm5` $= 1.939963$ normal, $2.047004$ for $e_1$-contracted);
- $a_2 = 0.00045917$ (`e2_0`: $0.000459$, `e2_1`: $0.004389$), $a_3 = 0.00045655$ (`e3_00`: $0.000457$, `e3_10`: $0.004680$, `e3_01`: $0.000510$, `e3_11`: $0.003952$);
- $\rho_{1,4} = 0.110948$, $\rho_{1,3} = 0.119283$, and universal $\rho = 3/20 = 0.150000$ for all other pairs;
- Solved weights $c = (0.00477284,\; 0.00521944,\; 0.00039069,\; 0.00045655) \ge 0$, summing to **$0.01083952 \ge 1/93$** ($1.9511\times$ `#5389`'s $1/180 = 0.005556$, and $10.48\times$ `#4685`'s $736/711555 = 0.001034$).

Exact comparison against prior accepted submissions on the identical domain ($N \ge 8$, all increasing $q=2$ FK bond observables, $3/2 \le e^{2K_e} \le 8/5$):

| Submission | Single-edge $a_1$ | Second-edge conditional | Directional $D_j / D_i$ | Ratio vs. `#5389` |
|---|---:|---:|---:|---:|
| Yu `#4685` (homogeneous box) | $736/711555 \approx 0.001034$ | — | $736/711555 \approx 0.001034$ | $0.186\times$ |
| Kuang `#5389` (independent edges) | $4425/10^6 = 0.004425$ | $1331/10^6 = 0.001331$ (collinear) | $111127/20000000 \approx 0.005556$ | $1.000\times$ |
| **Ours — Theorem 3 ($c_{\mathrm{elem}}$, zero computer, $N \ge 4$)** | $0.001124$ | $0.001124$ (diagonal) | $5683200/2732884729 \approx 0.002080$ | $0.374\times$ ($2.01\times$ `#4685`) |
| **Ours — Zero-float `4×4×7/4×4×5` (`verify_exact_445.py`)** | $0.005057$ | $0.004118$ (diagonal, $d=0$) | $0.008557 > 1/120$ | $1.540\times$ |
| **Ours — Certified `5×5×7` 4-edge (`verify_cert.py`)** | **$0.005465$** | **$0.005347$** (diagonal) | **$0.010840 > 1/93$** | **$1.951\times$** |

### Three-Layer Soundness Architecture

1. **Primary prover (`src/certify_557.cpp`, compiled with `-O3 -std=c++17 -fopenmp -frounding-math -Wall -Wextra -Wpedantic -Werror`).** Spin-basis $5\times 5\times 7$ transfer matrix with NO `std::pow`, NO `std::sqrt`, exact dyadic enclosures of every rational constant $(r_L, r_H, L_{\mathrm{leaf}})$, exact `ldexp` power-of-2 rescaling with shared shift schedules across passes, and hardware `FE_DOWNWARD`/`FE_UPWARD` rounding set and canary-verified inside every OpenMP thread. Every DP loop contains only additions and multiplications of nonnegative numbers. Outputs lossless C99 hexfloats to `data/cert_557_intervals.json`.
2. **Independent dual-basis prover (`src/independent_557.cpp`).** Completely independent representation (high-temperature $\tanh$ subgraph expansion where **every** DP entry and **every** correlation $g_L, g_{\mathrm{del}}, U_T$, `norm5`, `rho_G` is computed as a ratio of purely nonnegative sums with **zero subtraction**), transposed $(x \leftrightarrow y)$ coordinates, and `FE_UPWARD`-only negated outward rounding (`FE_DOWNWARD` never used). Outputs `data/indep_557_intervals.json`.
3. **Exact pure-integer `Fraction` layer (`src/verify_exact_445.py` & `src/verify_cert.py`).**
   - `verify_exact_445.py` uses **zero floating point**: verifies Lemma 1 across all $168$ monotone Boolean functions on a non-homogeneous $4$-edge square, verifies Theorem 3's closed-form $c_{\mathrm{elem}}(3/2, 8/5)$, and certifies a standalone zero-float $4\times 4\times 7 / 4\times 4\times 5$ diagonal-pair bound exceeding $1/120$.
   - `verify_cert.py` parses every hexfloat losslessly via `float.fromhex` into exact Python `Fraction`, verifies strict rational enclosures of inputs, verifies strict interval overlap between `certify_557` and `independent_557` on all primary quantities and all $64$ `U_hi` entries of `1pin`, `e4_0`, `e4_1`, checks all endpoints $g = g_{\min}$ and $g = 1$, checks $c \ge 0$ and $M^\top c \le a$ in exact `Fraction`, and rejects `14/14` adversarial mutations under `--tamper`.

---

## 4. Closed-Form All-Box Theorem (Theorem 3)

**Theorem 3.** For **every** $1 < r_L \le r_H < \infty$, on every simple-cubic torus $\mathbb{T}_N^3$ of side $N \ge 4$ with zero external field and independent edge couplings $e^{2K_e} \in [r_L, r_H]$, for every parameter-independent increasing $q=2$ FK bond observable $F$ and all $i \ne j$,

$$
D_j \;\ge\; c_{\mathrm{elem}}(r_L, r_H)\,D_i, \qquad
c_{\mathrm{elem}}(r_L, r_H) := \left(2 - \frac{r_H - 1}{r_H(r_L + 1)}\right) \frac{4 r_L r_H^5 (r_L - 1)^2}{(r_L + 1)^2 (r_L r_H^5 + 1)^2 \cdot \max\!\left\{\frac{4}{r_L - 1},\, \frac{r_L^2}{(r_L - 1)^2}\right\}} > 0. \tag{7}
$$

*Proof.* Apply Lemma 1 to the diagonal pair $(e_1, e_4)$ with universal cross-loss (3): $\rho_{1,4} \le (r_H - 1)/(r_H(r_L + 1))$. In each of the three punctured graphs (`1pin`, `e4_0`, `e4_1`), $|W| = 6$ with one edge at field $L$ and five edges at field $\le H$, so $A = E_B \cosh S \le \cosh(L + 5H) = \frac{1}{2}(\sqrt{r_L r_H^5} + 1/\sqrt{r_L r_H^5})$, giving $A^2 \le (r_L r_H^5 + 1)^2 / (4 r_L r_H^5)$. Keeping only the single 2-edge path connecting $s_x$ to $s_y$ in $B$ (`x - (1,1,0) - y` for `1pin`; `(y - e_i) - (o - e_i) - o` for `e4_0` and `e4_1`, disjoint from $e_1$!) gives $A^2 C_b \ge g \ge \tanh^2 L = (r_L - 1)^2/(r_L + 1)^2$ by GKS. Finally, with $K = (r_L+1)/(r_L-1)$, the maximum of $(1+m)(K-m)$ over $m \in [0, 1]$ is $2(K-1) = 4/(r_L-1)$ if $K \ge 3$ ($r_L \le 2$) and $((K+1)/2)^2 = r_L^2/(r_L-1)^2$ if $K < 3$ ($r_L > 2$). Substituting $c_1 = a - \rho_{1,4} a$, $c_4 = a$ proves (7). All vertices lie in $\{-1,0,1\} \times \{0,1\} \times \{0\}$, embedding on every torus $N \ge 4$. $\square$

At $(r_L, r_H) = (3/2, 8/5)$, this 5-line zero-computer formula gives $c_{\mathrm{elem}}(3/2, 8/5) = 5683200/2732884729 \approx 0.00207956$, already **more than twice** `#4685`'s brick certificate $736/711555 \approx 0.00103435$.

---

## 5. Heuristic Numerical Context (NOT Used in Any Proof)

For orientation only (no proof step depends on Monte Carlo data), a single-cluster Wolff simulation on $\mathbb{T}_{10}^3$ at isotropic $K = (L, L, L)$ with $F = I_{e_0}$ (a single $i$-edge) yielded $D_j / D_i \approx 0.0936$ (and $0.196$ at $(H,L,L)$, $0.353$ at $K \approx 0.22165$, $0.365$ at $(H,H,H)$), while the local ratios at $(L, L, L)$ were $R_{e_1, f} \approx 0.0106$, $R_{e_1, e_2} \approx 0.00365$, $R_{e_1, e_3} \approx 0.00826$, and $R_{e_1, e_4} \approx 0.00100$. (The true optimal uniform constant over all increasing bond functions $F$ is smaller than $0.0936$, since $F = I_{e_0}$ is not proved extremal for the directional sum.)
