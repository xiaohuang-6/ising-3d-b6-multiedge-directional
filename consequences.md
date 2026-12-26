# Critical-Point Consequences (Withdrawn as an Upgraded Result — Already Covered by Accepted `#8666`, Theorem 3)

> **Status (`rev-1`):** This section (formerly "Theorem 4") is **withdrawn as an upgraded result**. Accepted **[Bai #8666, Theorem 3](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md)** (posted before our submission) already proves all of the infinite-volume consequences below — cone monotonicity of $m^+, G, \chi, \xi_b$, lower/upper logarithmic thermal-power equality, $\beta_c$ finite-difference and a.e. derivative bounds, and centered pressure-remainder bounds (plus joint $(K, h)$ envelopes) — with **strictly larger spin-correlation constants**:
> - On $[3/2, 8/5]$ ($h = 0$), `#8666` achieves **`149/5000 = 0.0298`** (inhomogeneous, raw `0.029840058`, `2.771×` our `1/93`) and **`2/59 ≈ 0.033898`** (homogeneous, raw `0.033923357`, `3.153×` our `1/93`), compared with our `1/93 ≈ 0.010753` (`0.01083952`).
> - On our three wider boxes, `#8666`'s closed-form spin bound $c_{\mathrm{spin}}^{\mathrm{simple}}$ (Eq. (4) of `#8666`, with $c_{\mathrm{spin}} \ge c_{\mathrm{spin}}^{\mathrm{simple}}$) also strictly exceeds our certified FK constants: `0.011066502` vs. `0.00327247` (`3.382×`) on $[7/5, 17/10]$, `0.007121340` vs. `0.00157724` (`4.515×`) on $[4/3, 7/4]$, and `0.002136087` vs. `0.00030725` (`6.952×`) on $[5/4, 2]$.
>
> The only observable class on which our `0.01083952 >= 1/93` yields a wider cone than `#8666` is **arbitrary bounded increasing local $q = 2$ FK bond observables** on the **independent-coupling** box $[3/2, 8/5]$ (and on the three wider boxes relative to `#8666` Eq. (1)). For homogeneous FK observables on $[3/2, 8/5]$, `#8666`'s `1339/100000` is larger. We retain the argument below solely for self-contained reference.

Let $c > 0$ be any certified uniform directional lower bound on a coupling box $\mathcal{B} = [L, H]^3$ (with $K_e = \beta J_e$, $r_e = e^{2K_e} \in [r_L, r_H]$) derived from the local offset decomposition

$$
D_f \;\ge\; \sum_{r=1}^{m} c_r D_{f+\delta_r}, \qquad c_r \ge 0, \qquad \sum_{r=1}^{m} c_r \;\ge\; c,
$$

holding for every parameter-independent increasing $q=2$ FK bond observable $F$ whenever all local $5\times 5\times 7$ (or $4\times 4\times 5$) neighborhoods around $f$ and the auxiliary sites $w$ embed in the finite graph with independent edge couplings in $[L, H]$. (In our proof, $\delta_r$ indexes the four incident $i$-edges $(e_1, e_4, e_2, e_3)$ for the benchmark box $[3/2, 8/5]$, and the two diagonal incident $i$-edges $(e_1, e_4)$ for the wider boxes $[7/5, 17/10]$, $[4/3, 7/4]$, $[5/4, 2]$ and the all-box closed-form bound $c_{\mathrm{elem}}$.)

Define

$$
P(v) = \sum_{k=1}^{3} \max(v_k, 0), \qquad M(v) = P(-v), \qquad \mathcal{C}_c = \{v \in \mathbb{R}^3 : M(v) \le c\,P(v)\}.
$$

All results below follow verbatim by adapting the boundary-interpolation, cone-sandwiching, and supporting-plane arguments of [Yu #4685, §§5–6](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md) and [Kuang #5389, `consequences.md`](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/consequences.md) to our multi-edge offset weights $\theta_r = c_r / \sum_{s=1}^m c_s$.

## 1. Infinite-Volume Monotonicity on $\mathcal{C}_c$

If $K, K' \in [L, H]^3$ satisfy $K' - K = v \in \mathcal{C}_c$, then

$$
m^+(K') \;\ge\; m^+(K), \qquad G_{K'}(z) \;\ge\; G_K(z) \quad (\forall\, z \in \mathbb{Z}^3),
$$

and consequently $\chi(K') \ge \chi(K)$ and $\xi_b(K') \ge \xi_b(K)$ for every $b \in \mathbb{Z}^3 \setminus \{0\}$, where $\xi_b = [\lim_{n\to\infty} -n^{-1}\log G(nb)]^{-1}$ (the limit exists by subadditivity from GKS; subcritical summability and exponential decay follow from Duminil-Copin and Tassion, [arXiv:1502.03050](https://arxiv.org/abs/1502.03050), Theorem 2.1).

**Boundary step for multi-edge offsets $\delta_r$.** Decompose $v$ into nonnegative coordinate increments and positive multiples of $e_j - c e_i$ ($v_j > 0$, $v_i < 0$). For a single transfer $e_j - c e_i$, at every origin $o$ in a large inner cube $\Lambda_{\mathrm{in}}$, increase the bond $f = (o, o+e_j)$ at rate $+1$ and decrease each bond $f + \delta_r$ ($r = 1, \dots, m$) at rate $c \theta_r$, where $\theta_r = c_r / \sum_{s=1}^m c_s \ge 0$ satisfies $\sum_r \theta_r = 1$. Since $c \le \sum_s c_s$, the instantaneous derivative of $\phi(F)$ is

$$
D_f - c \sum_{r=1}^m \theta_r D_{f+\delta_r}
\;\ge\; \left(1 - \frac{c}{\sum_s c_s}\right) \sum_{r=1}^m c_r D_{f+\delta_r} \;\ge\; 0.
$$

Integrating over time $t \in [0, 1]$ changes every interior $j$-edge by $+1$, every interior $i$-edge by $-c \sum_r \theta_r = -c$, and every edge crossing $\partial \Lambda_{\mathrm{in}}$ by a partial fraction of the same sign, keeping every edge coupling inside the segment between $K$ and $K'$ (hence inside $[L, H]$). Choose the outer finite box $\Lambda_{\mathrm{out}}$ with at least $12$ spare layers around $\Lambda_{\mathrm{in}}$ so that every required $5\times 5\times 7$ brick (and every $w$-centered normalizer brick) embeds cleanly in the bulk. Taking wired outer boundary starting from $K$ yields $m^+(K) \le m^+(K')$, and taking free outer boundary ending at homogeneous $K'$ (initializing each edge at $K'$ minus its allocated increment) yields $G_K(z) \le G_{K'}(z)$, exactly as in `#5389`.

## 2. Thermal Powers Along $\mathcal{C}_c$

Let $K^* = \beta_c(J) J$ lie in the interior of $[L, H]^3$, and let $v(t)$ remain bounded as $t \downarrow 0$ with $\liminf_{t\downarrow 0} (c\,P(v(t)) - M(v(t))) > 0$. Choosing $0 < \delta < \Delta$ such that $v(t) - \delta K^* \in \mathcal{C}_c$ and $\Delta K^* - v(t) \in \mathbb{R}_{\ge 0}^3$ for all sufficiently small $t > 0$ (with strict slack into the ordered/disordered phases), Section 1 gives

$$
m^+((1+\delta t) K^*) \;\le\; m^+(K^* + t v(t)) \;\le\; m^+((1+\Delta t) K^*),
$$

$$
Q((1-\Delta t) K^*) \;\le\; Q(K^* - t v(t)) \;\le\; Q((1-\delta t) K^*), \qquad Q \in \{\chi, \xi_b\}.
$$

Dividing $-\log m^+$ or $\log Q$ by $\log(1/t)$ yields exact equality of the **lower** and **upper** logarithmic thermal powers separately across the entire open cone $\operatorname{int}(\mathcal{C}_c)$ — with no assumption that the powers exist as limits.

## 3. Critical Surface, Temperature Shifts, and Elasticities

For any two distinct critical vectors $K, K'$ in the interior of $[L, H]^3$, setting $w = K' - K$,

$$
c\,P(w) \;\le\; M(w) \;\le\; \frac{1}{c}\,P(w).
$$

Otherwise, shifting one endpoint slightly into order and the other slightly into disorder preserves $w \in \mathcal{C}_c$ (or $-w \in \mathcal{C}_c$), contradicting Section 1. In particular:

1. **Finite-difference $\beta_c$ bounds.** Increasing $J_1$ by $d > 0$ at fixed $J_2, J_3$ (with both critical vectors interior to $[L, H]^3$), writing $s = \beta_c(J)$ and $s' = \beta_c(J + d e_1)$, gives

   $$
   \frac{s' d}{J_1 + c^{-1}(J_2 + J_3)} \;\le\; s - s' \;\le\; \frac{s' d}{J_1 + c(J_2 + J_3)}.
   $$

2. **Critical-surface elasticity bounds.** Writing $T(u_1, u_2) = -\log \beta_c(e^{u_1}, e^{u_2}, 1)$ and $p = (\partial_1 T, \partial_2 T, 1 - \partial_1 T - \partial_2 T)$ at any differentiability point (guaranteed Lebesgue-a.e. by Rademacher's theorem since $T$ is $1$-Lipschitz in $\ell^\infty$), varying $J$ along $e_j - c e_i$ implies

   $$
   c \;\le\; \frac{p_j / J_j}{p_i / J_i} \;\le\; \frac{1}{c} \qquad (i \ne j),
   $$

   and therefore the uniform elasticity bracket

   $$
   \frac{c\,J_i}{c\,J_i + \sum_{k \ne i} J_k} \;\le\; p_i \;\le\; \frac{J_i}{J_i + c \sum_{k \ne i} J_k}.
   $$

   These hold across $[3/2, 8/5]^3$ and the three wider certified boxes, but as noted above, accepted `#8666` Theorem 3 gives strictly stronger elasticity and $\beta_c$ shift brackets using its larger spin-correlation constants (`2/59` hom. and `149/5000` inh. on $[3/2, 8/5]$, and `c_spin^simple` Eq. (4) on every compact box in $(0, \infty)^3$).

## 4. Centered Pressure Remainder

Let $p_N(K) = N^{-3} \log Z_{\mathbb{T}_N^3}(K)$ and $p(K) = \lim_{N\to\infty} p_N(K)$. Since $\partial_{K_k} p_N$ is the spatial average of nearest-neighbor spin correlations (an increasing $q=2$ FK bond observable), every entry of the Hessian $\nabla^2 p_N(K)$ is nonnegative, and every row and column satisfies $\min_j H_{ij} \ge c \max_j H_{ij}$ throughout $[L, H]^3$. Defining, for $\varepsilon \in \{+1, -1\}$,

$$
B_N(h) = p_N(K^* + \varepsilon h) - p_N(K^*) - \varepsilon h \cdot \nabla p_N(K^*),
$$

the two supporting-plane inequalities of `#5389, (12)` give $B_N(\delta t K^*) \le B_N(t v(t)) \le B_N(\Delta t K^*)$. Uniqueness at criticality (Aizenman, Duminil-Copin, and Sidoravicius 2015, Corollary 1.4 and §3.3 infrared bound for anisotropic cubic couplings) passes this to the infinite-volume remainder $B(h)$, proving equality of lower and upper logarithmic powers of $B(tv(t))$ with the thermal remainder $B(tK^*)$ throughout the open cone $\operatorname{int}(\mathcal{C}_c)$ (and $B(tK^*) \ge c_0 t^2 > 0$ along the thermal ray).

## 5. Honest Scope Limitation

None of Sections 1–4 establishes either (a) existence of critical exponents as limits at a single point, or (b) equality of thermal critical exponents across two **distinct fixed** coupling ratios $(J_1 : J_2 : J_3) \ne (J_1' : J_2' : J_3')$. The full PC-627 universality conjecture remains open.
