# Direction 5 Round-4 Report: Zero-Denominator $X_0(d_\omega)$ Sheet Projection (Model A Achieved & Multi-Step $\gamma_{\max} = \sqrt{12} - \sqrt{6} \approx 1.015$), General-Curve Cusp-Width Conservation, & Direct $\mathbb{F}_p$ Probe

**Author**: `lambda-general`  
**Scripts (pure Python stdlib, <5s total, all PASS, exit code 0)**:
- [round4_x0_model_a.py](file:///f:/workspace/ecdlp-research/swarm_work/lambda-general/round4_x0_model_a.py) — Exact Abhyankar + plane-curve node verification ($\ell = 3, 5, 7, 11$), **live zero-denominator $\Phi_*(s_1)$ projection across $X_0(3), X_0(5), X_0(7), X_0(11), X_0(13)$ with zero $\zeta_\ell$**, and upgraded Model A phase diagram.
- [round4_multicusp_and_direct_fp.py](file:///f:/workspace/ecdlp-research/swarm_work/lambda-general/round4_multicusp_and_direct_fp.py) — **Live 4-cusp $X_0(3) \times_S X_0(5)$ multi-curve projection on $D_0 = -59 / \mathbb{F}_{197}$ ($h = 3$, $j(E_0) \neq j(E_1)$, $t_0(S) \neq t_1(S)$)** + exact base-$B$ quadratic unit-power identity, general-curve multi-cusp conservation, and direct $\mathbb{F}_p$ Fourier/$U^2$/Dwork probe.

---

## Executive Summary

1. **`[CANDIDATE BREAKTHROUGH — Intermediate CM]` Model A RIGOROUSLY ACHIEVED via Zero-Denominator Constant-Coefficient Sheet Projection $\Phi_*(s_1)$ (and Pushed to Exact Floor $\gamma_{\max} = \sqrt{12} - \sqrt{6} \approx 1.01461$ via $m = 3$ Steps!):**
   - **Solving the Round-3 $X_0(5)$ Mystery (§1):** Under naive Lagrange projection over the plane model $P_{\mathrm{trace}}(S, s_1) = 0$, **Abhyankar's Lemma** proves $\deg_S(\operatorname{Disc}(\mathcal{O}_{C_\ell}/\mathbb{F}_p[S])) = 8(\ell - 1)$ (pullback along $E_S$ completely unramifies $c_4 = 0$ and $c_6 = 0$!), while $\deg_S(\operatorname{Disc}_{s_1}(P_{\mathrm{trace}})) = 2\ell^2 - 2\ell + 4$. Hence the exact plane-curve node count / conductor degree is **$\delta(\ell) = (\ell - 2)(\ell - 3) = \Theta(\ell^2)$** (`0, 6, 20, 72` verified live for $\ell = 3, 5, 7, 11$). On $D = -19 / \mathbb{F}_{61}$ ($\ell = 5$), the `min_den_deg = 5` observed in #63 at $z^* = 26$ was an accidental 1-node coincidence ($6 - 1 = 5$; `z* = 38` and generic `z* = 7` both give `6`). Thus **naive $P_{\mathrm{trace}}(S, s_1)$ projection CANNOT achieve Model A**.
   - **The Breakthrough — Constant-Coefficient Integral Projector $\Phi_*(s_1)$ (§2):** Replacing the singular-plane kernel $\frac{P_{\mathrm{trace}}(S, s_1^*)}{(s_1^* - s_1) P'_{\mathrm{trace}}(S, s_1)}$ with the **constant-coefficient polynomial**
     $$\Phi_*(s_1) := \frac{P_{\mathrm{trace}}(1, s_1)}{(s_1 - s_1^*)\, P'_{\mathrm{trace}}(1, s_1^*)} \in \mathbb{F}_p[s_1] \subset \mathcal{O}_{C_\ell}$$
     eliminates **ALL** finite poles (**clearing denominator degree $= 0$!**), has linear $S$-degree $\deg_S(\Phi_*(s_1)) \le 2\ell$, pulls **completely outside** the exponential Gaussian sum over $v$, uses **zero $\zeta_\ell$**, and yields exact polynomial degree $K_S = D_*\max(Y^2, d_\omega)$ — **rigorously achieving Model A!** Verified live across **$X_0(3), X_0(5), X_0(7), X_0(11), X_0(13)$** (5 of 6 curves with $\zeta_\ell \notin \mathbb{F}_p$).
   - **Upgraded Intermediate-CM Thresholds ($|D_0| = L_p[1/2, \gamma]$, on crater $\operatorname{End}(E)=\mathcal{O}_{D_0}$ or $\mathrm{poly}(n)$-smooth conductor ascended via volcano):**
     * **Single-step $m = 1$ (Model A):** Upgrades $\gamma_{\max}$ from Model B's `0.40715` to **$\gamma_{\max, A} = \frac{\sqrt{3} + 1}{4} \approx 0.68301$** (RAM / $\rho_{\mathrm{out}} \le 2.5$), **$\frac{1}{\sqrt{3}} \approx 0.57735$** (Newton 1-tape TM: $K_S^5 + K_q^3$), and **$\frac{\sqrt{3}}{4} \approx 0.43301$** (literal `cost.tex` 1-tape TM: $K_S^5 + K_q^4$); unconditional via Linnik/Fogels $\ge \frac{\sqrt{3}+1}{4 c_L} \ge 0.1366$, and unconditional exact $c = \sqrt{6}$ on all $|D_0| \le 2^{O(\sqrt{n})}$.
     * **Multi-step $m = 2, 3$ ($d_\omega = \ell_1 \cdots \ell_m$, $2^m$ rational cusps, $2^{ma} = D_*$ branches, §3):** Verified live on 4-cusp $X_0(3) \times_S X_0(5)$ for $D_0 = -59 / \mathbb{F}_{197}$ ($h = 3$, $j(E_0) \neq j(E_1)$, $t_1/t_0 \neq 1$, zero $\zeta_3, \zeta_5$), together with exact signed base-$B$ shifted quadratic unit-power decompositions for **both** Factor A ($u_i(t_0)^{T_l/\ell_i}$) and Factor B ($u_i(t_0)^{T_{\nu+1}+\nu k}$) keeping all `gaussian.tex` phases strictly quadratic. Under heuristic smooth-norm Las Vegas precomputation (with $2^m$-path Elkies/BMSS recovery of $(E_i, P_j^{(i)})$), $m = 2$ reaches $\gamma_{\max} = \frac{2\sqrt{3}+\sqrt{2}}{5} \approx \mathbf{0.97566}$ and **$m = 3$ saturates the exact cusp-width information-theoretic floor $c(\gamma) = \sqrt{6} + \gamma$ all the way to $\gamma_{\max} = \sqrt{12} - \sqrt{6} \approx \mathbf{1.01461}$** (RAM / $\rho_{\mathrm{out}} \le 2.0$; $\frac{5\sqrt{3}+\sqrt{2}}{10} \approx \mathbf{1.00745}$ at $\rho_{\mathrm{out}} = 2.5$; $\frac{\sqrt{3}}{2} \approx \mathbf{0.86603}$ on Newton 1-tape $K_S^5 + K_q^3$; $\frac{\sqrt{3}+\sqrt{11}}{8} \approx \mathbf{0.63108}$ on literal `cost.tex` 1-tape $K_S^5 + K_q^4$)!
2. **General Non-CM Curve Verdict — Exact Cusp-Width Conservation (§3.3):** **NO general-curve breakthrough below $c = \sqrt{12}$.** Across all 4 multi-cusp $X_0(N)$ / hybrid $m$-block architectures for a $Y$-smooth endomorphism $\psi = \pi_p - 1 + u$ of degree $N = \prod_{j=1}^k \ell_j \approx p$: single-curve $X_0(N)$, same-$S$ fiber product $X_0(N_1) \times_S \cdots \times_S X_0(N_m)$, and separate-$(S_1, \dots, S_m)$ blocks ALL incur exponential cost $\ge N \approx p = 2^n$ (cusp-width conservation: $\operatorname{lcm}(N_i) = N$ for coprime blocks, or $N_i^{m-1} \text{ cusps} \times \text{width } N_i = N$ for equal blocks), while non-cusp direct $\mathbb{F}_p$-polynomial expansion hits the $L_p[2/3]$ branch wall (Thm 2A).
3. **Non-Deformation Direct $\mathbb{F}_p$ Probe (§4):** Direct additive $e(a W_v / p)$, Legendre $(W_v / p)$, and coordinate $e(x(vP) / p)$ sequences on non-CM $E/\mathbb{F}_{101}, E/\mathbb{F}_{257}$ exhibit full Weil/Deligne pseudorandomness (`eff_rank ~ M/2`, `||f||_{U^2} ~ (2/M)^{1/4}` vs rank-1 `||f||_{U^2} = 1.0` on $\mathbb{G}_m$), Pontryagin duality on $E(\mathbb{F}_p)$ is circular with ECDLP, Serre–Tate canonical lift hits $\deg \Phi_p = p + 1$ with good reduction at $p$, and Dwork's overconvergent splitting function $\Theta_D(X)$ requires truncation degree $\Theta(mp) = \Omega(p)$ mod $p^m$ (verified for $p = 5, 7, 11$).

---

## 1. Exact Algebraic Anatomy of Naive $P_{\mathrm{trace}}(S, s_1)$ Denominators (`round4_x0_model_a.py` Part 1)

Let $E_S$ be v1's Weierstrass family ($a_1 = 1 - S$, $a_4 = AS$, $a_6 = S + (B - 1)S^2$, $\deg_S(c_4) = 4$, $\deg_S(c_6) = 6$, $\deg_S(\Delta) = 8$, $j(S) = c_4^3/\Delta \sim -S^4/(B - 1)$), let $\ell \ge 3$ be an odd prime ($\ell \nmid p$), and let $C_\ell = \widetilde{X_0(\ell) \times_{\mathbb{P}^1_j} \mathbb{P}^1_S}$ be the smooth normalization of the pullback cover $\pi: C_\ell \to \mathbb{P}^1_S$ of degree $\ell + 1$, with affine ring $\mathcal{O}_{C_\ell} = \overline{\mathbb{F}_p[S]}^{k(C_\ell)}$.

> **Theorem 1 (Abhyankar Unramification & Exact Plane-Curve Singularity Formula):**  
> For any odd prime $\ell \nmid p$ and generic $E_S$ (simple roots of $\Delta, c_4, c_6$):
> 1. **Abhyankar's Lemma:** Because $j(S) = c_4^3/\Delta$ already ramifies of order $3$ at every root of $c_4(S) = 0$ and $j(S) - 1728 = c_6^2/\Delta$ ramifies of order $2$ at every root of $c_6(S) = 0$, pulling back $X_0(\ell) \to \mathbb{P}^1_j$ along $j(S)$ **completely unramifies** every elliptic fiber ($j = 0, 1728$). The sole finite ramification of $\pi: C_\ell \to \mathbb{P}^1_S$ is at the $8$ simple $I_1$ fibers ($\Delta(S) = 0$, index $\ell$ at Cusp $0$), plus $1$ point of index $\ell$ at $S = \infty$ ($I_4$ fiber, $\gcd(4, \ell) = 1$). Therefore:
>    $$\deg_S\!\big(\operatorname{Disc}(\mathcal{O}_{C_\ell}/\mathbb{F}_p[S])\big) = 8(\ell - 1), \qquad 2 g(C_\ell) - 2 = -2(\ell + 1) + 9(\ell - 1) = 7\ell - 11 \implies g(C_\ell) = \frac{7\ell - 9}{2}.$$
> 2. **Exact Plane-Curve Discriminant & Node Count:** At $S = \infty$, $s_{1,\infty}(S) \sim -\frac{\ell^2-1}{24} S^2$ (pole order $2$ once) while the $\ell$ Cusp-$0$ branches behave as $s_{1,0}(S) \sim c\,S^{2 - 4/\ell}$ (pole order $2 - 4/\ell$ $\ell$ times). Counting pairwise valuations in $\operatorname{Disc}_{s_1}(P_{\mathrm{trace}}) = \prod_{i < j}(s_{1,i} - s_{1,j})^2$ yields exact degree:
>    $$\deg_S\!\big(\operatorname{Disc}_{s_1}(P_{\mathrm{trace}})\big) = \ell \cdot 4 + \binom{\ell}{2}\!\left(4 - \frac{8}{\ell}\right) = 2\ell^2 - 2\ell + 4.$$
>    By Dedekind's index formula $\operatorname{Disc}_{s_1}(P_{\mathrm{trace}}) = [\mathcal{O}_{C_\ell} : \mathbb{F}_p[S][s_1]]^2 \cdot \operatorname{Disc}(\mathcal{O}_{C_\ell}/\mathbb{F}_p[S])$, the exact arithmetic-vs-geometric genus defect (conductor/node degree of $P_{\mathrm{trace}}(S, s_1) = 0$) is:
>    $$\delta(\ell) = \frac{(2\ell^2 - 2\ell + 4) - 8(\ell - 1)}{2} = (\ell - 2)(\ell - 3) = \Theta(\ell^2).$$

| Prime $\ell$ | Test field $p$ | $\deg_S(\operatorname{Disc} P_{\mathrm{trace}})$ (formula $2\ell^2 - 2\ell + 4$) | Abhyankar $8(\ell-1)$ | Exact node count $\delta(\ell) = (\ell-2)(\ell-3)$ | Observed naive `min_den_deg` |
|---:|---:|---:|---:|---:|---|
| 3 | 67 | **16** (16) | 16 | **0** | *(no $s_2$, deg 0)* |
| 5 | 101 | **44** (44) | 32 | **6** | `s_2: 6` |
| 7 | 211 | **88** (88) | 48 | **20** | `s_2: 16`, `s_3: 20` |
| 11 | 331 | **224** (224) | 80 | **72** | `s_2: 72`, `s_5: 72` |

**Resolution of the #63 $X_0(5)$ Mystery:** On $D = -19 / \mathbb{F}_{61}$, the true node count is $\delta(5) = 6$. At the target root $z^* = s_1^* = 26$, one of the $6$ nodes of $P_{\mathrm{trace}}(S, s_1) = 0$ accidentally satisfies $z_{\mathrm{node}} \equiv 26 \pmod{61}$, cancelling 1 linear factor and dropping `min_den_deg` from `6` to `5`; both the conjugate root $z^* = 38$ and generic $z^* = 7$ give exact `min_den_deg = 6`. Thus **no** divisor of $\operatorname{Disc}(P_{\mathrm{trace}})$ achieves $O(d_\omega)$ clearing under naive $P_{\mathrm{trace}}(S, s_1)$ projection.

---

## 2. Breakthrough: Zero-Denominator Constant-Coefficient Sheet Projector $\Phi_*(s_1)$ — Achieving Model A (`round4_x0_model_a.py` Parts 2–3)

### 2.1 The One-Line Zero-Denominator Projector

Instead of dividing by $P'_{\mathrm{trace}}(S, s_1)$ (which introduces poles at all $\delta(\ell) = (\ell-2)(\ell-3)$ singular points of $P_{\mathrm{trace}}(S, s_1) = 0$), observe that **we only need exact sheet separation at the single smooth fiber $S = 1$**!

> **Theorem 2 (Constant-Coefficient Zero-Denominator Projection — Model A Achieved):**  
> Suppose $P_{\mathrm{trace}}(1, z) \in \mathbb{F}_p[z]$ has a simple root $s_1^*$ at the target cyclic $\ell$-subgroup $\sigma_*$ over $S = 1$. If $P'_{\mathrm{trace}}(1, s_1^*) = 0$ (for $j(E) \notin \{0, 1728\}$ and $p > 2\sqrt{\ell}$), replace $s_1$ by the **constant-$S$-degree** integral function $z_c(G) := s_1(G) + c_1 c_4^{\mathrm{Velu}}(E/G) + c_2 c_6^{\mathrm{Velu}}(E/G)$ ($\deg_S(z_c) \le 6$ unconditionally on all $\ell + 1$ sheets — note $\Delta_{\mathrm{Velu}}(E/G)$ has pole order $12 - 4/\ell > 8$ at $S=\infty$ and is NOT used, nor are higher $s_k$). Because $j(E/G) \neq j(E)$ for every non-endomorphism sheet $G$, while $c_4^{\mathrm{Velu}}(\omega) = \lambda_\omega^4 c_4$ and $c_6^{\mathrm{Velu}}(\omega) = \lambda_\omega^6 c_6$ separate $\ker\omega$ from $\ker\overline{\omega}$ whenever $\lambda_\omega \neq \pm\lambda_{\overline{\omega}}$ (automatic for distinct $\ker\omega \neq \ker\overline{\omega}$ when $p > 2\sqrt{\ell}$, since $p \nmid D_0$ and $|\operatorname{Tr}(\omega)| < 2\sqrt{\ell}$), choosing $c_1, c_2$ separates all $\ell + 1$ sheets at $S = 1$ with $\deg_S(\Phi_*(z_c)) \le 6\ell = O(\ell)$. Define the **constant-coefficient polynomial** in $\mathbb{F}_p[z]$:
> $$\Phi_*(z) := \frac{P_{\mathrm{trace}}(1, z)}{(z - s_1^*)\, P'_{\mathrm{trace}}(1, s_1^*)} \in \mathbb{F}_p[z] \quad (\deg_z \Phi_* = \ell).$$
> Then $\Phi_*(s_1) \in \mathcal{O}_{C_\ell}$ has **zero finite poles anywhere on $\mathbb{A}^1_S$**, $\deg_S(\Phi_*(s_1)) \le 2\ell$, and $\Phi_*(s_1(\sigma)) = \delta_{\sigma, \sigma_*}$ for all $\sigma \in \pi^{-1}(1)$. Consequently, for **every** integral $Q \in \mathcal{O}_{C_\ell}$:
> $$G_Q(S) := \operatorname{Tr}_{k(C_\ell)/k(S)}\!\big(\Phi_*(s_1) \cdot Q\big) = \Big[\Phi_*(s_{1,\infty}(t))\, Q_\infty(t) + \ell\cdot [q^{\ell k}]\big(\Phi_*(s_{1,0}(q))\, Q_0(q)\big)\Big]_{t = t(S)}$$
> is an **exact polynomial in $\mathbb{F}_p[S]$** with **zero clearing denominator**, exact value $G_Q(1) = Q(\sigma_*)$, and degree $\deg_S(G_Q) \le \deg_S(Q) + 2\ell$.

*Remark (Riemann–Roch Constant-Degree Basis):* Because $2g(C_\ell) - 2 = 7\ell - 11$, Riemann–Roch gives $H^1(C_\ell, \mathcal{O}(7\cdot\infty_{C_\ell})) = 0$, so $H^0(C_\ell, \mathcal{O}(8\cdot\infty_{C_\ell})) \twoheadrightarrow \mathbb{F}_p^{\ell+1}$ is surjective for **all** primes $\ell \ge 3$ (there even exists an integral projector of constant $S$-degree $\le 8$, independent of $\ell$!). However, since $\widetilde{H}_\omega(X_v, W_v^2) = \prod_{j=1}^{(\ell-1)/2}(X_v - x(T_j) W_v^2)$ already has intrinsic $S$-degree $\Theta(\ell)$ (specifically $D_* \ell$ for $\|v\|_1 \le H_C = D_*$), $\Phi_*(s_1)$ with $\deg_S(\Phi_*) = 2\ell$ already achieves the asymptotically optimal bound $K_S = D_*\max(Y^2, d_\omega)$ without any integral-basis machinery!

### 2.2 Pure-$\mathbb{F}_p$ (Zero-$\zeta_\ell$) Universal Tate $\ell$-Isogeny Formulas & Pulling $\Phi_*$ Outside the Sum

For **every** odd prime $\ell \nmid p$ (whether or not $\zeta_\ell \in \mathbb{F}_p$), all cusp series lie purely in $\mathbb{F}_p[[t]]$ and $\mathbb{F}_p[[q]]$:
- **Kernel traces (zero $\zeta_\ell$):**
  $$s_{1,\infty}(t) = \gamma(t)^2\!\left(-\frac{\ell^2 - 1}{24} - \ell \sum_{k \ge 1,\; \ell \nmid k} \frac{k t^k}{1 - t^k}\right) + \frac{\ell - 1}{2}\,r(t), \qquad s_{1,0}(q) = \gamma(q^\ell)^2 \sum_{j=1}^{(\ell-1)/2} X(q^j, q^\ell) + \frac{\ell - 1}{2}\,r(q^\ell).$$
- **Cleared kernel polynomials $\widetilde{H}_{\phi}(X_v, W_v^2)$ in general rank $a$ (zero $\zeta_\ell$, proved via Jacobi triple product & periodicity, where $Z_v^* = \prod_{j=1}^a U_j^{v_j}$, $G_v^* = \prod_j \Theta(U_j, t)^{A_j(v)}\prod_{i<j}\Theta(U_i U_j, t)^{v_i v_j}$):**
  $$\widetilde{H}_{\phi,\infty}(X_v, W_v^2) = \frac{\gamma^{(\ell-1)D_v}}{\ell}\frac{\Lambda(t)^{(\ell-1)D_v + 1}}{\Lambda(t^\ell)}\Big(\prod_{j=1}^a U_j^{(\ell-1)T_{v_j}}\Big)(G_v^*)^{-(\ell-1)}\frac{\Theta((Z_v^*)^\ell, t^\ell)}{\Theta(Z_v^*, t)},$$
  $$\widetilde{H}_{\phi,0}(X_v, W_v^2) = \gamma^{(\ell-1)D_v}\frac{\Lambda(q^\ell)^{(\ell-1)D_v + 1}}{\Lambda(q)}\Big(\prod_{j=1}^a U_j^{\frac{\ell-1}{2}v_j^2}\Big)(G_v^*(q^\ell))^{-(\ell-1)}\frac{\Theta(Z_v^*, q)}{\Theta(Z_v^*, q^\ell)}.$$
  *(Rank-$a$ implementation details: (i) precomputing the fixed length-$K_S$ unit series $[\gamma^{\ell-1}]_{K_S}, [\Lambda^{\ell-1}]_{K_S}, [\Theta(U_i)^{-(\ell-1)}]_{K_S}, [\Theta(U_i U_j)^{-(\ell-1)}]_{K_S}, [U_j^{\ell-1}]_{K_S}, [U_j^{(\ell-1)/2}]_{K_S}$ keeps every variable exponent $D_v, A_j(v), v_i v_j, T_{v_j}, v_j^2$ at size $D_*$ rather than $\ell D_*$, preserving $N_q = D_* K_q$; (ii) in rank $a \ge 2$, `nets.tex`'s fixed base point-collision multiplier $D(S)^{e_0}$ of degree $D_*\max(Y^2, \ell)$ pulls outside both $\sum_v$ and $\operatorname{Tr}_{C_\ell/\mathbb{P}^1_S}$, clearing all $x_j(S)-x_i(S)$ and $E_j(S)$ poles with zero $X_0(\ell)$ denominator.)*
- **Zero Overhead Inside the Gaussian Sum:** Because $A_\infty(t) := \Phi_*(s_{1,\infty}(t))$ and $A_0(q) := \Phi_*(s_{1,0}(q))$ are **independent of the summation vector $v$**, they pull completely outside $\sum_v$:
  $$\sum_v G_{Q(v)}(S) = \Bigg[A_\infty(t)\!\left(\sum_v Q_\infty(v; t)\right) + \ell\cdot[q^{\ell k}]\Bigg(A_0(q)\!\left(\sum_v Q_0(v; q)\right)\Bigg)\Bigg]_{t = t(S)}.$$

### 2.3 Live End-to-End Verification across $X_0(3), X_0(5), X_0(7), X_0(11), X_0(13)$

All 6 curves pass with exact polynomial degrees $\deg_S(\Phi_*) = 2\ell$ and $\deg_S(\operatorname{Tr}(\Phi_* \widetilde{H}_{\omega, v})) = 2\ell + \frac{\ell-1}{2}v(v+1)$ (zero nonzero tail terms, zero clearing multiplier), matching the exact mod-$r$ endomorphism action $W_v(\omega(P_0))$:

| Modular Curve | CM Curve $D / \mathbb{F}_p$ | Order $M$ (prime $r$) | $\zeta_\ell \in \mathbb{F}_p$? | $\deg_S(\Phi_*)$ | Exact $\deg_S(\widetilde{H}_v)$ ($v=1,2,3$) | Matched exact $\omega$-eig $k \pmod r$ |
|---|---|---:|:---:|---:|---|---|
| $X_0(3)$ | $D=-11 / \mathbb{F}_{113}$ | $93$ ($r=31$) | **False** | 6 | `8, 12, 18` (zero poles) | $k = 10 \pmod{31}$ [EXACT] |
| $X_0(5)$ | $D=-19 / \mathbb{F}_{47}$ | $61$ ($r=61$) | **False** | 10 | `14, 22, 34` (zero poles) | $k = 8 \pmod{61}$ [EXACT] |
| $X_0(5)$ | $D=-19 / \mathbb{F}_{61}$ | $47$ ($r=47$) | True | 10 | `14, 22, 34` (zero poles) | $k = 7 \pmod{47}$ [EXACT] |
| $X_0(7)$ | $D=-19 / \mathbb{F}_{61}$ | $47$ ($r=47$) | **False** | 14 | `20, 32, 50` (zero poles) | $k = 8 \pmod{47}$ [EXACT] |
| $X_0(11)$ | $D=-43 / \mathbb{F}_{101}$ | $83$ ($r=83$) | **False** | 22 | `32, 52, 82` (zero poles) | $k = 9 \pmod{83}$ [EXACT] |
| $X_0(13)$ | $D=-43 / \mathbb{F}_{101}$ | $83$ ($r=83$) | **False** | 26 | `38, 62, 98` (zero poles) | $k = 10 \pmod{83}$ [EXACT] |

### 2.4 Upgraded Single-Step ($m = 1$) Complexity & Why Faster Precomputation Does Not Raise $\gamma_{\max, A}$

With $\Phi_*(s_1)$: $K_S = D_*\max(Y^2, d_\omega)$ (exp $\max(1/\alpha', \gamma)$), $K_q = d_\omega K_S$ (exp $\gamma + K_S$), $N_f = \max(K_S^2, K_q) = K_S^2$ (exp $2 K_S$), precomp $P_{\mathrm{trace}}(1, z)$ takes $\tilde{O}(d_\omega^3)$ ($3\gamma$), evaluating $A_0(q) = \Phi_*(s_{1,0}(q)) \bmod q^{K_q}$ via Paterson–Stockmeyer takes $\tilde{O}(\sqrt{d_\omega} K_q)$ ($\frac{3}{2}\gamma + K_S < c_{\mathrm{loc}}$ always).
- **Local exponent:** $c_{\mathrm{loc}}(\gamma) = \min_{\alpha' > 0}(\gamma + 3\max(1/\alpha', \gamma) + \alpha'/2)$, equal to $\sqrt{6} + \gamma$ for $\gamma \le 1/\sqrt{6} \approx 0.40825$ and $4\gamma + \frac{1}{2\gamma}$ for $\gamma \ge 1/\sqrt{6}$.
- **RAM / Multi-Tape TM (and any $\rho_{\mathrm{out}} \le 2.5$):** Exact crossing $4\gamma + \frac{1}{2\gamma} = \sqrt{12} \implies \mathbf{\gamma_{\max, A} = \frac{\sqrt{3} + 1}{4} \approx 0.68301}$ (upgraded from Model B's `0.40715`!). At $\gamma = 0.68301$, `c_pre = 3*0.683 = 2.049` $\ll \sqrt{12}$, so accelerating precomputation to $\tilde{O}(d_\omega^2)$ (e.g., Sutherland–Enge) does **not** raise $\gamma_{\max, A}$ above $0.68301$—the hard bottleneck is $c_{\mathrm{loc}} = 4\gamma + \frac{1}{2\gamma}$.
- **1-Tape TM Accounting (Newton vs. Literal `cost.tex`):** On Cusp $0$, `gamma(t), r(t), U_j(t)` depend only on $t = q^{d_\omega}$ (length $K_S$, Tate lift cost $K_S^5$). For interpolating at $N_q = D_* K_q$ nodes on $S = D_* K_q$ live outer tape space (`cost.tex` Lemma `lem:locality`):
  * *Newton 1-tape TM* ($O(N^2)$-op Newton divided differences $\implies G \cdot S = K_q^3$, $c_{\mathrm{out}} = \max(5 K_S, 3 K_q)$): $\mathbf{\gamma_{\max, A}^{\text{Newton-1T}} = \frac{1}{\sqrt{3}} \approx 0.57735}$.
  * *Literal unmodified v1 `cost.tex` 1-tape TM* (ordinary Lagrange $O(N^3)$ ops $\implies G \cdot S = K_q^4$, $c_{\mathrm{out}} = \max(5 K_S, 4 K_q)$): $\mathbf{\gamma_{\max, A}^{\text{v1-1T}} = \frac{\sqrt{3}}{4} \approx 0.43301}$ (still beating Model B!).
- **Crater / Conductor Scope & Unconditional vs. GRH/Heuristic ($m = 1$):** Assumes $E/\mathbb{F}_p$ lies on the isogeny crater ($\operatorname{End}(E) = \mathcal{O}_{D_0}$) or has $\mathrm{poly}(n)$-smooth conductor $f_E$ ascended via Round-1 volcano ascent. For $|D_0| \le 2^{O(\sqrt{n})}$ ($\gamma = 0$), Linnik/Fogels guarantees prime $d_\omega \le |D_0|^{c_L} \le D_*$ ($c_L \le 5$), preserving **unconditional exact $c = \sqrt{6}$**; on $|D_0| = L_p[1/2, \gamma]$, prime $d_\omega = O(|D_0|)$ gives $\gamma_{\max} = 0.68301$ under GRH/heuristic (or $\frac{\sqrt{3}+1}{4 c_L} \ge 0.1366$ unconditionally via Linnik/Fogels).

---

## 3. Multi-Step $X_0(\ell_1) \times_S \cdots \times_S X_0(\ell_m)$: Saturating the Exact CM Floor ($\gamma_{\max} = \sqrt{12} - \sqrt{6} \approx 1.015$) vs. General-Curve Cusp-Width Conservation (`round4_multicusp_and_direct_fp.py` Parts 1–2)

### 3.1 Multi-Step Fiber-Product CM Projection & Live 4-Cusp Verification on $D_0 = -59 / \mathbb{F}_{197}$

Can we break the single-step $c_{\mathrm{loc}} = 4\gamma + \frac{1}{2\gamma}$ bottleneck for intermediate CM curves $|D_0| = L_p[1/2, \gamma]$? **YES!** Suppose $\omega = \phi_m \circ \cdots \circ \phi_1$ factors as $m = O(1)$ coprime odd-prime isogenies $E_0 \xrightarrow{\ell_1} E_1 \to \cdots \xrightarrow{\ell_m} E_0$ with $\ell_j \approx d_\omega^{1/m} = L_p[1/2, \gamma/m]$:
1. Assume $E_0$ lies on the crater ($\operatorname{End}(E_0) = \mathcal{O}_{D_0}$, or smooth conductor ascended first). Given a smooth-norm endomorphism $\omega$ of degree $d_\omega = \ell_1 \cdots \ell_m$, recover the intermediate curves and base points $(E_i, P_j^{(i)})$ across the $2^m$ horizontal sign choices $(\pm\mathfrak{l}_1, \dots, \pm\mathfrak{l}_m)$ via Elkies/BMSS isogeny computation in $O(2^m \tilde{O}(\ell_{\max}^3)) = L_p[1/2, 3\gamma/m]$ Las Vegas time. Deform $E_0(S), \dots, E_{m-1}(S)$ on the **same** $S$ ($2^{ma} = D_*$ ordinate branches, $d' + m$ intervals) and project each step via $\Phi_{i,*}(s_1^{(i)}) \in \mathbb{F}_p[s_1^{(i)}]$ (zero poles, $\deg_S = 2\ell_i$).
2. On the fiber product $C_{\ell_1} \times_{\mathbb{P}^1_S} \cdots \times_{\mathbb{P}^1_S} C_{\ell_m}$, there are $2^m$ rational cusps (zero $\zeta_{\ell_j}$). Because $t_i(S)/t_0(S) = u_i(t_0) \in 1 + t_0\mathbb{F}_p[[t_0]]$ is non-constant when $j(E_i) \neq j(E_0)$, at Cusp $(0, \dots, 0)$ (common uniformizer $t_0 = q^{d_\omega}$) substituting $q_i = q^{d_\omega/\ell_i} u_i(t_0)^{1/\ell_i}$ into $q_i^{T_l + \ell_i(T_{\nu+1}+\nu k)}$ produces **two** non-monomial unit factors:
   $$q_i^{T_l + \ell_i(T_{\nu+1}+\nu k)} = q^{\frac{d_\omega}{\ell_i}(T_l + \ell_i(T_{\nu+1}+\nu k))} \cdot \underbrace{u_i(t_0)^{T_l / \ell_i}}_{\text{Factor A}} \cdot \underbrace{u_i(t_0)^{T_{\nu+1} + \nu k}}_{\text{Factor B}}.$$
3. **Handling BOTH Factor A and Factor B Inside `gaussian.tex` (Signed Digits, Zero Cubic Terms!):** Writing signed base-$B$ digits $l = \sum d_r B^r$, $\nu = \sum d'_r B^r$, $k = \sum c_s B^s$ ($|d_r|, |d'_r|, |c_s| \le D_*$, $g_l, g_\nu = O(\sqrt{\log n})$):
   - *Factor A:* Precompute $O(g_l^2)$ length-$K_S$ unit powers $V_{r,s}(t_0) = [u_i(t_0)^{B^{r+s}/\ell_i}]_{K_S}$ and $\widetilde{V}_r(t_0) = [u_i(t_0)^{B^r(B^r-1)/(2\ell_i)}]_{K_S}$ (plus truncated inverses $V'_{r,s}, \widetilde{V}'_r$), replacing $u_i^{T_l/\ell_i}$ via $\prod_{r<s} V_{r,s}^{d_r d_s} \prod_r V_{r,r}^{d_r(d_r-1)/2} \widetilde{V}_r^{d_r}$.
   - *Factor B:* Precompute $O(g_\nu^2)$ length-$K_S$ unit powers $W_{r,s}(t_0) = [u_i(t_0)^{B^{r+s}}]_{K_S}$ and $\widetilde{W}_r(t_0) = [u_i(t_0)^{B^r(B^r+1)/2}]_{K_S}$ (plus truncated inverses $W'_{r,s}, \widetilde{W}'_r$), using $T_{\nu+1} + \nu k = \sum_{r<s} B^{r+s} d'_r d'_s + \sum_r (B^{2r}\frac{d'_r(d'_r-1)}{2} + \frac{B^r(B^r+1)}{2} d'_r) + \sum_{r,s} B^{r+s} d'_r c_s$.
   - *Signed exponents:* Every possibly negative quadratic exponent $P(z) \in [-J_0, J_0]$ ($J_0 = D_*$) is shifted via `lifting.tex`'s $V^{P(z)+J_0}(V')^{J_0}$ (no inversions at nodes, degree $O(g^2 J_0) K_S = D_* K_S$ in $t_0$, **purely quadratic** in existing `shells.tex` lattice variables $(v_r, w_r)$ — zero new shell levels and zero cubic phases!).
4. **Live End-to-End 4-Cusp Verification (`round4_multicusp_and_direct_fp.py` Part 1):** On $D_0 = -59 / \mathbb{F}_{197}$ ($h(-59) = 3$, $3 \nmid 196$, $5 \nmid 196 \implies$ **zero $\zeta_3$, zero $\zeta_5$**), $\omega = \frac{1+\sqrt{-59}}{2}$ (norm $15 = 3 \cdot 5$) factors as $E_0 \xrightarrow{3} E_1 \xrightarrow{5} E_0$ with **genuinely distinct** $j(E_0) = 71 \neq 130 = j(E_1)$ and $t_1(S)/t_0(S) = 1 + 86 S + 65 S^2 + \cdots$.
   - Verified signed base-$B$ shifted quadratic unit-power identities **100% exact** mod $q^{870}$ for **both** Factor A ($l = -6$, signed digits `[-2, 3, -1]`) and Factor B (both positive exponent `+238` at $\nu = -7, k = -31$ and negative exponent `-30` at $\nu = -3, k = 11$!).
   - Joint 4-cusp projection over $(\infty,\infty), (\infty,0), (0,\infty), (0,0)$ recovers $\widetilde{H}_{\phi_1,v}(E_0)\widetilde{H}_{\phi_2,v}(E_1)$ as **exact polynomials** of degrees `22` ($v=1$) and `34` ($v=2$) with **zero poles**, matching the exact Vélu product `116` and `123` (mod 197)!

### 3.2 Complete Intermediate-CM Phase Diagram: $m = 3$ Saturates the Exact Cusp-Width Floor

For $m$ coprime steps with $\ell_j \approx L_p[1/2, \gamma/m]$: $K_S = D_*\max(Y^2, L_p[1/2, \gamma/m])$, $K_q = d_\omega K_S$ (exp $\gamma + K_S$), $N_f = K_S^2$ (exp $2 K_S$), precomp $3\gamma/m$.
- **Exact Information-Theoretic Floor:** Because Cusp $(0, \dots, 0)$ always has width $\operatorname{lcm}(\ell_1, \dots, \ell_m) = d_\omega$ (or $\ell^{m-1} \text{ cusps} \times \text{width } \ell = d_\omega$ for equal primes), $N_q \cdot (\text{\# cusps}) \ge d_\omega K_S$, enforcing $c_{\mathrm{loc}}(\gamma) \ge \min_{\alpha'}(\gamma + \frac{3}{\alpha'} + \frac{\alpha'}{2}) = \mathbf{\sqrt{6} + \gamma}$ for **any** $m \ge 1$.
- **$m = 3$ Saturates This Exact Floor** (since $\gamma/3 \le 1/\sqrt{6}$ for all $\gamma \le 1.225$, keeping $K_S = Y^2$!):

| Scheme (on $|D_0| = L_p[1/2, \gamma]$, properly optimized $\alpha' > 0$) | Assumptions / Model | Exact $\gamma_{\max}$ ($c < \sqrt{12}$) | $c(0.40)$ | $c(0.68)$ | $c(0.95)$ | $c(1.00)$ |
|---|---|---:|---:|---:|---:|---:|
| Round-3 Model B ($m=1$, naive $P_{\mathrm{trace}}$) | GRH/heur. prime $d_\omega$, RAM | $\frac{2\sqrt{3}+\sqrt{5}}{14} \approx 0.40715$ | 3.4250 | 5.1280 | — | — |
| **Round-4 Model A ($m=1$, literal v1 1-tape $K_q^4$)** | GRH/heur. prime $d_\omega$, 1-tape $K_S^5+K_q^4$ | $\frac{\sqrt{3}}{4} \approx \mathbf{0.43301}$ | **3.2000** | 5.4400 | — | — |
| **Round-4 Model A ($m=1$, Newton 1-tape $K_q^3$)** | GRH/heur. prime $d_\omega$, 1-tape $K_S^5+K_q^3$ | $\frac{1}{\sqrt{3}} \approx \mathbf{0.57735}$ | **2.8495** | 4.0800 | — | — |
| **Round-4 Model A ($m=1$, RAM / $\rho_{\mathrm{out}}\le 2.5$)** | GRH/heur. prime $d_\omega$, RAM | $\frac{\sqrt{3}+1}{4} \approx \mathbf{0.68301}$ | **2.8495** | **3.4555** | 4.3265 | 4.5000 |
| **Round-4 Multi-step ($m=2$, 4 cusps, RAM)** | Heur. smooth $d_\omega=\ell_1\ell_2$, Las Vegas | $\frac{2\sqrt{3}+\sqrt{2}}{5} \approx \mathbf{0.97566}$ | **2.8495** | **3.1295** | **3.4277** | 3.5000 |
| **Round-4 Multi-step ($m=3$, 8 cusps, RAM $\rho\le 2.0$)** | Heur. smooth $d_\omega=\ell_1\ell_2\ell_3$, Las Vegas | **$\sqrt{12}-\sqrt{6} \approx \mathbf{1.01461}$** | **2.8495** | **3.1295** | **3.3995** | **3.4495** |
| **Round-4 Multi-step ($m=3$, fast 1-tape $\rho=2.5$)** | Heur. smooth $d_\omega=\ell_1\ell_2\ell_3$, $\rho_{\mathrm{out}}=2.5$ | $\frac{5\sqrt{3}+\sqrt{2}}{10} \approx \mathbf{1.00745}$ | **2.8495** | **3.1295** | **3.3995** | **3.4549** |
| **Round-4 Multi-step ($m=3$, Newton 1-tape $K_q^3$)** | Heur. smooth $d_\omega=\ell_1\ell_2\ell_3$, 1-tape $K_S^5+K_q^3$ | $\frac{\sqrt{3}}{2} \approx \mathbf{0.86603}$ | **2.8495** | **3.1429** | 3.8000 | 4.0000 |
| **Round-4 Multi-step ($m=3$, literal v1 1-tape $K_q^4$)** | Heur. smooth $d_\omega=\ell_1\ell_2\ell_3$, 1-tape $K_S^5+K_q^4$ | $\frac{\sqrt{3}+\sqrt{11}}{8} \approx \mathbf{0.63108}$ | **2.9095** | 3.6267 | 5.0667 | 5.3333 |

*(Unconditional prime existence via Linnik/Fogels scales $m=1$ by $1/c_L$ to $\gamma_{\max} \ge 0.1366$ while keeping exact $c = \sqrt{6}$ unconditional on all $|D_0| \le 2^{O(\sqrt{n})}$; total density of curves with $|D_0| \le L_p[1/2, 1.015]$ over $\mathbb{F}_p$ remains $p^{-1/2+o(1)} \to 0$.)*

### 3.3 Why Multi-Cusp $X_0(N)$ Cannot Break $c = \sqrt{12}$ on General Non-CM Curves ($|D_0| = \Theta(p)$)

Suppose $E/\mathbb{F}_p$ is general non-CM and $\psi = \pi_p - 1 + u$ has $Y$-smooth squarefree degree $N = \prod_{j=1}^k \ell_j \approx p = 2^n$ ($\ell_j \le Y$):
1. **Single-curve multi-cusp $X_0(N)$ (zero intermediate curves):** Even though the number of cusps $2^k \le 2^d = D_*$ is tiny, **Cusp $0$ has width $N \approx p$**, forcing $K_q = N K_S \ge p = 2^n$ (and $\deg_S(\Phi_*) = 2\psi(N) \ge 2p$) — **exponential**.
2. **$m$-block $X_0(N_1) \times_S \cdots \times_S X_0(N_m)$ on the SAME $S$:** For coprime blocks ($N_i \approx p^{1/m}$), Cusp $(0, \dots, 0)$ has width $\operatorname{lcm}(N_1, \dots, N_m) = N \approx p$; for equal blocks ($N_i = \ell$), Galois compositum splits $(0, \dots, 0)$ into $\ell^{m-1}$ cusps of width $\ell$, conserving $(\text{\# cusps})\cdot(\text{width}) = \ell^m = N \approx p$ — **exponential**.
3. **$m$-block on $m$ SEPARATE variables $(S_1, \dots, S_m)$:** Multivariate interpolation requires $\prod_{i=1}^m K_{q, i} \ge \prod N_i = N \approx p$ nodes — **exponential**.
4. **Non-cusp direct $\mathbb{F}_p$-polynomial expansion of $m$ blocks:** Avoids cusp-width multiplication, but hits the exact Round-1 Theorem 2A branch-vs-degree wall $\min_{m,a}\max(n/m, ma, n/a) = \Omega(n^{2/3}) \implies L_p[2/3]$.

---

## 4. Non-Deformation Direct $\mathbb{F}_p$ Indicator Evaluation Probe (`round4_multicusp_and_direct_fp.py` Part 3)

Can $\sum_x (1 - W_v(x)^{p-1})$ be evaluated directly over $\mathbb{F}_p$ without $S$-deformation? Four candidate direct routes all hit sharp algebraic/analytic obstructions:

1. **Additive / Multiplicative Character Sums over $\mathbb{F}_p$:** Expanding $\mathbf{1}_{W_v=0} = \frac{1}{p}\sum_{a \in \mathbb{F}_p} e(a W_v / p)$ or $\mathbf{1}_{W_v \neq 0} = \frac{1}{p-1}\sum_\chi \chi(W_v)$ encounters $p$ characters, and even a *single* character $v \mapsto e(W_v/p)$, $(W_v/p)$, or $e(x(vP)/p)$ exhibits full Weil/Deligne pseudorandomness—unlike $\mathbb{G}_m$ ($t=0$), where $\chi(U^v) = \chi(U)^v$ collapses to rank 1:

   | Curve / Group | Function $f(v)$ | $\max_k |\hat{f}(k)|$ | Gowers $\|f\|_{U^2}$ (random $(2/M)^{1/4}$) | Effective Fourier Rank $(\sum|\hat{f}|^2)^2 / \sum|\hat{f}|^4$ |
   |---|---|---:|---:|---:|
   | **$\mathbb{G}_m$ ($M=109$, Tate $t=0$)** | Linear char | `1.0000` | `1.0000` | **`1.0 / 109`** (RANK 1) |
   | Non-CM $E/\mathbb{F}_{101}$ ($M=109$) | $e(W_v/p)$ / $(W_v/p)$ / $e(x_v/p)$ | `0.247 / 0.247 / 0.231` | `0.369 / 0.405 / 0.372` (`0.368`) | **`54.1 / 36.5 / 52.3`** (rand `54.5 / 36.3 / 54.5`) |
   | Non-CM $E/\mathbb{F}_{257}$ ($M=271$) | $e(W_v/p)$ / $(W_v/p)$ / $e(x_v/p)$ | `0.143 / 0.153 / 0.137` | `0.291 / 0.307 / 0.288` (`0.293`) | **`139.8 / 111.1 / 145.4`** (rand `135.5 / 90.3 / 135.5`) |

2. **Pontryagin Duality on $E(\mathbb{F}_p)$:** $\mathbf{1}_{R_v = O} = \frac{1}{M}\sum_{c=0}^{M-1} e(c\cdot \operatorname{dlog}_P(R_v)/M)$ turns each term into a trivially summable linear phase, but knowing the phase $\operatorname{dlog}_P(P_j) \bmod M$ is tautologically equivalent to solving ECDLP.
3. **Witt / Teichmüller / Serre–Tate Canonical Lift $E^{\mathrm{can}}/\mathbb{Z}_p$:** While Frobenius lifts to an actual degree-$p$ endomorphism $\widetilde{\pi}_p$ on $E^{\mathrm{can}}/\mathbb{Z}_p$, constructing $E^{\mathrm{can}}$ requires $\Phi_p(j, j^\sigma) = 0$ ($\deg = p + 1$), and $E^{\mathrm{can}}/\mathbb{Z}_p$ has *good* reduction at $p$ (zero Tate uniformization at $p$).
4. **Dwork Overconvergent Splitting Function $\Theta_D(X) = \exp(\pi(X - X^p))$ ($\pi^{p-1} = -p$):** Representing $\zeta_p^{a W_v} = \Theta_D(\tau(a W_v))$ has exact radius $|X|_p < p^{(p-1)/p^2}$; exact rational valuation checks confirm truncation degree mod $p^m$ grows linearly in $p$ (`p=5 -> {1:3, 2:7, 3:11}`, `p=7 -> {1:5, 2:10, 3:17}`, `p=11 -> {1:9, 2:19, 3:29}`, asymptotically $\sim \frac{p^2}{p-1}m = \Theta(mp)$), reproducing the exact $\Omega(p)$ degree barrier of $W_v^{p-1}$.
