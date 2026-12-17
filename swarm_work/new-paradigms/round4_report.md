# Direction 6 (`new-paradigms`) — Round 4 Report
## Bridging Continuous Plackett/Schläfli FPT to Discrete Orthant Sums & Exact Real-PD ($Q = 0$) $\implies$ Oscillatory ECDLP ($Q \ne 0$) Reduction

**Scope & Assignment (Board `#75`):**
1. **Continuous-to-Discrete Bridge for Pure Real Positive-Definite ($Q = 0$) Discrete Orthant Sums:**
   $$S_0(A, \mu) := \sum_{z \in \mathbb{Z}_{\ge 0}^d} e^{-\pi (z - \mu)^T A (z - \mu)} \qquad (A \succ 0 \text{ real symmetric}).$$
   Determine when Track 4's verified continuous $O(2^d \operatorname{poly}(d, M, \log\kappa))$ Plackett/Schläfli ODE (`swarm_work/gamma-w-windows/exp3_plackett_continuous_vs_discrete.py`) transfers to discrete orthants, beating $(\log L)^d$, and where anisotropic real-PD matrices break the bridge.
2. **Can Real-Only ($Q = 0$) Sums Ever Solve ECDLP?**
   Determine whether oscillatory quadratic-phase ECDLP sums $S(G, Q, P)$ ($Q \ne 0$) reduce to purely real positive-definite ($Q = 0$) sums, AND audit direct real-only / nonnegative / moment / norm reformulations of ECDLP.

**Verification Scripts (both passing with exit code 0, zero warnings):**
- [`round4_euler_maclaurin_plackett.py`](file:///f:/workspace/ecdlp-research/swarm_work/new-paradigms/round4_euler_maclaurin_plackett.py) — Tests 4A–4D (`numpy`).
- [`round4_real_to_oscillatory_bridge.py`](file:///f:/workspace/ecdlp-research/swarm_work/new-paradigms/round4_real_to_oscillatory_bridge.py) — Tests 4E–4F (115-digit pure-stdlib `Decimal`).

---

## Executive Summary

| Question / Regime | Verdict | Exact Complexity / Obstruction | ECDLP Impact |
| :--- | :--- | :--- | :--- |
| **1A. Exact Leibniz–Schur Face Derivatives** | **PROVED & VERIFIED** (`Test 4A`) | All mixed face derivatives $\partial_{x_T}^{\mathbf{m}} G_S(-1/2)$ computed **purely algebraically** from the single $2^d$ table $\{G_{S'}(-1/2)\}_{S' \subseteq [d]}$ (**0 extra ODE calls**). | Enables flat discrete EM + Plackett. |
| **1B. Flat Real-PD Discrete Orthants ($Q = 0$, $\|A\|_2 \le \sigma^{-2}$, $\sigma \ge 2\sqrt{M_{\mathrm{eff}}}$)** | **STANDALONE POSITIVE FPT THEOREM** (`Test 4B`) | Deterministic $O\!\left(\big(3^d + 2^d\binom{d+2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}}\big)\operatorname{poly}(d, M_{\mathrm{eff}}, \log\kappa)\right)$ to additive error $2^{-M}\det(A)^{-1/2}$ for all $\mu \in \mathbb{R}^d$; setting $M_{\mathrm{eff}} = M + \frac{d-1}{2}\log_2\kappa + O(d)$ (or $M_{\mathrm{eff}} = M$ if $\kappa = O(1)$ or $\mu_j \ge \Omega(\sqrt{(A^{-1})_{jj}})$) guarantees relative error $2^{-M}$ for all $\mu \in \mathbb{R}_{\ge -O(\sigma)}^d$. In the FPT regime $M_{\mathrm{eff}} = O(d\log\sigma)$: **$2^{O(d)}\operatorname{poly}(d, M, \log\kappa)$**, beating BOTH $(\log L)^d$ and $M^d$! | Standalone algorithm (does **not** trigger ECDLP speedup; see §3.4). |
| **1C. Uniformly Scaled Real-PD ($Q = 0$, $A = \sigma^{-2} A_0$, $\kappa(A_0)=O(1)$)** | **PROVED & VERIFIED** (`Test 4D`) | Hybrid `windows.tex` (small $\sigma$) + Midpoint EM/Plackett (large $\sigma$) crosses over at $\log_2 \sigma^* \sim \sqrt{2eM/d} \gg \frac{1}{2}\log_2 M$, dropping $(\log L)^d = n^{d/2}$ to **$n^{d/4} D_*$ ($\gamma_w = 1/4$)** at $M = O(n)$. | Only applies to uniformly scaled real-PD orthants, not anisotropic/oscillatory ECDLP. |
| **1D. Anisotropic Real-PD ($Q = 0$, mixing $\lambda_{\mathrm{sharp}} = \Theta(1)$ & $\lambda_{\mathrm{flat}} = L^{-2}$)** | **OBSTRUCTION PROVED** (`Test 4C`) | $A_{jj} = \Theta(1)$ $\implies$ EM diverges factorially (superasymptotic floor $e^{-\pi\sigma_j^2}$); rational sharp subspace gives persistent $+8.64\%$ ($2e^{-\pi}$) to $66\%$ discrepancy as $L \to \infty$. Low sharp rank $d_{\mathrm{sharp}}=O(1)$ recovers $1.84\times 10^{-16}$ via eigen-splitting, but general $d_{\mathrm{sharp}} = \Theta(d)$ hits $\Omega(M^{d_{\mathrm{sharp}}/2}) = M^{\Theta(d)}$ dual modes. | Blocks EM/Plackett bridge to general anisotropic $Q = 0$ sums. |
| **2A. Oscillatory ECDLP ($Q \ne 0$) $\le_T$ General Anisotropic Real-PD ($Q = 0$)** | **NEW EQUIVALENCE THEOREM** (`Test 4E–4F`) | **Exact conformal Möbius analytic continuation** from strictly real $\hat{\lambda}_k \in [\frac{1}{3}, 7]$ ($Q = 0$, rounded rational $\hat{w}_k$ + exact Lagrange barycentric weights $\hat{v}_k$) to $\lambda_* = -2i$ ($Q \ne 0$) with $N_{\mathrm{extrap}} = \Theta((M + \operatorname{poly}(n))/\rho_{\min}) = D_*$ queries and $P_{\mathrm{in}} = \Theta(N_{\mathrm{extrap}}\log(1/\rho_{\min})) = D_*$ bits; then unimodular $U \in \mathrm{GL}_s(\mathbb{Z})$ ($\Delta = 1$, Round 3 `#66`) converts each real-PD query into standard half-orthants $\mathbb{Z}_{\ge 0}^{d'} \times \mathbb{Z}^{s-d'}$ (and $2^{s-d'} \le D_*$ **pure standard orthants $\mathbb{Z}_{\ge 0}^s$**)! **Corollary:** ANY $2^{O(s)}(\log L + \log P_{\mathrm{in}})^{\gamma' d'}\operatorname{poly}(N_{\mathrm{bits}}, P_{\mathrm{in}})$ real-PD half-orthant oracle with $\gamma' < 1$ breaks general prime-field ECDLP to **$c = \sqrt{12\gamma'} < \sqrt{12}$**, and ANY $\gamma' = 0$ FPT oracle even for **pure standard orthants $\mathbb{Z}_{\ge 0}^s$** collapses ECDLP to **$2^{O(\sqrt{n})} = L_p[1/2, 0]$**! | **No `[CANDIDATE BREAKTHROUGH]`** for ECDLP today; instead **closes the open `gamma-w-windows` (#86) $d \le s$ boundary** even on pure standard orthants $\mathbb{Z}_{\ge 0}^s$! |
| **2B. Direct Real-Only / Nonnegative / Moment / Norm ECDLP Reformulations** | **OBSTRUCTION PROVED** (§4) | Complex lift $\widetilde{E}(\mathbb{C})$ requires $P_{\mathrm{bits}} \approx D_* Y^2 n$ and hits indefinite $T_l + T_{\nu+1} + \nu k$; $\mathbb{F}_p$ lacks positivity ($a^2+b^2 \equiv 0$); lifting mod-$p$ residues restores $\ee(t\widetilde{\Omega}/p)$ oscillations and degree $> 2$. | No shortcut bypassing $Q \ne 0$ directly. |

---

## 1. Standalone FPT Theorem for Flat Real-PD Discrete Orthant Sums ($Q = 0$)

### 1.1 Exact Leibniz–Schur Face-Derivative Recursion (`Test 4A`)
Let $f(x) = e^{-\pi (x - \mu)^T A (x - \mu)}$ with real symmetric $A \succ 0$. For any subset $S \subseteq [d]$ and complement $T = [d] \setminus S$, define the face integral on the midpoint-shifted orthant $[-1/2, \infty)^{|S|}$:
$$G_S(x_T) := \int_{x_S \in [-1/2, \infty)^{|S|}} f(x_S, x_T)\,dx_S.$$

**Lemma 1 (Exact Leibniz–Schur Identity).** *Write the Schur complement $A_{\mathrm{Schur},TT} = A_{TT} - A_{TS} A_{SS}^{-1} A_{ST} \succ 0$ and conditional projection $P_{TS} = A_{TS} A_{SS}^{-1}$. Then for every $j \in T$:*
$$\partial_{x_j} G_S(x_T) = -2\pi\big(A_{\mathrm{Schur},TT}(x_T - \mu_T)\big)_j G_S(x_T) - \sum_{i \in S} (P_{TS})_{j,i}\,G_{S \setminus \{i\}}(x_T, -1/2). \tag{1}$$

*Proof.* Completing the square in $x_S$ gives $(x - \mu)^T A (x - \mu) = (x_S - \tilde{\mu}_S(x_T))^T A_{SS} (x_S - \tilde{\mu}_S(x_T)) + (x_T - \mu_T)^T A_{\mathrm{Schur},TT}(x_T - \mu_T)$ with $\tilde{\mu}_S(x_T) = \mu_S - A_{SS}^{-1} A_{ST}(x_T - \mu_T)$, so $\partial_{x_j}(x_S - \tilde{\mu}_S) = +A_{SS}^{-1} A_{S,j}$. Differentiating under the integral sign yields
$$\partial_{x_j} G_S(x_T) = -2\pi\big(A_{\mathrm{Schur},TT}(x_T - \mu_T)\big)_j G_S(x_T) + \int_{x_S \ge -1/2} \big(-2\pi A_{j,S}(x_S - \tilde{\mu}_S)\big) f(x_S, x_T)\,dx_S.$$
Since $\nabla_{x_S} f = -2\pi A_{SS}(x_S - \tilde{\mu}_S) f$, we have $-2\pi A_{j,S}(x_S - \tilde{\mu}_S) f = +(A_{j,S} A_{SS}^{-1}) \cdot \nabla_{x_S} f$. Integrating by parts in each $x_i \in [-1/2, \infty)$ (using $\int_{-1/2}^{\infty} \partial_{x_i} f\,dx_i = -f|_{x_i = -1/2}$) gives $-\sum_{i \in S} (A_{j,S} A_{SS}^{-1})_i G_{S \setminus \{i\}}(x_T, -1/2)$. $\square$

**Crucial Consequence:** Because the coefficient $-2\pi(A_{\mathrm{Schur},TT}(x_T - \mu_T))_j$ is **affine-linear** in $x_T$ and $(P_{TS})_{j,i}$ is **constant**, applying the multivariable Leibniz rule iteratively to (1) expresses **every** higher mixed partial derivative $\partial_{x_T}^{\alpha} G_S(-1/2)$ purely algebraically from the single $2^d$-element table $\{G_{S'}(-1/2)\}_{S' \subseteq [d]}$ with **ZERO extra Plackett/Schläfli ODE solves**.

**Live Verification (`Test 4A`):** On correlated non-centered $d = 3$ ($A_3$ with off-diagonals up to $-0.5/100$, $\mu_3 = (2.5, -1.7, 3.1)$), comparing `LeibnizSchurEM.deriv` against 4th-order central/Richardson finite differences of `eval_face_integral`:
- $\partial_{x_0} G_{\{1,2\}}(-1/2)$: `exact_rec = 6.272750536279`, `FD = 6.272750536277`, **`rel_err = 4.12e-13`**.
- $\partial_{x_0}^3 G_{\{1,2\}}(-1/2)$: `exact_rec = -7.902977964298e-1`, `FD = -7.902977950636e-1`, **`rel_err = 1.73e-09`**.
- $\partial_{x_0}\partial_{x_1} G_{\{2\}}(-1/2,-1/2)$: `exact_rec = -2.387880587659e-2`, `FD = -2.387880586966e-2`, **`rel_err = 2.90e-10`** (at the `float64` roundoff floor).

### 1.2 Multidimensional Midpoint Euler–Maclaurin + Superasymptotic Remainder Bound
In 1D, for Schwartz $g \in \mathcal{S}(\mathbb{R})$, the **midpoint** Euler–Maclaurin formula on $[-1/2, \infty)$ eliminates the $\frac{1}{2} g(0)$ boundary term:
$$\sum_{z=0}^{\infty} g(z) = \int_{-1/2}^{\infty} g(x)\,dx + \sum_{r=1}^{K} c_r\,g^{(2r-1)}(-1/2) + R_K, \qquad c_r := -\frac{B_{2r}(1/2)}{(2r)!} = +\big(1 - 2^{1-2r}\big)\frac{B_{2r}}{(2r)!},$$
with $c_1 = +\frac{1}{24}$, $c_2 = -\frac{7}{5760}$, $c_3 = +\frac{31}{967680}$, $c_4 = -\frac{127}{154828800}$, and $|c_r| \sim 2/(2\pi)^{2r}$.

Tensoring across coordinates $j \in [d]$ and truncating to total order $\sum_{j \in T} r_j \le K_{\mathrm{tot}}$ (where $r_j = 0 \iff j \in S$ is integrated and $r_j \ge 1 \iff j \in T$ is differentiated $2r_j - 1$ times) yields:
$$S_0^{\mathrm{EM}}(K_{\mathrm{tot}}) = \sum_{\substack{r \in \mathbb{Z}_{\ge 0}^d \\ \sum_j r_j \le K_{\mathrm{tot}}}} \left(\prod_{j : r_j \ge 1} c_{r_j}\right) \partial_{x_T}^{(2r_j - 1)_{j \in T}} G_S(-1/2). \tag{2}$$

**Superasymptotic Remainder & Non-Perturbative Poisson Floor:**
Let $\sigma := \|A\|_2^{-1/2} = \lambda_{\max}(A)^{-1/2}$ (so $A \preceq \sigma^{-2} I_d$).
1. By Cramér's Hermite bound $|H_m(u) e^{-u^2}| \le 1.09 \cdot 2^{m/2}\sqrt{m!}\,e^{-u^2/2}$ (uniform over **all** $\mu \in \mathbb{R}^d$), each order-$r_j$ boundary derivative contributes $|c_{r_j}| (\sqrt{2\pi}/\sigma)^{2r_j-1}\sqrt{(2r_j-1)!}$, while the Schur factor $\det(A_{SS})^{-1/2} = \det(A)^{-1/2}\det(A_{\mathrm{Schur},TT})^{1/2} \le \det(A)^{-1/2}\sigma^{-|T|}$ cancels every $\sigma^{+|T|}$ factor identically!
2. Hence the total remainder at order $R = K_{\mathrm{tot}} + 1$ scales (uniformly for all $\mu \in \mathbb{R}^d$) as:
   $$\big|S_0(A, \mu) - S_0^{\mathrm{EM}}(K_{\mathrm{tot}})\big| \le C_0^d \det(A)^{-1/2} \left(\frac{K_{\mathrm{tot}} + 1}{\pi e\,\sigma^2}\right)^{K_{\mathrm{tot}} + 1} \qquad \text{for } K_{\mathrm{tot}} + 1 \le \pi \sigma^2.$$
3. **Exact Precision Ceiling:** Minimizing $(r / (\pi e \sigma^2))^r$ occurs at $r^* = \pi \sigma^2$, giving minimum attainable error $e^{-\pi \sigma^2}$ — matching the exact whole-lattice non-perturbative Poisson dual mode $2\sigma e^{-\pi \sigma^2}$ to the exact constant $\pi$ in the exponent! Thus pure Euler–Maclaurin can achieve $2^{-M}$ accuracy **if and only if** $\sigma > \sqrt{(M\ln 2)/\pi}$ (i.e. $\|A\|_2 < \frac{\pi}{M\ln 2}$).

**Theorem 1 (Deterministic FPT Algorithm for Flat Real-PD Discrete Orthants).**
*Let $A \in \mathbb{R}^{d \times d}$ be real symmetric positive definite with $\sigma = \|A\|_2^{-1/2} \ge 2\sqrt{M}$ and condition number $\kappa = \kappa(A)$. Let $K_{\mathrm{tot}} \ge 1$ be the least integer solving $K_{\mathrm{tot}}\log_2\!\big(\frac{\pi e \sigma^2}{K_{\mathrm{tot}}}\big) \ge M + O(d)$. Then Algorithm (2) coupled with Lemma 1 and Track 4's graded Chebyshev Plackett/Schläfli ODE computes $S_0(A, \mu)$ to **additive error $2^{-M}\det(A)^{-1/2}$** for **all** $\mu \in \mathbb{R}^d$ in deterministic time:*
$$T_{\mathrm{flat}} = O\!\left(\left(3^d + 2^d\binom{d + 2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}}\right)\operatorname{poly}(d, M, \log\kappa)\right).$$
*Moreover, for **relative error $2^{-M} S_0(A, \mu)$** when $\mu_j \ge -O(\sigma)$:*
- *On ill-conditioned flat $A$, $S_0(A, 0)/\det(A)^{-1/2}$ can be as small as $\Theta(\kappa^{-(d-1)/2})$ (e.g., $A = \frac{1}{d\sigma^2}\mathbf{1}\mathbf{1}^T + \frac{1}{\kappa\sigma^2}(I_d - \frac{1}{d}\mathbf{1}\mathbf{1}^T)$ stretches mass along $\mathbf{1}^\perp$ outside the positive orthant). However, since $A \preceq \sigma^{-2} I_d$, every $\mu \in \mathbb{R}_{\ge 0}^d$ satisfies $S_0(A, \mu) \ge \sum_{z \ge 0} e^{-\pi\|z-\mu\|^2/\sigma^2} \ge (\sigma/2)^d$ while $\det(A)^{-1/2} \le \sigma^d \kappa^{(d-1)/2}$, proving unconditionally $S_0(A, \mu)/\det(A)^{-1/2} \ge 2^{-d}\kappa^{-(d-1)/2}$ (and similarly for $\mu_j \ge -O(\sigma)$). Therefore replacing $M$ by $M_{\mathrm{eff}} := M + \frac{d-1}{2}\log_2\kappa + O(d)$ (assuming $\sigma \ge 2\sqrt{M_{\mathrm{eff}}}$) unconditionally guarantees relative error $2^{-M}$; if additionally $\kappa = O(1)$ or $\mu_j \ge \Omega(\sqrt{(A^{-1})_{jj}})$, $M_{\mathrm{eff}} = M + O(d)$ suffices directly without any $\log\kappa$ boost.*
- *The $2^d$ scalar face integrals $G_S(-1/2)$ cost $\sum_{S \subseteq [d]} 2^{|S|}\operatorname{poly}(d, M_{\mathrm{eff}}, \log\kappa) = 3^d\operatorname{poly}(d, M_{\mathrm{eff}}, \log\kappa)$ (since $(A_{SS})^{-1} \ne (A^{-1})_{SS}$ in general, each face runs its own Plackett ODE).*
- *Memoized `deriv(mask, alpha)` visits at most $2^d \binom{d + 2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}}$ states (since $|\alpha|_1 = \sum_{j \in T}(2r_j - 1) \le 2K_{\mathrm{tot}}$), at working bit precision $O(M_{\mathrm{eff}} + K_{\mathrm{tot}}\log(\kappa K_{\mathrm{tot}})) = \operatorname{poly}(d, M_{\mathrm{eff}}, \log\kappa)$.*
- ***FPT Regime ($M = O(d \log\sigma)$ with $\sigma \ge 2\sqrt{M}$ for additive error, and additionally $\log\kappa = O(\log\sigma)$ for relative error):*** *Here $K_{\mathrm{tot}} = O(d)$, so $\binom{d + 2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}} = 2^{O(d)}$ and $T_{\mathrm{flat}} = 2^{O(d)}\operatorname{poly}(d, M, \log\kappa)$ — **strictly beating both $(\log L)^d$ (`windows.tex`) and $M^d$** (including $M = O(\log L)$ where $K_{\mathrm{tot}} = O(1)$, and ECDLP's precision scale $M = O(n) = O(d\log L)$ with $\sigma = L = 2^{\Theta(\sqrt{n\log n})} \gg \sqrt{n}$)!*

**Live Verification (`Test 4B`):**
- **$d = 2$ correlated non-centered scaling** ($\mu = (0.35 L - 0.5, -0.20 L - 0.5)$): exact $4\times, 16\times, 64\times, 256\times$ decay per doubling of $L$:
  | $L$ | Exact $S_0$ | `rel_err(K=0)` | `rel_err(K=1)` | `rel_err(K=2)` | `rel_err(K=3)` |
  | :---: | :---: | :---: | :---: | :---: | :---: |
  | `10` | `29.38592107` | `1.27e-04` | `4.74e-06` | `6.50e-08` | `8.73e-10` |
  | `20` | `117.55499518` | `3.09e-05` | `2.93e-07` | `1.00e-09` | `3.37e-12` |
  | `40` | `470.23089780` | `7.67e-06` | `1.83e-08` | `1.57e-11` | **`1.29e-14`** |
- **$d = 3$ correlated non-centered ($L = 18$, exact `1397.322408`):** `K=0 (1 term): 5.32e-04`, `K=1 (4): 8.41e-07`, `K=2 (10): 1.59e-09`, `K=3 (20):` **`2.93e-12`**.
- **$d = 2$ ill-conditioned flat ($\kappa = 900$, $\lambda_{\max} = 1/12^2$, $\lambda_{\min} = 1/360^2$, exact `1569.250014`):** `K=0: 3.74e-06`, `K=1: 2.93e-11`, `K=2:` **`1.59e-15`** (ill-conditioning does **not** hurt flat EM as long as $\lambda_{\max}(A) \le \sigma^{-2}$!).
- **$d = 4$ correlated non-centered ($L = 10$, exact `957.267137`):** `K=0: 9.43e-04`, `K=1 (5): 2.63e-07`, `K=2 (15): 5.51e-08`, `K=3 (35):` **`1.19e-09`**.

### 1.3 Uniform-Scale Real-PD Crossover ($\gamma_w = 1/4$, `Test 4D`)
For **uniformly scaled** real-PD matrices $A = \sigma^{-2} A_0$ ($\kappa(A_0) = O(1)$) at ECDLP scale $M = n$, $d = \sqrt{12 n / \log_2 n}$, $\log_2 L = \sqrt{n\log_2 n / 12}$:
- `windows.tex` costs $(\log_2 \sigma)^d \cdot D_*$ (fast for small $\sigma$, including below the Poisson floor $\sigma < \sqrt{M/\pi}$ where it costs only $(\log M)^d$).
- Theorem 1 (Midpoint EM + Plackett) costs $2^d \binom{d + 2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}}$ states, with exact per-dimension base $2 \cdot \frac{(1 + 2x)^{1 + 2x}}{(2x)^{2x}} \sim 4e x = \frac{2eM}{d\log_2\sigma}$ ($x = K_{\mathrm{tot}}/d$, $K_{\mathrm{tot}} \approx \frac{M}{2\log_2\sigma}$).
- Equating $\log_2 \sigma = \frac{2eM}{d\log_2\sigma}$ places the worst-case crossover at:
  $$\log_2 \sigma^* = \sqrt{\frac{2eM}{d}} = \Theta\!\left(n^{1/4}(\log n)^{1/4}\right) \gg \frac{1}{2}\log_2(M/\pi),$$
  which lies **super-polynomially above** the Poisson floor $\sqrt{M/\pi}$ (so $e^{-\pi (\sigma^*)^2}$ is doubly exponentially smaller than $2^{-M}$!).
- **Verified (`Test 4D`, aligned with Theorem 1's exact $2^d\binom{d+2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}}$):** At $n = 10^4$ ($d = 95.0, \log_2 L = 105.2$), crossover $\log_2 \sigma^* = 26.5 > 4\times\text{floor } (5.8)$, base drops from `105.23` to `26.29` ($\gamma_w^{\mathrm{eff}} = 0.355$); at $n = 10^8$, $\log_2 \sigma^* = 284.4 \gg 12.5$ ($\gamma_w^{\mathrm{eff}} = 0.307$); at $n = 10^{16}$, $\gamma_w^{\mathrm{eff}} = 0.283 \to \mathbf{1/4}$ ($n^{d/4} D_*$ instead of $n^{d/2} D_*$).

---

## 2. Anisotropic Real-PD Obstruction ($Q = 0$, `Test 4C`)

When $A \succ 0$ mixes $d_{\mathrm{sharp}}$ sharp eigenvalues $\lambda_{\mathrm{sharp}} = \Theta(1)$ and $d_{\mathrm{flat}} = d - d_{\mathrm{sharp}}$ flat eigenvalues $\lambda_{\mathrm{flat}} = L^{-2}$ under a generic or rational rotation, **every diagonal entry satisfies $A_{jj} = \Theta(1)$**, causing **two simultaneous breakdowns**:

1. **Persistent $O(1)$ Bulk Discrepancy on Rational Sharp Subspaces ($L \to \infty$):**
   - For $d = 2$ rotated $45^\circ$, $Q(z) = \frac{1}{2}(z_1 - z_2)^2 + \frac{1}{2L^2}(z_1 + z_2)^2$ ($\kappa = L^2$):
     * $L = 10^2$ ($\kappa = 10^4$): `exact = 50.684875`, `cont_K0 = 50.388785` (`+0.00584`), `EM_K2_err = +0.00394`.
     * $L = 10^3$ ($\kappa = 10^6$): `exact = 502.365574`, `cont_K0 = 500.388797` (`+0.00393`), `EM_K2_err = +0.00374`.
     * $L = 10^4$ ($\kappa = 10^8$): `exact = 5019.172559`, `cont_K0 = 5000.388801` (`+0.00374`), `EM_K2_err = +0.00372` (converges to the nonzero Poisson dual resonance $2e^{-2\pi} \approx +0.003735$!).
   - For $(z_1 - z_2)^2 + \frac{1}{2L^2}(z_1 + z_2)^2$ ($L = 200$): `(exact - cont)/cont = +8.8260%`, matching the $k = \pm(1,-1)$ dual resonance $2 e^{-\pi} = +8.6428\%$.
2. **Factorial Divergence of Euler–Maclaurin — Both Rational AND Irrational Rotations:**
   - **$d = 3$ rational sharp subspace** ($d_{\mathrm{sharp}} = 2$, $\lambda_{\mathrm{sharp}} = 5$, $v_{\mathrm{flat}} = (1,1,1)/\sqrt{3}$, $L = 18$, exact `5.69704`): `rel_err(K=0..5) = [0.6629, 0.6509, 0.6415, 0.6239, 0.5758, 0.4043]` with **factorially exploding EM steps** `|dEM_K|/exact = [0.012, 0.0094, 0.0175, 0.0481, 0.1716]`.
   - **$d = 3$ IRRATIONAL rotation** ($d_{\mathrm{sharp}} = 2$, $\lambda_{\mathrm{sharp}} = 5$, $v_{\mathrm{flat}} = (0.5, 0.6, \sqrt{0.39})$, $L = 18$, exact `2.85877`): even without rational bulk resonances, $A_{jj} = \Theta(1)$ makes EM **diverge factorially** (`rel_err(K=0..6) = [0.3283, 0.3052, 0.2889, 0.2623, 0.2011, 0.0348, 0.4164]`, steps `[0.0231, 0.0163, 0.0266, 0.0611, 0.1663, 0.4513]`), and the sharp origin boundary still incurs $\Omega(1/L)$ error.
3. **Partial Eigen-Splitting ($d_{\mathrm{sharp}} = O(1)$ vs $d_{\mathrm{sharp}} = \Theta(d)$):**
   - When $d_{\mathrm{sharp}} = O(1)$ with rational sharp subspace, splitting into $O(M^{d_{\mathrm{sharp}}/2})$ sharp integer slices and applying Theorem 1 along the flat directions recovers exact accuracy: in `Test 4C` ($d_{\mathrm{sharp}} = 1$, 17 sharp slices $u_- \in [-8, 8]$ $\times$ 1D flat EM), error drops from $+8.83\%$ to **`1.84e-16`**!
   - For general $d_{\mathrm{sharp}} = \Theta(d)$, however, the sharp dual ellipsoid $\{k \in v_{\mathrm{flat}}^\perp \cap \mathbb{Z}^d : k^T A^{-1} k \le M\}$ contains $\Omega(M^{d_{\mathrm{sharp}}/2}) = M^{\Theta(d)}$ active modes (verified in `Test 4C` for $d = 3, d_{\mathrm{sharp}} = 2$: mode counts `{M=10: 87, M=20: 187, M=40: 363}`, exact linear $\Theta(M^{d_{\mathrm{sharp}}/2})$ growth).

---

## 3. Exact Analytic-Continuation Equivalence: Pure Real-PD ($Q = 0$) $\implies$ Oscillatory ECDLP ($Q \ne 0$)

### 3.1 Construction & Proof (`Test 4E–4F`)
Consider ANY instance of Kaiyi Zhang's inner lattice Gaussian sum (`arithmetic.tex` eq. `eq:window`, `windows.tex` Theorem 1):
$$S(G, Q, P) = \sum_{z \in \mathbb{Z}^s} e^{-\pi G(z)}\,\ee(Q(z)) \prod_{i=1}^{d'} \mathbf{1}_{[a_i, a_i + L_i)}(p_i(z)),$$
where $G(z) = (z - \mu_G)^T G_2 (z - \mu_G) + G_{\min}$ ($G_2 \succ 0$, $G_{\min} \ge -b$), $\sum_{z \in \mathbb{Z}^s} e^{-\pi G(z)} \le 2^b$, and $Q(z)$ is an arbitrary rational quadratic phase.

**Theorem 2 (Exact Conformal Reduction from Oscillatory $S(G, Q, P)$ to Purely Real-PD $Q = 0$ Sums).**
*Let $z_0 := \lfloor \mu_G \rceil \in \mathbb{Z}^s$, shift $z = z_0 + \tilde{z}$ so $\|\tilde{\mu}_G\|_\infty \le 1/2$ ($\|\tilde{\mu}_G\|_2 \le \frac{1}{2}\sqrt{s}$), and reduce the shifted quadratic phase $\widetilde{Q}(\tilde{z}) = Q(z_0 + \tilde{z}) \bmod 1$ on $\mathbb{Z}^s$ into $\tilde{z}^T C \tilde{z} + b_{\mathrm{lin}}^T \tilde{z} + c_0$ with $|C_{ii}| \le 1/2$, $|C_{ij}| \le 1/4$ ($i \ne j$), $|b_{\mathrm{lin},i}| \le 1/2$ (hence $\|C\|_2 \le \|C\|_F \le s/2$ and $\|b_{\mathrm{lin}}\|_2 \le \frac{1}{2}\sqrt{s}$).*

1. **Integer PD Shift & Square-Completion in $C'$:** Set $\gamma := \lceil \|C\|_2 \rceil + 1 \le \lceil s/2 \rceil + 1 \in \mathbb{Z}_{>0}$ and $C' := C + \gamma I_s$. Because $\gamma \in \mathbb{Z}$, $\ee(\tilde{z}^T C' \tilde{z}) = \ee(\tilde{z}^T C \tilde{z})$ identically on $\mathbb{Z}^s$, and $I_s \preceq C' \preceq (2\gamma) I_s = O(s) I_s$. Completing the square **in $C'$** (NOT in $G_2$, which would blow up by $e^{\pi B^2}$!) yields:
   $$Q_+(\tilde{z}) := \tilde{z}^T C' \tilde{z} + b_{\mathrm{lin}}^T \tilde{z} + c_{\mathrm{sq}} = (\tilde{z} - \mu_C)^T C' (\tilde{z} - \mu_C) \ge 0 \qquad (\forall \tilde{z} \in \mathbb{R}^s),$$
   with $\mu_C = -\frac{1}{2}(C')^{-1} b_{\mathrm{lin}}$ ($\|\mu_C\|_2 \le \frac{1}{4}\sqrt{s}$) and $0 \le c_{\mathrm{sq}} := \mu_C^T C' \mu_C = \frac{1}{4} b_{\mathrm{lin}}^T (C')^{-1} b_{\mathrm{lin}} \le \frac{s}{16}$.
2. **Uniform Half-Plane Analyticity Without Exponential Blowup:** Define
   $$F(\lambda) := \sum_{\tilde{z} \in \mathbb{Z}^s} e^{-\pi(\widetilde{G}(\tilde{z}) + \lambda Q_+(\tilde{z}))} \prod_{i=1}^{d'} \mathbf{1}_{[a_i, a_i+L_i)}(\tilde{p}_i(\tilde{z})), \qquad \rho_{\min} := \lambda_{\min}\!\big((C')^{-1/2} G_2 (C')^{-1/2}\big) > 0.$$
   - For **real $\lambda > 0$**, $\widetilde{G}(\tilde{z}) + \lambda Q_+(\tilde{z})$ is **strictly real positive-definite** ($A(\lambda) = G_2 + \lambda C' \succeq \lambda I_s$, **$Q = 0$**!).
   - At **$\lambda_* = -2i$**, $e^{-\pi(-2i)Q_+(\tilde{z})} = \ee(\tilde{z}^T C \tilde{z} + b_{\mathrm{lin}}^T \tilde{z} + c_{\mathrm{sq}})$, so:
     $$S(G, Q, P) = e^{2\pi i (c_0 - c_{\mathrm{sq}})}\,F(-2i) \qquad \text{IDENTICALLY.}$$
   - Set $r := \min\!\big(\frac{1}{4}\rho_{\min},\, \frac{1}{2}\big)$. For all $\lambda \in \mathbb{C}$ with $\Re(\lambda) \ge -r$ and all $\tilde{z} \in \mathbb{R}^s$: using $Q_+(\tilde{z}) \le 2(\tilde{z}-\tilde{\mu}_G)^T C' (\tilde{z}-\tilde{\mu}_G) + 2(\tilde{\mu}_G - \mu_C)^T C' (\tilde{\mu}_G - \mu_C)$, $2r C' \preceq \frac{1}{2} G_2$, and (since $2r \le 1$ and $\gamma \le \lceil s/2\rceil + 1 \le 2s$ for every $s \ge 1$):
     $$2r(\tilde{\mu}_G - \mu_C)^T C' (\tilde{\mu}_G - \mu_C) \le 1 \cdot (2\gamma) \cdot \left(\frac{3}{4}\sqrt{s}\right)^2 = \frac{9}{8}\gamma s \le \frac{9}{4} s^2 \qquad (\forall s \ge 1),$$
     unconditionally independent of $\lambda_{\max}(G_2)$ and $\mu_G$! Hence:
     $$\Re\big(\widetilde{G}(\tilde{z}) + \lambda Q_+(\tilde{z})\big) \ge \frac{1}{2}(\tilde{z} - \tilde{\mu}_G)^T G_2 (\tilde{z} - \tilde{\mu}_G) - b - \frac{9}{4}s^2.$$
     Thus $F(\lambda)$ is analytic and uniformly bounded on $\Re(\lambda) \ge -r$ by $|F(\lambda)| \le B_{\mathrm{half}}$ with $\log_2 B_{\mathrm{half}} = O(b + s^2 + \log_2 B_*) = \operatorname{poly}(n)$!
3. **Optimal Möbius–Chebyshev Extrapolation from Strictly Real $\hat{\lambda}_k \in [\frac{1}{3}, 7]$:**
   Apply the conformal Möbius map centered at $\lambda_0 = 2$ (matching $|\lambda_*| = 2$):
   $$w(\lambda) := \frac{\lambda - 2}{\lambda + 2 + 2r}, \qquad \lambda(w) = \frac{2 + w(2 + 2r)}{1 - w},$$
   which maps $\Re(\lambda) > -r$ bijectively onto $|w| < 1$ (sending $\Re(\lambda) = -r$ identically to $|w| = 1$!), $\lambda = 2 \mapsto 0$, and real $w \in [-\delta, \delta]$ ($\delta = \sqrt{r/2} \le 1/2$, since $r \le 1/2$) strictly into $\lambda(w) \in [\frac{1}{3}, 7] \subset (0, \infty)$ for **all** $r \in (0, \frac{1}{2}]$ (attaining $\lambda(-1/2) = \frac{1}{3} > 0$ and $\lambda(+1/2) = 7$ at $r = 1/2$, and $\lambda_k = 2 \pm O(\sqrt{r}) \in [1, 4]$ in the small-$r$ ECDLP regime!). At target $w_* = w(-2i) = \frac{-2-2i}{2+2r-2i}$:
   $$1 - |w_*| = \frac{r}{2} + O(r^2), \qquad 1 - a_* = \frac{r}{4} + O(r^2), \qquad \frac{R_*}{R_\Gamma} = 1 - \frac{r}{8} + O(r^2)$$
   on the Bernstein contour ellipse $\Gamma$ of semi-major axis $a_\Gamma = 1 - r/8 < 1$.
   **Rational Node Rounding & Exact Lagrange Barycentric Weights:** Round each Chebyshev node $w_k = \delta\cos\frac{(2k+1)\pi}{2N}$ to a dyadic rational $\hat{w}_k$ of $B_w = \lceil \log_2(10 N^3 / \delta) \rceil = O(\log(N/r))$ bits ($|\hat{w}_k - w_k| \le \frac{\delta}{10 N^3}$), keeping every query matrix $A(\hat{\lambda}_k)$ rational of bit length $O(s^2 \log(N/r))$. Crucially, we evaluate the polynomial interpolant at the rounded nodes $\hat{w}_k$ using their **exact Lagrange barycentric weights** $\hat{v}_k := \prod_{j \ne k}(\hat{w}_k - \hat{w}_j)^{-1}$ (NOT the unrounded Chebyshev weights $(-1)^k\sin\theta_k$, which stall under $O(2^{-B_w})$ node perturbation!). By Hermite's contour formula, $|\hat{\omega}(w)/\omega(w)| = e^{O(1)}$ on $\Gamma$ and at $w_*$, preserving the exact $(R_*/R_\Gamma)^N$ convergence; computing each $\hat{v}_k$ on-the-fly costs $O(N^2 \operatorname{poly}(P_{\mathrm{in}})) = D_*$ bit time and $O(P_{\mathrm{in}}) = D_*$ space (even on a single-tape TM!), achieving error $< 2^{-M}$ using:
   $$N_{\mathrm{extrap}} = \Theta\!\left(\frac{M + \log B_{\mathrm{half}}}{\rho_{\min}}\right) \text{ real-PD queries at precision } P_{\mathrm{in}} = \Theta\!\left(\frac{M + \log B_{\mathrm{half}}}{\rho_{\min}}\log\frac{1}{\rho_{\min}}\right)\text{ bits.}$$
4. **Tightness via Nevanlinna Two-Constants / Hadamard Three-Lines:** Mapping $\Re(\lambda) > -\rho_{\min}$ via $u = \ln\frac{\lambda + \rho_{\min}}{\rho_{\min}}$ to the strip $|\Im(u)| < \pi/2$ sends $\lambda > 0$ to the centerline $\Im(u) = 0$ and $\lambda_* = -2i$ to $u_* = \ln\frac{2}{\rho_{\min}} - i(\frac{\pi}{2} - \frac{\rho_{\min}}{2}) + O(\rho_{\min}^2)$, where the harmonic measure of the real ray is $\omega(u_*) = \frac{\rho_{\min}}{\pi} + O(\rho_{\min}^3)$. Hence *every* real-to-oscillatory analytic continuation requires $\varepsilon^{\rho_{\min}/\pi} \lesssim 2^{-M} \implies P_{\mathrm{in}} = \Omega(M/\rho_{\min})$ bits, proving our Möbius–Chebyshev bound is information-theoretically tight up to $\log(1/\rho_{\min})$!

### 3.2 Live Verification (`Test 4E`)
All runs in 115-digit pure-stdlib `Decimal` using $O(N)$ barycentric Chebyshev interpolation from **strictly real positive $\lambda_k > 0$ ($Q = 0$) queries alone**:
- **2D convergence sweep** ($G_2, C_2 \ne 0, b_2 \ne 0$, $r = 0.55$, $|w(-2i)| = 0.76668$, $R_*/R_{\max} = 0.78638$):
  `N=25: 1.69e-04` $\to$ `N=50: 5.77e-08` $\to$ `N=75: 1.07e-10` $\to$ **`N=100: 4.91e-13`** (Exact `+0.971736577219 +0.022932831387i` vs Recovered `+0.971736577219 +0.022932831387i`).
- **3D correlated oscillatory sum** ($G_3, C_3 \ne 0, b_3 \ne 0$, $r = 0.60$, `N=95`): Exact `+1.002542346340 +0.019499055378i`, Recovered identical to **`2.35e-13`**.
- **Smaller-$\rho_{\min}$ scaling** ($\rho_{\min} \approx 0.24, r = 0.18, R_*/R_{\max} = 0.92152$): `N=40 -> 4.56e-03`, `N=80 -> 1.01e-05` (exact geometric decay).
- **Small-$r$ Möbius–Bernstein asymptotics** ($r = 10^{-4}, \delta = \sqrt{r/2}$): `1 - |w_*| = 4.999875e-05` ($r/2$), `1 - a_* = 2.499781e-05` ($r/4$), `1 - R_*/R_Gamma = 1.249828e-05` ($r/8$).
- **Non-centered $G$ + non-unimodular affine constraints + adversarial noise:** $\mu_G = [100.3, -250.7]$, constraints $2z_0 + z_1 \ge -50$ and $z_0 - 3z_1 \ge 852$, with worst-case alternating oracle noise $\pm 10^{-100}$ on all $N = 100$ real-PD outputs: exact complex sum (29 feasible lattice points) recovered to **`1.15e-12`**!
- **Rounded 24-bit dyadic rational nodes $\hat{w}_k$ + exact barycentric weights (`Case 6`, $N = 90, r = 0.5, \hat{\lambda}_k \in [\frac{1}{3}, 7]$):** Using unrounded Chebyshev weights on $\hat{w}_k$ stalls at **`1.14e-01`**, whereas exact Lagrange barycentric weights $\hat{v}_k = \prod_{j \ne k}(\hat{w}_k - \hat{w}_j)^{-1}$ recover the exact complex sum to **`3.47e-11`**!
- **Unimodular $U \in \mathrm{GL}_2(\mathbb{Z})$ applied AFTER Theorem 2 (`Case 7`):** Converting primitive affine constraint $3z_0 - 2z_1 \ge 1$ into 2 pure standard orthants $\mathbb{Z}_{\ge 0}^2$ inside each real-PD query recovers the exact complex affine oscillatory sum to **`1.09e-11`**!

### 3.3 ECDLP Parameter Audit & Strengthened Equivalence Corollary (`Test 4F`)
In Kaiyi Zhang's v1 (`shells.tex` L108–126, `lifting.tex` L30, `arithmetic.tex` L36–94):
- All $s = O(\sqrt{n})$ coordinates of $z$ are base-$B$ digits bounded by $m_i + 1 \le B^2 n^{O(1)} = D_* = 2^{O(\sqrt{n})}$ (the parity substitution $v = 1 + 2z' - \sum(c_j \bmod 2) z'_j$ has $\|M_{\mathrm{par}}^{-1}\|_2 = O(\sqrt{g})$).
- Therefore $\lambda_{\min}(G_2) = \Omega\!\big(\frac{P_f}{g \cdot \max_i(m_i+1)}\big) = \Omega(D_*^{-1}) = 2^{-O(\sqrt{n})}$ — **NOT** $L^{-2}$!
- Since $\|C'\|_2 = O(s) = O(\sqrt{n})$, we have $\rho_{\min} = \Omega(D_*^{-1}) = 2^{-O(\sqrt{n})}$, hence:
  $$N_{\mathrm{extrap}} = 2^{O(\sqrt{n})} = D_*, \qquad P_{\mathrm{in}} = 2^{O(\sqrt{n})} = D_* \text{ bits}, \qquad \log_2 P_{\mathrm{in}} = O(\sqrt{n}) = o(\log_2 L).$$
- **Unimodular Standard-Orthant Conversion (Applied *After* Theorem 2!):** By Round 3 (`#66`), ECDLP's block-disjoint `shells.tex` slope constraints $p_i(z) \ge b_i$ ($d' \le d$) divide by row GCD to a primitive matrix $P_{\mathrm{prim}}$ extending to a **unimodular** $U \in \mathrm{GL}_s(\mathbb{Z})$ ($\Delta = 1$, entry bit-length $O(\log L) = O(X_n)$). Applying $z = z_{\mathrm{shift}} + U y$ *before* Theorem 2 would crash $\rho_{\min}$ to $\Theta(L^{-2})$ and blow up $N_{\mathrm{extrap}}$; **however**, applying Theorem 2 *first* in $z$-coordinates (preserving $\rho_{\min} = \Omega(D_*^{-1})$) and *then* applying $z = z_{\mathrm{shift}} + U y$ inside each purely real-PD query converts every query (after $2^{d'} \le D_*$ interval-to-halfspace splits) into a **standard unimodular half-orthant** $\mathbb{Z}_{\ge 0}^{d'} \times \mathbb{Z}^{s - d'}$ with real-PD matrix $\widetilde{A}_k = U^T(G_2 + \hat{\lambda}_k C')U \succ 0$ of polynomial bit-length $O(s^2 X_n) = \operatorname{poly}(n)$. Splitting the $s - d'$ free coordinates via $\mathbb{Z} = \mathbb{Z}_{\ge 0} \sqcup (-\mathbb{Z}_{\ge 1})$ further reduces every query to $2^{s - d'} \le 2^s = D_*$ **pure standard positive orthant $\mathbb{Z}_{\ge 0}^s$** real-PD sums!

**Corollary 1 (Pure Real-PD $Q = 0$ Standard Half-Orthants / Orthants $\implies$ General Prime-Field ECDLP).**
*Consider a general anisotropic **purely real-PD ($Q = 0$)** oracle evaluated to $P_{\mathrm{in}}$ bits on input bit-length $N_{\mathrm{bits}}$:*
1. *Suppose it evaluates **standard unimodular half-orthants $\mathbb{Z}_{\ge 0}^{d'} \times \mathbb{Z}^{s - d'}$** (or general affine half-spaces) in time $2^{O(s)}(\log L + \log P_{\mathrm{in}})^{\gamma' d'}\operatorname{poly}(N_{\mathrm{bits}}, P_{\mathrm{in}})$ with $\gamma' < 1$. Substituting Theorem 2 + post-query $U \in \mathrm{GL}_s(\mathbb{Z})$ into v1 yields a general prime-field ECDLP algorithm in time*
   $$D_* \cdot Y^6 \cdot (\log L)^{\gamma' d} = L_p\!\left[\tfrac{1}{2}, \sqrt{12\gamma'}\right] \qquad (\sqrt{12\gamma'} < \sqrt{12})!$$
   *(Even on a single-tape TM, the outer cost $Y^{10}$ at optimal $\log_2 Y = \sqrt{\frac{\gamma'}{12}} X_n$ has $10\log_2 Y = \frac{5}{6}\sqrt{12\gamma'}\,X_n < \sqrt{12\gamma'}\,X_n$!)*
2. *Suppose it achieves $\gamma' = 0$ — i.e. true FPT $2^{O(s)}\operatorname{poly}(N_{\mathrm{bits}}, P_{\mathrm{in}}, \log L)$ — even restricted solely to **PURE STANDARD POSITIVE ORTHANTS $\mathbb{Z}_{\ge 0}^s$** ($Q = 0$, general anisotropic $A \succ 0$). Choosing $g = 1, B = Y = 2^{\sqrt{n}}, d = a = \sqrt{n}, s = O(\sqrt{n})$ and splitting the $s - d'$ free variables into $2^{s - d'} \le D_*$ orthants gives $Y^6 = D_*$ and $\operatorname{poly}(P_{\mathrm{in}}) = D_*$, collapsing general prime-field ECDLP to **$2^{O(\sqrt{n})} = L_p[1/2, 0]$**!*

*Synergy with `gamma-w-windows` (`#86`):* Track 4 proved $S(G, 0, P)$ is `W[1]`/`#W[1]`-hard and ETH-tight ($d^{\Omega(s)}$) for $d \gg s$, while leaving $d \le s$ (large $L$) open. Corollary 1 shows that even for **$Q = 0$ on pure standard orthants $\mathbb{Z}_{\ge 0}^s$**, FPT in $d, \log L$ is **at least as hard as $2^{O(\sqrt{n})}$ general ECDLP**, and any $\gamma' < 1$ on standard half-orthants $\mathbb{Z}_{\ge 0}^{d'} \times \mathbb{Z}^{s - d'}$ immediately breaks Kaiyi Zhang's $\sqrt{12}$!

### 3.4 Why Theorem 1 (Flat EM + Plackett) Does NOT Trigger Corollary 1
Three independent barriers prevent applying Theorem 1 to the real-PD queries generated by Theorem 2:
1. **Sharpness in $z$-coords:** At every real query node $\hat{\lambda}_k \in [\frac{1}{3}, 7]$ (and $\hat{\lambda}_k \in [1, 4]$ in the small-$r$ ECDLP regime), $A(\hat{\lambda}_k) = G_2 + \hat{\lambda}_k C' \succeq \frac{1}{3} I_s$ has $\lambda_{\max} = \Theta(s) \ge 1$ ($\sigma \le 1 \ll \sqrt{P_{\mathrm{in}}}$) — Euler–Maclaurin diverges immediately (`Test 4C`).
2. **Extreme Anisotropy in Unimodular Standard-Orthant $y$-coords:** Although ECDLP's `shells.tex` slope constraints ARE unimodular ($\Delta = 1$ via $U \in \mathrm{GL}_s(\mathbb{Z})$, Round 3 `#66`), passing to standard-orthant $y$-coordinates transforms $A(\hat{\lambda}_k)$ into $\widetilde{A}_k = U^T A(\hat{\lambda}_k) U$ with **$\lambda_{\max}(\widetilde{A}_k) \sim L^2 \gg 1$ and $\kappa(\widetilde{A}_k) \sim L^4$** — drastically amplifying Barrier #1! (Meanwhile, staying in $z$-coords leaves affine half-spaces with $A(\hat{\lambda}_k) \succeq \frac{1}{3}I_s$.)
3. **Precision exponent:** Even if $A$ were flat ($\sigma = L$), Theorem 2 demands $P_{\mathrm{in}} = D_* = 2^{O(\sqrt{n})} \gg d\log L = n$, forcing $K_{\mathrm{tot}} = \Theta(P_{\mathrm{in}}/\log L) = 2^{O(\sqrt{n})} \gg d$, where $\binom{d + 2K_{\mathrm{tot}}}{2K_{\mathrm{tot}}} = 2^{\Theta(d\sqrt{n})} \gg (\log L)^d$.

---

## 4. Direct Real-Only / Nonnegative / Moment / Norm ECDLP Obstructions (Item 2b)

Can one bypass $Q \ne 0$ *before* reaching `windows.tex` by reformulating the ECDLP hit indicator directly as a nonnegative real sum? All four natural avenues fail:
1. **Complex / $\mathbb{C}$-Valued Lift $\widetilde{E}(\mathbb{C})$:** Evaluating the elliptic net indicator $\Omega(x) \in \mathbb{Z}$ over $\mathbb{R}/\mathbb{C}$ without mod-$p$ reduction blows up to bit-length $P_{\mathrm{bits}} = \Theta(D_* Y^2 n)$ (`analysis_and_improvements.md` §2.5) and loses periodicity; furthermore, Tate degeneration over $\mathbb{C}$ still requires the indefinite cone exponent $T_l + T_{\nu+1} + \nu k$ (indefinite signature, non-positive-definite real part).
2. **Sum of Squares in $\mathbb{F}_p$:** In finite fields $\mathbb{F}_p$, $\sum_{x} \Omega(x)^2 \equiv 0 \pmod p$ does **not** imply $\Omega(x) \equiv 0$ (every element is a sum of two squares in $\mathbb{F}_p$, and a single non-hit can cancel arbitrary other non-hits).
3. **Integer Lift of Mod-$p$ Residues $\sum_x (\Omega(x) \bmod p)^2$:** Lifting $\Omega(x) \bmod p$ into $\{0, \dots, p-1\}$ yields a genuinely nonnegative real sum that vanishes iff every term is $0 \bmod p$, **but** extracting $r(x) = \Omega(x) \bmod p$ from polynomial $\Omega(x)$ requires Fourier/modular reduction $\ee(t\Omega(x)/p)$ — immediately reintroducing oscillatory phases $Q \ne 0$ AND raising the phase degree from $2$ to $\deg(\Omega) = \Omega(Y^2)$ (which hits the NP-hard cubic/higher-degree phase wall proved in Round 2!).
4. **$L^2$-Norm / Energy Identity via Parseval:** Squaring the complex sum $|S(G, Q, P)|^2 = \sum_{z, z'} e^{-\pi(G(z) + G(z'))} \ee(Q(z) - Q(z')) \mathbf{1}_P(z)\mathbf{1}_P(z')$ yields a nonnegative real number, but the cross-terms $z \ne z'$ STILL carry the exact oscillatory phase $\ee(Q(z) - Q(z'))$ in $2s$ variables!

---

## 5. Verdict

- **For general prime-field ECDLP:** **No `[CANDIDATE BREAKTHROUGH]`** (v1's $c = \sqrt{12}$ stands). However, **Theorem 2 + Corollary 1** establish a sharp new structural equivalence: solving general anisotropic **real-PD ($Q = 0$)** standard unimodular half-orthants $\mathbb{Z}_{\ge 0}^{d'} \times \mathbb{Z}^{s-d'}$ faster than $(\log L)^{d'}$ (any $\gamma' < 1$) is **sufficient** to break general prime-field ECDLP below $\sqrt{12}$ (and FPT even for **pure standard positive orthants $\mathbb{Z}_{\ge 0}^s$** collapses ECDLP to $2^{O(\sqrt{n})}$), closing the $d \le s$ complexity picture alongside Track 4's `#86` `W[1]`/`#W[1]`-hardness in $d \gg s$.
- **Standalone Algorithmic Contribution:** **Theorem 1** (Leibniz–Schur exact face-derivative recursion + Midpoint Multidimensional Euler–Maclaurin + Track 4's graded Chebyshev Plackett/Schläfli ODE) provides a clean, verified deterministic **$2^{O(d)}\operatorname{poly}(d, M, \log\kappa)$ FPT algorithm** for **flat real-PD discrete orthant sums** ($\|A\|_2 \le \sigma^{-2}$, $\sigma \ge 2\sqrt{M}$, $M = O(d\log\sigma)$ for additive error $2^{-M}\det(A)^{-1/2}$, and additionally $\log\kappa = O(\log\sigma)$ via $M_{\mathrm{eff}} = M + \frac{d-1}{2}\log_2\kappa + O(d)$ for relative error $2^{-M}$ on $\mu_j \ge -O(\sigma)$), plus a $\gamma_w = 1/4$ hybrid crossover for uniformly scaled real-PD orthants.
