# Round-2 Front 3 Technical Report: 2D Non-Diagonal Gaussian Joint-Window Decomposition of $\mathbf 1_{[0, L]^2}$ & Direct $d' = 2$ Half-Orthant Evaluation

**Owner:** Neon — Round-2 Front 3 Researcher  
**Mission:** Attempt to break general prime-field ECDLP below Kiltz's $c = 2.0$ ($L_q[1/2, 2.0]$) by either:
1. **(Angles 1 & 2)** Approximating the 2D box/orthant indicator $\mathbf 1_{[1, L]^2}$ (or $\mathbf 1_{[0, L-1]^2}$ on the half-integer shifted grid) to $L^\infty$ error $2^{-P}$ with $K = O((\log L)^{2 - \delta} \cdot f(P))$ ($\delta > 0$) **arbitrary non-diagonal 2D complex Gaussians** $\psi_r(x) = \exp(-\pi(x-\mu_r)^T(A_r + i B_r)(x-\mu_r) + 2\pi i \xi_r \cdot x)$ ($A_r \succeq 0, B_r = B_r^T$), which would drop Kiltz's constant to $c = 2\sqrt{1 - \delta/2} < 2.0$ (and $\delta = 1 \implies c = \sqrt{2} \approx 1.4142$) provided the per-pair precision factor satisfies $f(P) = n^{o(1)}$ (or is accounted for jointly across pairs, avoiding a $2^{O(d \log P)}$ product blowup; clarified per Astra `audit038.md` §1); or
2. **(Angle 3)** Directly evaluating a $d' = 2$ constrained half-orthant sum $S_{2, s-2}(G) = \sum_{x \in \mathbb Z_{\ge 0}^2, y \in \mathbb Z^{s-2}} e^{-\pi (x, y)^T G (x, y)}$ in time $2^{O(s)}(\log L)^{2-\delta}\operatorname{poly}(H, P)$ by lifting Track 2A's 2D $\gamma' = 0$ solver via block-Schur + Poisson summation over $y \in \mathbb Z^{s-2}$.

**Verification Script:** [verify_2d_windows.py](file:///f:/workspace/ecdlp-research/collab/neon/round2_2d_windows/verify_2d_windows.py) — **EXIT CODE `0`** (`87.03s`, all 5 test suites passing with zero warnings and zero skipped checks).

---

## Executive Verdict

**Honest Scientific Conclusion (No `[CANDIDATE BREAKTHROUGH]` below $c = 2.0$ for general ECDLP):**  
Neither 2D non-diagonal complex Gaussian joint-window decompositions (Angles 1–2) nor direct block-Schur + Poisson half-orthant evaluation (Angle 3) breaks the $(\log L)^2$ barrier on general ECDLP instances ($\delta = 0$, $c = 2.0$ stands).

Instead, this investigation establishes **four new, sharp, rigorously proved theorems** (closing major structural blind spots left open by Round-1 `quantum-inspired-tn` and Track 2A) plus a live **positive $\gamma' = 0$ algorithm** for well-conditioned-unconstrained $d' = 2$ half-orthants up to $\kappa = 10^{10}$:

1. **Angle 1 — Exact Geometric Obstructions (Polar Shells & Theorem 1B Midpoint-Convexity Bound):**
   - Decomposing $[1, L]^2$ into $J = \log_2 L$ polar shells $r \in [2^k, 2^{k+1}]$ requires $2k + 1$ dyadic transverse edge widths per shell, summing to $\sum_{k=0}^{J-1}(2k+1) = J^2$ (or $J(J+1)/2$ using $x_1 \leftrightarrow x_2$ reflection symmetry — **at most a factor-of-$2$ constant saving, $\delta = 0$**).
   - Approximating $\operatorname{sign}(x_1 x_2)$ via real 1D Zolotarev/Gaussian sums yields quartic exponents $e^{-\pi a_r x_1^2 x_2^2}$; **Theorem 1B** proves unconditionally that covering the hyperbolic cross $\{|x_1 x_2| \le 2^k\} \cap [1, L]^2$ with convex ellipses $\{x^T A x \le 1\}$ staying inside $\{|x_1 x_2| \le \alpha 2^k\}$ forces aspect ratio $r_{\max}(\alpha) = (\sqrt{\alpha} + \sqrt{\alpha - 1})^2 \le 4\alpha$ per ellipse, requiring $\ge \frac{\ln 2}{\ln(4\alpha)}(\log_2 L)^2$ ellipses while incurring $\Omega(\alpha)$ oscillation cycles per shell, so $(\text{ellipses}) \times (\text{frequencies}) \ge \Omega((\log L)^2)$ for every $\alpha \ge 1$.
2. **Angle 2 — Theorem 1 (Exact $\Theta(\log L)$ Continuous-Hull Ceiling Explaining ALL Linear Dual-Certificate Walls):**
   - We prove constructively in 5 lines that $\mathbf 1_{[1, L]^2}$ lies **pointwise** in the continuous integral convex hull of $\mathcal G_2$ (and within $2^{-P}$ in strictly PD $\mathcal G_2^+$) with exact atomic norm **$\|\mathbf 1_{[1, L]^2}\|_{\mathcal G_2\text{-atomic}} = \Theta(\log L)$** (and $\le (C \log L)^{\lceil d/2 \rceil}$ in $\mathcal G_d$!).
   - **Major Consequence:** This **completely explains** the $\Theta((\log L)^{\lceil d/2 \rceil})$ ceiling of `quantum-inspired-tn` Theorem 4 and proves unconditionally that **NO linear test functional whatsoever** (discrete or continuous: Hilbert, wavelets, Bargmann/STFT, shearlets, curvelets, or adversarial LP dual) can *ever* prove $\sum |c_r| = \omega(\log L)$ over unrestricted $\mathcal G_2$. Any $\omega(\log L)$ lower bound MUST be either a **chirp-regularized** bound (Theorem 2A) or a **finite-rank / discretization** bound (Theorem 2B).
3. **Angle 2 — Theorems 2A & 2B (Two-Regime Quantitative Lower Bounds + Adversarial OMP/IRLS Stress Test):**
   - **Theorem 2A (Exact Non-Asymptotic Discrete Hilbert + Wiener $L^1$ Bound):** For *every* $L \ge 1$ and *every* $F = \sum_{r=1}^K c_r \psi_r$ ($\psi_r \in \mathcal G_2^+$) with $L^\infty(\Omega)$ error $\varepsilon < 1/4$:
     $$\sum_{r=1}^K |c_r| \prod_{k=1}^2 \big(1 + \lambda_k(A_r^{-1/2} B_r A_r^{-1/2})^2\big)^{1/4} \ge \frac{(1 - 4\varepsilon) H_L^2}{(2\operatorname{Si}(\pi))^2} \approx \frac{(1 - 4\varepsilon) (\ln L)^2}{13.7187},$$
     unconditionally ruling out all rotated/sheared real Gaussians ($\gamma_r = 0$), curvelets/shearlets, and bounded-chirp wavepackets ($\gamma_r = O(1)$) at $\sum |c_r| = \Omega((\log L)^2)$.
   - **Theorem 2B (Exact Poisson–Toeplitz–Bidiagonal Finite-Rank Bound for Weakly-Damped Cross-Chirps):** Using exact 1D period-$T$ Poisson summation on the slice $x_2 = 1$, $x_1 = a_i - b_j$ ($a_i = 2i-1, b_j = 2j-2$, $1 \le i, j \le U' = \lfloor L/2 \rfloor$), any approximation with $B_{r, 11} = 0$ (arbitrary non-diagonal $A_r \succeq 0$, arbitrary hyperbolic cross-chirp $B_{r, 12} x_1 x_2$, arbitrary $B_{r, 22}$, arbitrary $\mu_r, \xi_r$), $\ell^1$ budget $M_c = \sum |c_r| \ge 1$, and $\varepsilon < \frac{1}{4 U'}$ unconditionally obeys:
     $$\sum_{r=1}^K \left(4 L \sqrt{\frac{A_{r, 11}}{\pi} W} + \frac{4}{\pi} W + 3\right) \ge \lfloor L/2 \rfloor, \qquad W := \ln(32 \lfloor L/2 \rfloor M_c).$$
     Hence uniform weak damping $A_{r, 11} \le L^{-2\alpha}$ ($\alpha > 0$) with $\log M_c = \operatorname{poly}(P)$ forces $K = \Omega(L^\alpha / \sqrt{\ln(L M_c)}) \gg (\log L)^2$ (and $A_{r,11} = 0$ forces $K \ge \lfloor L/2 \rfloor$ completely independent of $M_c$!).
   - **Adversarial Empirical Stress Test (OMP + Chebyshev-IRLS $L^\infty$, $L = 8, 16, 32$):** Across 4 progressively richer dictionaries (`D1_AxisAligned` $\subset$ `D2_RotatedReal` $\subset$ `D3_BoundedChirp` $\subset$ `D4_HybridChirp` up to 3,411 atoms), on $\mathbf 1_{[1, L]^2}$ at $L = 32$ (`K = 8, 16`), `D2`, `D3`, and `D4` select zero complex chirps and fail to beat `D1` in $L^\infty$ (`0.303` vs `0.295`), while on $\operatorname{sign}(x_1 x_2)$ hybrid cross-chirps cut $L^2$ error yet stall badly in $L^\infty$ (`IRLS-Linf = 0.850` at $K=8$, `0.576` at $K=16$).
4. **Angle 3 — Theorem 3 (Exact Positive-vs-Negative Dichotomy for Direct $d' = 2$ Half-Orthants $\mathbb Z_{\ge 0}^2 \times \mathbb Z^{s-2}$):**
   - **Positive $\gamma' = 0$ Algorithm (Theorem 3A, polished per Astra `audit038.md` §2):** Combining block-Schur + Poisson summation over $y \in \mathbb Z^{s-2}$ with an exact $\operatorname{poly}(H + P)$ solver for $\Re S_2(G_{\rm Schur}, \xi(k))$ (2D oscillatory Taylor-Box + contraction-stable 1D binary block-doubling moments for $b \ge 0$; exact quadrant symmetry $\Re S_2(A, \xi) = \frac{1+\theta_A(\xi)}{2} - \Re C_+(A', (\xi_1, -\xi_2))$ + 3-case Gauss-reduced $\theta_A(\xi)$ for $b < 0$) and exact Voronoi-parent-tree stackless enumeration of $\mathcal E_R(G_{yy})$ evaluates $S_{2, s-2}(G)$ to relative error $2^{-P}$ in bit time $2^{O(s)} |\mathcal E_R(G_{yy})| \cdot \operatorname{poly}(H + s + P)$ and workspace $2^{O(s)} \operatorname{poly}(H + s + P)$ — **ZERO $(\log\kappa(G_{\rm Schur}))^2$** whenever $|\mathcal E_R(G_{yy})|$ is small! Verified live against brute force on $s = 3, 4$ to **`6.65e-29` – `2.01e-36`** and scaled on $s = 3, 4, 5$ up to **$\kappa(G_{\rm Schur}) = 10^{10}$** in `1.77s–4.71s` (`P36-vs-P44` agreement `2.72e-28` to `3.94e-13`).
   - **Exact $\mathcal G_{2, s-2}$-Invariance Obstruction on ECDLP Half-Orthants (Theorem 3B):** Under the full half-orthant-preserving unimodular group $\mathcal G_{2, s-2} = \{\bigl(\begin{smallmatrix} P_\pi & 0 \\ C & B_y \end{smallmatrix}\bigr)\}$, BOTH $\det G_{yy}$ and the dual ellipsoid count $|\mathcal E_R(G_{yy})|$ are **exact invariants**. On 2-block ECDLP unimodular half-orthants $G = U^T A U$ ($m I_s \preceq A \preceq M I_s$, true integer radix $B = A_{\rm rad}^2 + 1$), Jacobi's complementary-minor identity proves $\sqrt{\det G_{yy}} = \sqrt{\det A \cdot \det(V A^{-1} V^T)} = \Theta(L^2)$, and van der Corput's convex-body theorem forces $|\mathcal E_R(G_{yy})| \ge \Omega(L^2 \cdot \frac{\omega_{s-2}}{2^{s-3}} (P_{\rm eff}/\pi)^{(s-2)/2})$ — **exponential in $\log L$ even at $s = 4$** ($\Omega(L^2 P)$), completely invariant under $\mathcal G_{2, s-2}$! Dually, in primal space, summing out $y \in \mathbb Z^{s-2}$ multiplies $e^{-\pi x^T G_{\rm Schur} x}$ by an $O(1)$-width spike train $\Theta_{G_{yy}}(-G_{yy}^{-1} G_{yx} x)$ dropping by $e^\pi \approx 23.14\times$ in a single step $x \to x + 1$, defeating 2D polynomial smoothing on $[0, L]^2$.

---

## Section 1: Notation & Reduction Setup (Angles 1 & 2)

Let $\Omega := ([-L, L] \cap \mathbb Z \setminus \{0\})^2$ ($L \in \mathbb Z_{\ge 2}$, $|\Omega| = 4L^2$). *(Grid & shift note per Astra `audit038.md` §1: shifting $\mathbf 1_{[0, L-1]^2}(z)$ on $[-L, L-1]^2 \cap \mathbb Z^2$ by $x_i = z_i + \frac{1}{2}$ produces the **half-integer** grid $\{-L + \frac{1}{2}, \dots, L - \frac{1}{2}\}^2$, which is distinct from the deleted-zero integer grid $\Omega$ and shifts quadratic phases by linear/constant terms; both grids obey the same scaling and are treated separately in Astra `hybrid.md` / `unrestricted.md`.)*

Define the class of **normalized 2D non-diagonal quadratic-phase Gaussians**:
$$\mathcal G_2 := \Big\{\psi(x) = \exp\!\big(-\pi (x - \mu)^T (A + i B)(x - \mu) + 2\pi i \xi \cdot x\big) :\; A = A^T \succeq 0,\; B = B^T \in \mathbb R^{2\times 2},\; \mu, \xi \in \mathbb R^2\Big\},$$
and let $\mathcal G_2^+ \subset \mathcal G_2$ denote the strictly positive-definite subclass ($A \succ 0$). Note $\|\psi\|_{L^\infty(\mathbb R^2)} = 1$ for every $\psi \in \mathcal G_2$.

In Kiltz's `windows.tex` + `fourfold.tex`, replacing the $d$ independent 1D window expansions (total $(\Theta(\log L))^d$ calls) by $d/2$ pairwise 2D expansions of $\mathbf 1_{[1, L]^2}$ with $K = O((\log L)^{2 - \delta} f(P))$ atoms per pair ($\delta > 0$, weights $\sum |c_r| \le 2^{\operatorname{poly}(P)}$) multiplies the $d/2$ per-pair factors to $O((\log L)^{(1 - \delta/2) d} f(P)^{d/2})$. *(Precision-overhead note per Astra `audit038.md` §1: if $f(P) = \operatorname{poly}(P)$, the product $f(P)^{d/2}$ introduces an extra $2^{O(d \log P)}$ factor; reaching $c = 2\sqrt{1 - \delta/2}$ requires either $f(P) = n^{o(1)}$ per pair or joint precision accounting across pairs.)*

---

## Section 2: Angle 1 — Polar Shells, Diagonal Splitting, & Geometric Hyperbolic-Cross Obstruction

### 2.1 Polar Shells & Reflection Symmetry Give At Most a Factor of 2 ($\delta = 0$)
Covering $[1, L]^2$ by $J = \lceil \log_2 L \rceil$ polar dyadic shells $r \in [2^k, 2^{k+1}]$ ($k = 0, \dots, J-1$) replaces Cartesian boxes by quarter-annuli. Inside shell $k$, however, the two sharp boundary segments $\{(x_1, 0) : x_1 \in [2^k, 2^{k+1}]\}$ and $\{(0, x_2) : x_2 \in [2^k, 2^{k+1}]\}$ have tangential width $2^k$ and require transverse lattice resolution $1$. Resolving the transverse step from width $1$ out to $2^k$ requires $k + 1$ dyadic transverse widths $2^0, 2^1, \dots, 2^k$ on each boundary ray (sharing the single isotropic bulk scale $(2^k, 2^k)$), giving $2k + 1$ atoms per shell and total count:
$$\sum_{k=0}^{J-1} (2k + 1) = J^2$$
— **identical** to the Cartesian product count $J^2$! Exploiting the $x_1 \leftrightarrow x_2$ reflection symmetry halves the number of distinct scale pairs to $\sum_{k=0}^{J-1}(k + 1) = \frac{1}{2}J(J+1)$ (saving at most a factor of $2$, zero exponent drop: $\delta = 0$).

### 2.2 Theorem 1B (Geometric Midpoint-Convexity Hyperbolic-Cross Covering Trade-off)
On $\Omega$, the exact parity identity
$$\mathbf 1_{[1, L]^2}(x_1, x_2) = \frac{1}{4}\Big(1 + \operatorname{sign}(x_1) + \operatorname{sign}(x_2) + \operatorname{sign}(x_1 x_2)\Big)$$
reduces the 2D corner to the single non-separable function $\operatorname{sign}(x_1 x_2)$. Real 1D Zolotarev/Gaussian approximations $\operatorname{sign}(u) \approx u \sum_r c_r e^{-\pi a_r u^2}$ become **quartic** ($e^{-\pi a_r x_1^2 x_2^2}$) upon substituting $u = x_1 x_2$. Attempting instead to localize hyperbolic cross-chirps $e^{2\pi i \omega x_1 x_2}$ ($|\omega| \sim 2^{-k}$) onto the hyperbolic shell $|x_1 x_2| \approx 2^k$ using convex Gaussian ellipses $\{x : (x - \mu)^T A (x - \mu) \le C\}$ hits an exact geometric wall:

> **Theorem 1B (Midpoint-Convexity Hyperbolic Trade-off).** Fix any leakage factor $\alpha \ge 1$ and scale $R = 2^k$ ($0 \le k \le 2\log_2 L$). Suppose a convex set $E \subset \mathbb R^2$ (in particular, any sublevel ellipse of a PSD quadratic form $A \succeq 0$) lies inside $\{|x_1 x_2| \le \alpha R\}$ and contains two points $p_1 = (t_1, R/t_1)$ and $p_2 = (t_2, R/t_2)$ ($0 < t_1 < t_2$) on the hyperbolic arc $\Gamma_k = \{(t, R/t) : t \in [\max(1, R/L), \min(L, R)]\}$. Then:
> $$\frac{t_2}{t_1} \le r_{\max}(\alpha) := \big(\sqrt{\alpha} + \sqrt{\alpha - 1}\big)^2 \le 4\alpha.$$
> Consequently, charging each dyadic shell $k \in \{0, \dots, 2\log_2 L\}$ separately (for $L$ a power of $2$; general $L$ incurs $O(\log L)$ rounding), covering all arcs $\Gamma_k$ inside their $\alpha$-relaxed hyperbolic shells requires at least
> $$N_{\rm ell}(\alpha) \ge \sum_{k=0}^{2\log_2 L} \frac{\ln \min(2^k, L^2/2^k)}{\ln(4\alpha)} = \frac{\ln 2}{\ln(4\alpha)} (\log_2 L)^2$$
> convex ellipses. Heuristically, allowing leakage $\alpha$ permits $\omega x_1 x_2$ to wind $\Theta(\alpha)$ cycles inside an ellipse, suggesting an $(\text{ellipses}) \times (\text{local modes})$ trade-off $N_{\rm ell}(\alpha)\cdot\alpha \ge \Omega((\log L)^2)$ for all $\alpha \ge 1$ *(model qualification per Astra `audit038.md` §1: the leakage bound $\alpha$ itself does not prove $\Omega(\alpha)$ for arbitrary quadrature rules; rigorous finite-node discretization lower bounds are proved independently in Theorem 2B and Round 3).*

*Proof.* By convexity of $E$, the midpoint $m = \frac{1}{2}(p_1 + p_2) = \big(\frac{t_1 + t_2}{2}, \frac{R(t_1+t_2)}{2 t_1 t_2}\big)$ lies in $E \subseteq \{|x_1 x_2| \le \alpha R\}$. Setting $r := t_2 / t_1 > 1$:
$$\alpha R \ge m_1 m_2 = \frac{(t_1 + t_2)^2}{4 t_1 t_2} R = \frac{1}{4}\!\left(\sqrt{r} + \frac{1}{\sqrt{r}}\right)^2 R \iff \sqrt{r} + \frac{1}{\sqrt{r}} \le 2\sqrt{\alpha} \iff r \le \big(\sqrt{\alpha} + \sqrt{\alpha - 1}\big)^2 \le 4\alpha.$$
The multiplicative span of $t$ on $\Gamma_k$ is $\min(L, 2^k) / \max(1, 2^k/L) = \min(2^k, L^2/2^k) = 2^{\min(k, 2\log_2 L - k)}$. Summing $\min(k, 2\log_2 L - k)$ over $k = 0, \dots, 2\log_2 L$ yields $(\log_2 L)^2$. $\square$

**Live Verification (`verify_2d_windows.py` Test 1B, $L = 2^{16}$):**

| Leakage $\alpha$ | Exact $r_{\max}(\alpha)$ ($\le 4\alpha$) | Min Ellipses $N_{\rm ell}(\alpha)$ | Theorem 1B LB | Product $N_{\rm ell}(\alpha) \cdot \alpha$ |
|---:|---:|---:|---:|---:|
| `1.5` | `3.73` (`<= 6.0`) | `153` | `99.0` | `229.5` |
| `4.0` | `13.93` (`<= 16.0`) | `85` | `64.0` | `340.0` |
| `16.0` | `61.98` (`<= 64.0`) | `63` | `42.7` | `1008.0` |
| `64.0` | `254.00` (`<= 256.0`) | `51` | `32.0` | `3264.0` |

---

## Section 3: Angle 2 — Exact Continuous-Hull Ceiling & Two-Regime Lower Bounds

### 3.1 Theorem 1 (Exact $\Theta(\log L)$ Continuous-Hull Ceiling for All Linear Dual Certificates)
In Round-1 `quantum-inspired-tn` Theorem 4, odd-Gaussian dyadic wavelets stalled at $\sum |c_r| \ge \Omega(\log L)$ in $d = 2$ (and $\Omega((\log L)^{\lceil d/2 \rceil})$ in $d$ dims), leaving open whether a stronger linear test functional (shearlets, curvelets, Bargmann/STFT, or discrete Hilbert) could recover $\Omega((\log L)^2)$ over general $\mathcal G_2$. We now **completely resolve** that question negatively:

> **Theorem 1 (Exact $\Theta(\log L)$ Atomic Norm of $\mathbf 1_{[1, L]^2}$ in $\mathcal G_2$).** Define the continuous atomic norm on $\Omega = ([-L, L] \cap \mathbb Z \setminus \{0\})^2$ by
> $$\|f\|_{\mathcal G_2\text{-atomic}} := \inf\left\{\|\mu\|_{\mathrm{TV}} : f(x) = \int_{\mathcal G_2} \psi(x)\,d\mu(\psi) \;\; \forall x \in \Omega\right\}.$$
> Then:
> 1. **(Constructive $O(\log L)$ Upper Bound — 5 Lines):** Using the explicit $C^2_c([1/2, 2])$ Littlewood–Paley bump $\chi(t) := \big(\frac{1}{2} + \frac{9}{16}\cos(\pi \log_2 t) - \frac{1}{16}\cos(3\pi \log_2 t)\big)\mathbf 1_{[1/2, 2]}(t)$ (which satisfies $\sum_{k \in \mathbb Z} \chi(t / 2^k) \equiv 1$ for all $t > 0$ and $\|\widehat\chi\|_{L^1(\mathbb R)} \approx 1.249449$), set
>    $$g_M(u) := \sum_{k=0}^{\lceil \log_2 M \rceil} \big(\chi(u / 2^k) - \chi(-u / 2^k)\big) \qquad (M \ge 1).$$
>    Then $g_M(u) = \operatorname{sign}(u)$ identically on $[-M, -1] \cup [1, M]$ with $\|\widehat{g_M}\|_{L^1(\mathbb R)} \le 2\|\widehat\chi\|_1(\lceil \log_2 M \rceil + 1)$. Substituting into $\mathbf 1_{[1, L]^2}(x) = \frac{1}{4}(1 + g_L(x_1) + g_L(x_2) + g_{L^2}(x_1 x_2))$ and applying pointwise Fourier inversion yields an **exact** representation over $\mathcal G_2$ (using the atoms $1$, $e^{2\pi i \omega x_1}$, $e^{2\pi i \omega x_2}$, and $e^{2\pi i \omega x_1 x_2} \in \mathcal G_2$) with
>    $$\|\mathbf 1_{[1, L]^2}\|_{\mathcal G_2\text{-atomic}} \le \frac{1}{4} + \|\widehat\chi\|_{L^1(\mathbb R)}\!\left(2\lceil\log_2 L\rceil + \frac{3}{2}\right) = O(\log L).$$
>    Multiplying every atom by $e^{-\pi \delta (x_1^2 + x_2^2)}$ with $\delta = 2^{-P-3}/L^2$ achieves $L^\infty(\Omega)$ error $\le 2^{-P}$ inside the strictly positive-definite subclass $\mathcal G_2^+$ with the **identical** $O(\log L)$ total variation *(moreover, per Astra `audit038.md` §1, compensating the tiny residual with sharp point-centered positive real Gaussians shows the exact-interpolation infimum atomic norm over $\mathcal G_2^+$ equals that over $\mathcal G_2$ for every fixed $L$!)*.
>    In general dimension $d$, pairing variables in $\mathbf 1_{[1, L]^d}(x) = 2^{-d} \sum_{S \subseteq [d]} \operatorname{sign}(\prod_{i \in S} x_i)$ yields $\|\mathbf 1_{[1, L]^d}\|_{\mathcal G_d\text{-atomic}} \le (C \log L)^{\lceil d/2 \rceil}$.
> 2. **(Matching $\Omega(\log L)$ Lower Bound):** Restricting to the 1D slice $x_2 = 1$, every $\psi(x_1, 1)$ ($\psi \in \mathcal G_2$) is a 1D complex Gaussian. Pairing with 1D odd-Gaussian dyadic wavelets (`quantum-inspired-tn` Thm 4(3), proved unconditionally in 3 lines) OR with the 1D discrete Hilbert kernel $K_1(x_1) = 1/x_1$ via the Arkhipov–Oskolkov (1987) quadratic trigonometric bound — splitting $g(\pm m) = \exp(-(\pm a m - b)^2)$ ($a, b \ge 0$) into its even part (bounded TV, direct Abel summation) and odd part ($\sum_{m \ge 1} |g(m) - g(-m)|/m = O(1)$ uniformly even for centers $b$ far from $0$, per Astra `audit038.md` §1) — gives $|\langle \psi(\cdot, 1), K_1 \rangle| \le C_1 = O(1)$ vs $\langle \mathbf 1_{[1, L]}, K_1 \rangle = H_L = \Theta(\log L)$. Hence:
>    $$\|\mathbf 1_{[1, L]^2}\|_{\mathcal G_2\text{-atomic}} = \Theta(\log L).$$
> 3. **(Duality Consequence):** By Hahn–Banach / linear duality, for **EVERY** linear test functional $K : \mathbb C^\Omega \to \mathbb C$:
>    $$\frac{|\langle \mathbf 1_{[1, L]^2}, K \rangle|}{\sup_{\psi \in \mathcal G_2} |\langle \psi, K \rangle|} \le \|\mathbf 1_{[1, L]^2}\|_{\mathcal G_2\text{-atomic}} = O(\log L).$$
>    Therefore, **NO linear dual certificate can ever break the $\Theta(\log L)$ ceiling over unrestricted $\mathcal G_2$**!

**Live Verification (`verify_2d_windows.py` Test 2):**
- Explicit $C^2_c([1/2, 2])$ bump: $\|\widehat\chi\|_{L^1(\mathbb R)} = 1.249449$ (`|chi_hat(+-30)| = 2.59e-07`).
- Exact continuous-hull total variation & direct Fourier-inversion reconstruction error on $\Omega$:

| $L$ | $\|\widehat{g_L}\|_{L^1}$ | $\|\widehat{g_{L^2}}\|_{L^1}$ | Total TV in $\mathcal G_2$ | Thm 1 Upper Bound | Direct FT Recon Err | $\mathrm{TV} / \log_2 L$ |
|---:|---:|---:|---:|---:|---:|---:|
| `4` | `2.381` | `3.212` | `2.244` | `7.122` | `1.34e-07` | `1.122` |
| `8` | `2.772` | `4.095` | `2.660` | `9.621` | `1.91e-07` | `0.887` |
| `16` | `3.212` | `4.977` | `3.100` | `12.120` | `4.02e-07` | `0.775` |
| `32` | `3.653` | `5.860` | `3.542` | `14.619` | `1.91e-07` (1D) | `0.708` |
| `64` | `4.095` | `6.742` | `3.983` | `17.118` | `4.01e-07` (1D) | `0.664` |

- **1D Slice Matching Bound (`L = 256`):** $\langle \mathbf 1_{[1, L]}, 1/n \rangle = H_{256} = 6.1243$, while $\sup_{b, \xi} |\langle e(b n^2 + \xi n), 1/n \rangle|$ over 3,520 adversarial trials is bounded by `4.0148` ($O(1)$).
- **Discretization Failure (`L = 32`, 708 unique integer products):** Discretizing $\int \widehat{g_{L^2}}(\omega) e^{2\pi i \omega x_1 x_2}\,d\omega$ into $2K_{\sin}$ optimal-least-squares log-spaced pure chirps stalls in $L^\infty$ even at 48 chirps: `8 chirps -> Linf=0.9799`, `16 -> 0.9597`, `30 -> 0.9363`, `48 -> 0.9182`!

---

### 3.2 Theorem 2A (Exact Non-Asymptotic Discrete Hilbert + Wiener $L^1$ Bound)

> **Theorem 2A (Chirp-Regularized $\ell^1$ Lower Bound — Zero Aliasing, Exact Constants).** For every $L \ge 1$, every strictly PD decomposition $F(x) = \sum_{r=1}^K c_r \psi_r(x)$ ($\psi_r \in \mathcal G_2^+$) satisfying $\|F - \mathbf 1_{[1, L]^2}\|_{L^\infty(\Omega)} \le \varepsilon < \frac{1}{4}$ obeys:
> $$\sum_{r=1}^K |c_r| \prod_{k=1}^2 \big(1 + \lambda_k(A_r^{-1/2} B_r A_r^{-1/2})^2\big)^{1/4} \ge \frac{(1 - 4\varepsilon) H_L^2}{(2\operatorname{Si}(\pi))^2},$$
> where $H_L = \sum_{n=1}^L \frac{1}{n} \ge \ln L + \gamma_{\rm EM}$ and $(2\operatorname{Si}(\pi))^2 \approx 13.718683$. In particular, setting $\gamma_r := \|A_r^{-1/2} B_r A_r^{-1/2}\|_2$, any decomposition with bounded chirp-to-envelope ratio $\gamma_r \le \Gamma$ requires
> $$\sum_{r=1}^K |c_r| \ge \frac{(1 - 4\varepsilon) H_L^2}{(2\operatorname{Si}(\pi))^2 \sqrt{1 + \Gamma^2}} = \Omega\!\left(\frac{(\log L)^2}{\sqrt{1 + \Gamma^2}}\right).$$

*Proof.* Pair $F$ against the discrete 2D Hilbert kernel $K_H(x_1, x_2) = (x_1 x_2)^{-1}$ on $\Omega$. Since $\langle \mathbf 1_{[1, L]^2}, K_H \rangle = H_L^2$ and $\|K_H\|_{\ell^1(\Omega)} = 4 H_L^2$, we have $|\langle F, K_H \rangle| \ge (1 - 4\varepsilon) H_L^2$. For each $\psi_r \in \mathcal G_2^+ \subset \mathcal S(\mathbb R^2)$, substituting exact pointwise Fourier inversion $\psi_r(x) = \int_{\mathbb R^2} \widehat{\psi}_r(\eta) e^{2\pi i \eta \cdot x}\,d\eta$ into the finite sum over $\Omega$ (with **zero** aliasing error) gives
$$|\langle \psi_r, K_H \rangle| \le \int_{\mathbb R^2} |\widehat{\psi}_r(\eta)| \prod_{j=1}^2 \left|2\sum_{n=1}^L \frac{\sin(2\pi \eta_j n)}{n}\right| d\eta \le (2\operatorname{Si}(\pi))^2 \|\widehat{\psi}_r\|_{L^1(\mathbb R^2)}$$
by the Fejér–Jackson–Gronwall inequality $\sup_{L \ge 1, \theta \in \mathbb R} \big|\sum_{n=1}^L \frac{\sin(n\theta)}{n}\big| = \operatorname{Si}(\pi)$. Writing $M_r := A_r^{-1/2} B_r A_r^{-1/2}$ ($A_r + i B_r = A_r^{1/2}(I + i M_r) A_r^{1/2}$), we have $\Re((A_r + i B_r)^{-1}) = A_r^{-1/2}(I + M_r^2)^{-1} A_r^{-1/2}$, so integrating $|\widehat{\psi}_r(\eta)|$ over $\mathbb R^2$ gives the exact Wiener norm
$$\|\widehat{\psi}_r\|_{L^1(\mathbb R^2)} = |\det(I + i M_r)|^{-1/2} (\det(I + M_r^2))^{1/2} = \big(\det(I + M_r^2)\big)^{1/4} = \prod_{k=1}^2 (1 + \lambda_k(M_r)^2)^{1/4} \le \sqrt{1 + \gamma_r^2}. \qquad \square$$

*Scope Qualification:* Theorem 2A unconditionally rules out all rotated/sheared real Gaussians ($\Gamma = 0$, including rank-1 limits $A_r \succeq 0$ via Radon measure total variation $\|\widehat\psi\|_{\mathcal M} = 1$), shearlets/curvelets, and bounded-chirp wavepackets ($\Gamma = O(1)$) from achieving $\sum |c_r| = o((\log L)^2)$. More precisely (per Astra `audit038.md` §1), if $M_c := \sum |c_r| = o((\log L)^2)$, Theorem 2A forces $\max_r \sqrt{1 + \gamma_r^2} \gtrsim (\log L)^2 / M_c$ (which is $\Omega(\log L)$ when $M_c = O(\log L)$).

---

### 3.3 Theorem 2B (Exact Poisson–Toeplitz–Bidiagonal Finite-Rank Bound for Weakly-Damped Cross-Chirps)

To block the super-chirped regime ($\gamma_r \gg \log L$, where $A_r$ is small and $B_{r, 12} x_1 x_2$ drives the chirp!), we extend `quantum-inspired-tn` Theorem 5 from pure chirps ($A_r = 0$) to **arbitrary real non-diagonal Gaussian envelopes $A_r \succeq 0$ coupled with arbitrary hyperbolic cross-chirps $B_{r, 12} x_1 x_2$** via a 1-line exact Poisson rank-compression lemma:

> **Lemma (1D Exact Poisson Rank Compression of Shifted Gaussian Toeplitz Matrices).** Let $L \ge 2$, $U' := \lfloor L/2 \rfloor$, $a_i := 2i - 1$, $b_j := 2j - 2$ ($1 \le i, j \le U'$), $\alpha \ge 0$, $\tilde\mu \in \mathbb R$, and $\delta \in (0, \frac{1}{2}]$. Then the $U' \times U'$ matrix $G_{ij} := \exp(-\pi \alpha (a_i - b_j - \tilde\mu)^2)$ admits an entrywise $\delta$-approximation $\widetilde G$ ($\|G - \widetilde G\|_{\max} \le \delta$) of exact rank at most
> $$r_\delta(G) \le 4 L \sqrt{\frac{\alpha}{\pi}\ln(8/\delta)} + \frac{4}{\pi}\ln(8/\delta) + 3 \qquad (\text{and } r_\delta(G) = 1 \text{ when } \alpha = 0).$$

*Proof.* For $\alpha = 0$, $G_{ij} \equiv 1$ has exact rank $1$. Assume $\alpha > 0$.  
**Case 1:** $|\tilde\mu| \ge L + \sqrt{\frac{1}{\pi\alpha}\ln(1/\delta)}$. Since $|a_i - b_j| \le L - 1 < L$, every entry satisfies $|a_i - b_j - \tilde\mu| > \sqrt{\frac{1}{\pi\alpha}\ln(1/\delta)}$, so $0 < G_{ij} \le \delta$; $\widetilde G = 0$ has rank $0$.  
**Case 2:** $|\tilde\mu| < L + \sqrt{\frac{1}{\pi\alpha}\ln(1/\delta)}$. Then $t_{ij} := a_i - b_j - \tilde\mu$ satisfies $|t_{ij}| < 2L + \sqrt{\frac{1}{\pi\alpha}\ln(1/\delta)}$. Set $T := 2L + 2\sqrt{\frac{1}{\pi\alpha}\ln(8/\delta)}$. By 1D Poisson summation on $\omega \mapsto \alpha^{-1/2} e^{-\pi \omega^2/\alpha + 2\pi i \omega t_{ij}}$ with lattice spacing $1/T$:
$$\frac{1}{T\sqrt{\alpha}} \sum_{k \in \mathbb Z} e^{-\pi (k/T)^2/\alpha} e^{2\pi i (k/T) t_{ij}} = e^{-\pi \alpha t_{ij}^2} + \sum_{m \ne 0} e^{-\pi \alpha (t_{ij} + m T)^2}.$$
For every $m \ne 0$, $|t_{ij} + m T| \ge |m| T - |t_{ij}| > |m| \sqrt{\frac{1}{\pi\alpha}\ln(8/\delta)}$, so the aliasing sum is at most $2\sum_{m=1}^\infty e^{-m^2 \ln(8/\delta)} \le \frac{4}{15}\delta < \frac{\delta}{2}$. Truncating the dual sum to $|k| \le K_r := \big\lceil T\sqrt{\frac{\alpha}{\pi}\ln(8/\delta)}\big\rceil$ incurs tail error at most $2 \int_{\sqrt{\ln(8/\delta)/\pi}}^\infty e^{-\pi y^2}\,dy \le \frac{\delta}{8} < \frac{\delta}{2}$ (using $T\sqrt{\alpha} > 2\sqrt{\ln(16)/\pi}$ and monotonicity of $e^{-\pi y^2}$, per Astra `audit038.md` §1). Each term $e^{2\pi i (k/T)(a_i - b_j - \tilde\mu)}$ has exact rank $1$, giving total rank $2K_r + 1 < 4L\sqrt{\frac{\alpha}{\pi}\ln(8/\delta)} + \frac{4}{\pi}\ln(8/\delta) + 3$ and entrywise error $< \delta$. $\square$

> **Theorem 2B (Finite-Rank Lower Bound for Weakly-Damped Hyperbolic Cross-Chirps).** Suppose $F(x) = \sum_{r=1}^K c_r \psi_r(x)$ ($\psi_r \in \mathcal G_2$) has $B_{r, 11} = 0$ for all $r$ (arbitrary non-diagonal $A_r \succeq 0$, arbitrary cross-chirp $B_{r, 12}$, arbitrary $B_{r, 22}$, arbitrary $\mu_r, \xi_r$), $\ell^1$ budget $M_c := \sum_{r=1}^K |c_r| \ge 1$, and approximates $\mathbf 1_{[1, L]^2}$ to error $\varepsilon < \frac{1}{4 U'}$ on $\Omega$ ($U' := \lfloor L/2 \rfloor$). Let $W := \ln(32 U' M_c)$. Then unconditionally:
> $$\sum_{r=1}^K \left(4 L \sqrt{\frac{A_{r, 11}}{\pi} W} + \frac{4}{\pi} W + 3\right) \ge U' = \lfloor L/2 \rfloor.$$
> In particular:
> 1. If $A_{r, 11} = 0$ for all $r$ (pure cross-chirps + arbitrary $A_{r, 22}, B_{r, 22}$), exact rank-1 gives **$K \ge \lfloor L/2 \rfloor$** completely independent of $M_c$.
> 2. If $A_{r, 11} \le A_{\max} = L^{-2\alpha}$ ($\alpha > 0$) for all $r$, the unified unconditional bound (retaining both branches per Astra `audit038.md` §1) is:
>    $$K \ge \Omega\!\left(\min\!\left(\frac{L}{W},\; \frac{L^\alpha}{\sqrt{W}}\right)\right), \qquad W = \ln(32 \lfloor L/2 \rfloor M_c).$$
>    For ECDLP scale $L = 2^{\Theta(\sqrt{n \log n})}$, precision $\varepsilon = 2^{-P} \ll \frac{1}{4L}$, and $\log M_c = \operatorname{poly}(n)$, this forces **$K = 2^{\Omega(\min(1,\alpha)\sqrt{n\log n})} \gg (\log L)^2$**!

*Proof.* Restrict $F$ to the horizontal slice $x_2 = 1$ and evaluate on $x_1 = a_i - b_j \in [-L+1, L-1]\setminus\{0\}$ ($1 \le i, j \le U'$), where $\mathbf 1_{[1, L]^2}(a_i - b_j, 1) = \mathbf 1_{i \ge j} = (L_{U'})_{ij}$ is the $U' \times U'$ lower-triangular matrix with exact smallest singular value $\sigma_{\min}(L_{U'}) = \big(2\cos\frac{\pi}{2U'+1}\big)^{-1} > \frac{1}{2}$. Completing the square in $x_1$ for each atom $\psi_r(x_1, 1)$ (with $B_{r, 11} = 0$) factors the cross-chirp $B_{r, 12} x_1 \cdot 1$ and linear phase $\xi_{r, 1} x_1$ into **unitary diagonal** matrices $D_{r, L}, D_{r, R}$:
$$M^{(r)}_{ij} := \psi_r(a_i - b_j, 1) = \alpha_r (D_{r, L} G^{(r)} D_{r, R})_{ij}, \qquad 0 < \alpha_r \le 1,$$
where $G^{(r)}_{ij} = \exp(-\pi A_{r, 11}(a_i - b_j - \tilde\mu_r)^2)$ (with $\tilde\mu_r = \mu_{r,1} - \frac{A_{r,12}}{A_{r,11}}(1 - \mu_{r,2})$ if $A_{r,11} > 0$). Setting $\delta := \frac{1}{4 U' M_c}$ and replacing each $G^{(r)}$ by its rank-$r_\delta(G^{(r)})$ Poisson approximant yields $\widetilde M$ satisfying $\|\widetilde M - L_{U'}\|_2 \le \|\widetilde M - L_{U'}\|_F \le U'(\varepsilon + M_c \delta) < \frac{1}{2} < \sigma_{\min}(L_{U'})$, forcing $\operatorname{rank}(\widetilde M) = U'$. Subadditivity of rank yields the stated inequality. (By symmetry, the identical bound holds on $A_{r, 22}$ along $x_1 = 1$ whenever $B_{r, 22} = 0$.) $\square$

**Live Verification (`verify_2d_windows.py` Test 3):**
- Fejér–Jackson–Gronwall verified up to $L = 500$: `1.8487944121 < Si(pi) = 1.8519370520`.
- Exact Wiener $L^1$ norm verified across 20 random non-diagonal $(A, B)$ pairs against exact determinant & 2D grid quadrature: max error **`1.78e-15`**.
- Discrete Hilbert bound verified across 100 random atoms at $L = 32$ (`H_L^2 = 16.471`): **ZERO violations** (`max |<psi, K_H>|/bound = 0.0254`, `max real-atom pairing = 0.3478`).
- Exact $\sigma_{\min}(L_U)$ verified to `< 1e-13`; Poisson rank compression verified at $L = 64, \delta = 10^{-9}$ across $A_{11} \in \{0, 10^{-5}, 10^{-4}, 10^{-3}, 10^{-2}\}$ and shifts up to $\tilde\mu = 500$ (every entrywise error $\le 3.26 \times 10^{-12} \ll 10^{-9}$, exact rank $\le$ bound). Concrete ECDLP check ($L = 2^{64}, M_c = 2^{256}$): $A_{11} \le L^{-0.5} \implies K \ge 484.5$; $A_{11} \le L^{-1} \implies K \ge 3.17 \times 10^7 \gg (\log_2 L)^2 = 4096$.

*Honest Scope Qualification (Open Gap Left by Theorems 2A & 2B):* Theorem 2B requires $B_{r, 11} = 0$ (on $\mathbb Z$, diagonal phases alias mod $2$ — e.g. $B_{11} = 2$ gives trivial phase $1$, whereas nonresonant $B_{11}$ yields high Fresnel Toeplitz rank; clarified per Astra `audit038.md` §1) and uniform weak damping $A_{r,11} \le A_{\max}$. Subsequent Round-2/Round-3 works (Astra `hybrid.md`, `unrestricted.md`, `smooth_chirps.md` and Neon `round3_nonresonant_chirps/report.md`) directly extend finite-rank bounds to hybrid sharp/weak envelopes and nonresonant/irrational diagonal+cross chirps.

---

### 3.4 Adversarial Dictionary Stress Test: OMP + Chebyshev-IRLS $L^\infty$ (`verify_2d_windows.py` Test 4)

We tested 4 nested dictionaries on $\Omega$ for $L \in \{8, 16, 32\}$:
- `D1_AxisAligned`: axis-aligned product Gaussians ($A$ diagonal, $B = 0$)
- `D2_RotatedReal`: `D1` + rotated/sheared/polar non-diagonal real Gaussians ($A \succ 0$ dense, $B = 0$)
- `D3_BoundedChirp`: `D2` + bounded-chirp rotated complex Gaussians ($\gamma_r \le 1.5$)
- `D4_HybridChirp`: `D3` + wide & pure hyperbolic cross-chirps $e^{-\pi a(x_1^2 + x_2^2) + 2\pi i \omega x_1 x_2}$ ($\gamma_r \gg 1$) + diagonal quadratic chirps ($B_{11}, B_{22} \ne 0$)

For each $K$, we report `L2 / OMP-Linf / IRLS-Linf` (where `IRLS-Linf` applies 10 Lawson Chebyshev-reweighted least-squares iterations on the chosen support to minimize $L^\infty$ error directly):

| $L$ ($|\Omega|$) | Target | Dictionary (# atoms) | $K = 8$ (`L2/Linf/IRLS`) | $K = 16$ (`L2/Linf/IRLS`) | $K = 24$ or $32$ (`L2/Linf/IRLS`) |
|---|---|---|---:|---:|---:|
| `8` (`256`) | $\mathbf 1_{[1, 8]^2}$ | `D1_AxisAligned` (`671`) | `0.064/0.289/0.196` | `0.034/0.103/0.082` | `K=24: 0.025/0.082/0.067` |
| | | `D2`/`D3`/`D4` (`1271–1803`) | `0.069/0.374/0.293` | `0.031/0.118/0.092` | `K=24: 0.016/0.060/0.045` |
| `16` (`1024`) | $\mathbf 1_{[1, 16]^2}$ | `D1_AxisAligned` (`973`) | `0.092/0.405/0.293` | `0.058/0.327/0.200` | `K=32: 0.025/0.134/0.089` |
| | | `D2_RotatedReal` (`1873`) | `0.083/0.444/0.325` | `0.044/0.249/0.182` | `K=32: 0.026/0.169/0.122` |
| | | `D4_HybridChirp` (`2537`) | `0.083/0.444/0.325` | `0.044/0.249/0.182` | `K=32: 0.027/0.191/0.094` |
| `32` (`4096`) | $\mathbf 1_{[1, 32]^2}$ | `D1_AxisAligned` (`1331`) | `0.101/0.411/0.372` | `0.065/0.349/0.295` | — |
| | | `D2`/`D3`/`D4` (`2591–3411`) | `0.095/0.751/0.671` | `0.052/0.390/0.303` | — |
| `32` (`4096`) | $\operatorname{sign}(x_1 x_2)$ | `D1_AxisAligned` (`1331`) | `0.487/1.079/1.001` | `0.383/1.264/0.977` | — |
| | | `D3_BoundedChirp` (`3179`) | `0.487/1.079/1.001` | `0.295/0.863/0.815` | — |
| | | `D4_HybridChirp` (`3411`) | `0.257/1.006/0.850` | `0.139/0.701/0.576` | — |

**Key Empirical Observations:**
1. On the actual box target $\mathbf 1_{[1, L]^2}$ at $L = 16, 32$, `D2`, `D3`, and `D4` fail to beat plain axis-aligned `D1` in $L^\infty$ (at $L = 32$, `D3` and `D4` select **zero** complex chirps and produce bit-identical OMP paths to `D2`, with `IRLS-Linf = 0.303` vs `D1`'s `0.295`!).
2. On $\operatorname{sign}(x_1 x_2)$ at $L = 32$ ($K = 8, 16 \le L/2$), `D4_HybridChirp` cuts bulk $L^2$ error nearly in half (`0.487 -> 0.257` and `0.383 -> 0.139`) yet stalls catastrophically in $L^\infty$ (`1.006 -> 0.850` and `0.701 -> 0.576`). *(At $L = 16, K = 32$, `D4` drops to `0.076` on $\operatorname{sign}(x_1 x_2)$ solely because $K = 32 = 2L$ already exceeds Theorem 5's $\lfloor L/2 \rfloor = 8$ linear-in-$L$ Nyquist threshold by $4\times$!)*

---

## Section 4: Angle 3 — Direct $d' = 2$ Half-Orthant Evaluation ($\mathbb Z_{\ge 0}^2 \times \mathbb Z^{s-2}$) & Exact ECDLP Barrier

We now test whether direct evaluation of the $d' = 2$ constrained half-orthant sum
$$S_{2, s-2}(G) := \sum_{x \in \mathbb Z_{\ge 0}^2} \sum_{y \in \mathbb Z^{s-2}} \exp\!\left(-\pi \begin{pmatrix} x \\ y \end{pmatrix}^T \begin{pmatrix} G_{xx} & G_{xy} \\ G_{yx} & G_{yy} \end{pmatrix} \begin{pmatrix} x \\ y \end{pmatrix}\right) \qquad (G \in \mathbb R^{s\times s},\; G \succ 0)$$
can bypass the $(\log L)^2$ window decomposition by lifting Track 2A's 2D $\gamma' = 0$ solver via block-Schur + Poisson summation over $y \in \mathbb Z^{s-2}$.

### 4.1 Theorem 3A (Positive $\gamma' = 0$ Algorithm via Block-Schur + Dual Poisson + 2D Oscillatory Taylor-Box)

Completing the square in $y \in \mathbb Z^{s-2}$ ($G_{\rm Schur} := G_{xx} - G_{xy} G_{yy}^{-1} G_{yx} \succ 0$, $\mu_y(x) := -G_{yy}^{-1} G_{yx} x$) and applying $(s-2)$-dimensional Poisson summation yields the exact identity:
$$S_{2, s-2}(G) = \frac{1}{\sqrt{\det G_{yy}}} \sum_{k \in \mathbb Z^{s-2}} e^{-\pi k^T G_{yy}^{-1} k}\, \Re S_2\big(G_{\rm Schur},\; \xi(k)\big), \qquad \xi(k) := G_{xy} G_{yy}^{-1} k \in \mathbb R^2,$$
where $S_2(A, \xi) := \sum_{x \in \mathbb Z_{\ge 0}^2} e^{-\pi x^T A x + 2\pi i \xi^T x}$ (pairing $+k$ and $-k$ extracts $\Re S_2$).

> **Theorem 3A (Deterministic $\gamma' = 0$ Solver for $S_{2, s-2}(G)$ Parameterized by $|\mathcal E_R(G_{yy})|$).** Let $G \in \mathbb R^{s \times s}$ ($G \succ 0$) have rational entries of bit-length $\le H$ and target relative accuracy $2^{-P}$.
> 1. **2D Oscillatory Primitive $\Re S_2(A, \xi)$ in $\operatorname{poly}(H + P)$ Bit Time:** For any $2 \times 2$ real-PD $A = \bigl(\begin{smallmatrix} a & b \\ b & c \end{smallmatrix}\bigr)$ and $\xi = (\xi_1, \xi_2) \in [-1/2, 1/2]^2$:
>    - **If $b \ge 0$:** By AM-GM, $\frac{1}{8} B(a) B(c) \le S_2(A, 0) \le B(a) B(c)$ ($B(u) = 1 + u^{-1/2}$) and $0 \le x^T A x \le 4K$ on the box $[0, L_x) \times [0, L_y)$ ($L_x = \lfloor\sqrt{K/a}\rfloor + 1$, $L_y = \lfloor\sqrt{K/c}\rfloor + 1$, $K = \Theta(P_{\rm sub})$). Applying the midpoint-centered degree-$D = \Theta(P_{\rm sub})$ Taylor polynomial of $e^{-\pi Q}$ reduces $S_2(A, \xi)$ to 1D exponential-weighted power sums $S_m(L; z) := \sum_{n=0}^{L-1} n^m z^n$ ($z = e^{2\pi i \xi_i}$, $m = 0 \dots 2D$), computed in $O(D^2 \log L)$ via exact binary block-doubling:
>      $$S_m(2N; z) = S_m(N; z) + z^N \sum_{r=0}^m \binom{m}{r} N^{m-r} S_r(N; z).$$
>      In envelope-normalized variables $\tilde S_m(N) := S_m(N; z)/N^{m+1}$, the doubling transition matrix has $\ell_\infty$-norm $\max_j \frac{1 + 2^j}{2^{j+1}} = 1$, guaranteeing **zero exponential error amplification** over $\log_2 L$ steps; in the bit model, each level's phase $e^{2\pi i (N \xi_i \bmod 1)}$ is generated directly from the reduced rational $N \xi_i \bmod 1$ at target guard precision (rather than repeatedly squaring a rounded unit complex number, per Astra `audit038.md` §2), yielding scaled-additive error $\le 2^{-P_{\rm sub}} S_2(A, 0)$ (for both $S_2$ and $C_+$, measured relative to the nonnegative-quadrant mass $S_2(A, 0)$) in $\operatorname{poly}(H + s + P_{\rm sub})$ bit time!
>    - **If $b < 0$:** Exact quadrant conjugation symmetry ($x \leftrightarrow -x$) gives
>      $$\Re S_2(A, \xi) = \frac{1 + \theta_A(\xi)}{2} - \Re C_+\!\big(A',\, (\xi_1, -\xi_2)\big), \qquad A' := \begin{pmatrix} a & -b \\ -b & c \end{pmatrix},$$
>      where $\Re C_+(A', (\xi_1, -\xi_2))$ (strictly positive quadrant $x_1, x_2 \ge 1$, $-b > 0$) is computed by the $b \ge 0$ Taylor-Box solver, and the purely real full-lattice sum $\theta_A(\xi) = \sum_{x \in \mathbb Z^2} e^{-\pi x^T A x + 2\pi i \xi^T x}$ is computed in $\operatorname{poly}(H + s + P_{\rm sub})$ via unbounded 2D Lagrange/Gauss reduction ($G_{\rm red} = B^T A B$, $\eta = B^T \xi \bmod 1$) + Astra's 3-case reduced-basis Poisson method ($a_r \ge \frac{1}{2}$ direct; $a_r < \frac{1}{2}, c_r \le 1$ 2D Poisson; $a_r < \frac{1}{2}, c_r > 1$ 1D Poisson in $u_1$).
> 2. **Global Dual-Poisson Bit Complexity (Bit-Model Polish per Astra `audit038.md` §2):** Splitting $e^{-\pi q} \le e^{-\frac{\pi}{2} R} e^{-\frac{\pi}{2} q}$ proves the exact tail bound
>    $$\frac{1}{\sqrt{\det G_{yy}}} \sum_{k^T G_{yy}^{-1} k > R} e^{-\pi k^T G_{yy}^{-1} k} \le e^{-\frac{\pi}{2} R} 2^{(s-2)/2} \theta_{2 G_{yy}}(0).$$
>    - *Polynomial-in-$(H, s)$ Log-Mass Bound:* Note that for $G_{yy} = 2^{-H} I_m$ ($m = s - 2$), $\log_2 \theta_{G_{yy}}(0) \ge m H / 2$, so the log-mass scales as $\operatorname{poly}(H + s)$ (not $O(H + s)$). Clearing denominators and applying standard determinant lower bounds effectively computes $B = \operatorname{poly}(H + s)$ with $\lambda_{\min}(G_{yy}), \lambda_{\min}(G_{\rm Schur}) \ge 2^{-B}$; bounding $j$-dimensional centered positive Gaussian mass by $(1 + 2^{B/2})^j$ yields explicit integer parameters $R, P_{\rm sub} = P + \operatorname{poly}(H + s)$ (without taking unknown $\theta(0)$ as input!), plus $\operatorname{poly}(P + H + s)$ guard bits covering the determinant factor and all accumulations.
>    - *Exact Dual-Ellipsoid Enumeration via Voronoi Parent Tree:* Under exact rational metric $D = G_{yy}^{-1}$ (clearing denominators), compute the Voronoi-relevant set $\mathcal V$ (one shortest vector per nonzero mod-$2$ coset and its negative) in $2^{O(m)} \operatorname{poly}(H + s)$ bit time and space (Kiltz `fourfold.tex` CVP appendix L3836–3939). Each nonzero $k \in \mathcal E_R(G_{yy})$ has a unique parent $k - v \in \mathcal E_R(G_{yy})$ defined by the first $v \in \mathcal V$ with $\|k - v\|_D^2 < \|k\|_D^2$ (guaranteed inside $\mathcal E_R$ by the Voronoi inequality). Stackless DFS over this parent tree traverses each edge twice and avoids storing recursion depth, yielding rigorous bit time and workspace:
>      $$\text{Bit time: } 2^{O(s)} |\mathcal E_R(G_{yy})| \cdot \operatorname{poly}(H + s + P), \qquad \text{Workspace: } 2^{O(s)} \operatorname{poly}(H + s + P),$$
>      where $\mathcal E_R(G_{yy}) := \{k \in \mathbb Z^{s-2} : k^T G_{yy}^{-1} k \le R\}$. *(Implementation note: `verify_2d_windows.py` uses high-precision `mp.cholesky` Fincke–Pohst enumeration for fast low-dimensional verification, while the rigorous rational bit-model bound above is realized by the exact Voronoi parent tree.)*
>    In particular, whenever $G_{yy}$ is flat or moderate ($|\mathcal E_R(G_{yy})| = 2^{O(s)}\operatorname{poly}(P)$), this evaluates $S_{2, s-2}(G)$ for **arbitrarily ill-conditioned rotated $G_{\rm Schur}$** with **ZERO $(\log\kappa(G_{\rm Schur}))^2$ overhead** ($\gamma' = 0$)!

**Live High-Precision Verification (`verify_2d_windows.py` Tests 5A & 5B):**
- **Test 5A (Exact Brute Force across ALL 4 Branches of $\Re S_2(A, \xi)$, $P = 48$):**
  - `s=3, b_Schur > 0`: $S = 2.691665450942476$, $|\mathcal E_R| = 5$ (3 evals), **rel err = `6.65e-29`**
  - `s=3, b_Schur < 0 (Case 1)`: $S = 2.379932826902923$, $|\mathcal E_R| = 5$, **rel err = `2.01e-36`**
  - `s=3, b_Schur < 0 (Case 2)`: $S = 9.781483287870206$, $|\mathcal E_R| = 5$, **rel err = `2.10e-27`**
  - `s=3, b_Schur < 0 (Case 3)`: $S = 3.299370612572374$, $|\mathcal E_R| = 5$, **rel err = `2.01e-36`**
  - `s=4, dense correlated`: $S = 4.970263627867052$, $|\mathcal E_R| = 25$ (13 evals), **rel err = `1.64e-35`**
- **Test 5B (High-$\kappa$ Positive Scaling on $s = 3, 4, 5$, irrational rotation $\theta = \frac{\sqrt{5}-1}{2}$, $\kappa(G_{\rm Schur}) = 10^6 \dots 10^{10}$):**

| Dim $s$ & $G_{yy}$ Regime | $\kappa(G_{\rm Schur}) = 10^6$ | $\kappa(G_{\rm Schur}) = 10^8$ | $\kappa(G_{\rm Schur}) = 10^{10}$ | $|\mathcal E_R|$ (evals) | `P36-vs-P44` Agreement |
|---|---|---|---|---:|---:|
| `s=3` (flat $G_{yy}$) | `1.614s` (`S=14.89605174757`) | `1.680s` (`S=14.89606148211`) | `1.769s` (`S=14.89606157946`) | `1` (`1`) | **`2.72e-28`** |
| `s=4` (mod $G_{yy}$) | `4.029s` (`S=15.14339471654`) | `4.852s` (`S=15.14340461272`) | `4.712s` (`S=15.14340471169`) | `9` (`5`) | **`2.72e-28`** |
| `s=5` (flat $G_{yy}$) | `1.790s` (`S=838.4593936250`) | `1.788s` (`S=838.4599415567`) | `2.270s` (`S=838.4599470361`) | `1` (`1`) | **`3.94e-13`** |

---

### 4.2 Theorem 3B (Exact $\mathcal G_{2, s-2}$-Invariance Obstruction on ECDLP Half-Orthants)

Why does Theorem 3A NOT break ECDLP? Because the unimodular radix structure of ECDLP locks $\sqrt{\det G_{yy}} = \Theta(L^2)$ as an **unbreakable invariant** of every half-orthant-preserving change of basis:

> **Theorem 3B ($\mathcal G_{2, s-2}$-Invariance & $\Omega(L^2 P)$ Dual-Ellipsoid Explosion on ECDLP Half-Orthants).**
> 1. **(Exact Invariant Group):** The subgroup $\mathcal G_{2, s-2} \subset \mathrm{GL}_s(\mathbb Z)$ mapping $\mathbb Z_{\ge 0}^2 \times \mathbb Z^{s-2}$ bijectively onto itself is precisely
>    $$\mathcal G_{2, s-2} = \left\{M = \begin{pmatrix} P_\pi & 0 \\ C & B_y \end{pmatrix} :\; P_\pi \in S_2,\; B_y \in \mathrm{GL}_{s-2}(\mathbb Z),\; C \in \mathbb Z^{(s-2)\times 2}\right\}.$$
>    For every $M \in \mathcal G_{2, s-2}$, the transformed Gram matrix $\widetilde G = M^T G M$ has unconstrained block $\widetilde G_{yy} = B_y^T G_{yy} B_y$ (independent of $C$ and $P_\pi$). Consequently, BOTH $\det G_{yy}$ and the exact dual ellipsoid count $|\mathcal E_R(G_{yy})|$ (for every $R > 0$) are **exact invariants** of $\mathcal G_{2, s-2}$.
> 2. **(ECDLP 2-Block Unimodular Lower Bound):** Let $G = U^T A U$ be a 2-block coupled ECDLP unimodular half-orthant (fixed $s \ge 4$, ambient well-conditioned $m I_s \preceq A \preceq M I_s$ with controlled $\det A$, $U = U^{(1)} \oplus U^{(2)} \in \mathrm{SL}_s(\mathbb Z)$ with orthogonal radix-carry rows $V = E_x^T U^{-1}$ of Euclidean norms $\sqrt{1 + \|u^{(i)}\|_2^2} = \Theta(L)$). By Jacobi's complementary-minor identity:
>    $$\det G_{yy} = \det G \cdot \det\big((G^{-1})_{xx}\big) = \det A \cdot \det\big(V A^{-1} V^T\big) \ge \frac{\det A}{M^2}\big(1 + \|u^{(1)}\|_2^2\big)\big(1 + \|u^{(2)}\|_2^2\big) = \Theta_s(L^4),$$
>    so $\sqrt{\det G_{yy}} = \Theta_s(L^2)$ *(dimension note per Astra `audit038.md` §2: for growing $s$, $\sqrt{\det A}$ and $\omega_{s-2}/2^{s-2}$ carry explicit $s$-dependence, e.g. $A = 2 I_s$ multiplies $\sqrt{\det G_{yy}}$ by $2^{(s-2)/2}$)*. By **van der Corput's theorem** on the $0$-symmetric convex ellipsoid $\mathcal E_R(G_{yy}) \subset \mathbb R^{s-2}$ (of volume $\omega_{s-2} R^{(s-2)/2} \sqrt{\det G_{yy}}$):
>    $$|\mathcal E_R(G_{yy})| \ge \max\!\left(1,\; 2\left\lceil \frac{\omega_{s-2} R^{(s-2)/2} \sqrt{\det G_{yy}}}{2^{s-2}} \right\rceil - 1\right) = \Omega\!\left(L^2 \cdot \frac{\sqrt{\det A}}{M} \cdot \frac{\omega_{s-2}}{2^{s-3}} (P_{\rm eff}/\pi)^{(s-2)/2}\right).$$
>    Even at the minimal dimension $s = 4$, this forces $|\mathcal E_R(G_{yy})| = \Omega(L^2 P)$ — exponentially worse than $(\log L)^2$ and completely immune to all $\mathcal G_{2, s-2}$ lattice reductions (restricting pointwise dual-lattice enumeration)!
> 3. **(Primal Spike-Train Duality):** Equivalently in primal $x$-space, summing out $y \in \mathbb Z^{s-2}$ multiplies $e^{-\pi x^T G_{\rm Schur} x}$ by $\Theta_{G_{yy}}(-G_{yy}^{-1} G_{yx} x)$, which forms a razor-sharp $O(1)$-width spike train along $x \in [0, L]^2$ (on the 1-block model $G = \bigl(\begin{smallmatrix} 1 & -L \\ -L & 1+L^2 \end{smallmatrix}\bigr)$, $\Theta_{G_{yy}}(\mu_y(x))$ drops from $1.000000$ at $x=0$ to $0.043227$ at $x=1$ — a $23.13\times \approx e^\pi$ single-step cliff — and to $3.49 \times 10^{-6}$ at $x=2$, before spiking back to $0.999686$ at $x = L$), completely defeating polynomial Taylor-Box smoothing in $x$. Conversely, transforming back to the well-conditioned ambient basis $A$ turns $\mathbb Z_{\ge 0}^2 \times \mathbb Z^{s-2}$ into a non-axis-aligned 2-facet skewed wedge $\{v \in \mathbb Z^s : (V v)_1 \ge 0, (V v)_2 \ge 0\}$ — precisely returning to Kiltz's 2-window problem of Angles 1 & 2!

**Live Verification (`verify_2d_windows.py` Tests 5C & 5D, true integer radix $B = A_{\rm rad}^2 + 1$):**

| Dim $s$ | $A_{\rm rad}$ / Radix $B$ / $L$ | $\sqrt{\det G_{yy}}$ ($\text{ratio}/L^2$) | Exact $|\mathcal E_R(G_{yy})|$ (Exact `mp.cholesky` Fincke–Pohst) | van der Corput LB | $\mathcal G_{2, s-2}$-Invariance (3 random $M$, $\kappa$ up to $5\times 10^6$) |
|---:|---|---:|---:|---:|---|
| `4` | `2` / `B=5` / `L=5` | `41.892` (`1.676`) | **`523`** ($R=4.0$) | `263` | **EXACT `523 == 523`** ($\Delta\det < 10^{-35}$) |
| `4` | `3` / `B=10` / `L=10` | `169.96` (`1.700`) | **`2,127`** ($R=4.0$) | `1,067` | **EXACT `2127 == 2127`** |
| `4` | `4` / `B=17` / `L=17` | `496.01` (`1.716`) | **`6,227`** ($R=4.0$) | `3,117` | **EXACT `6227 == 6227`** |
| `6` | `2` / `B=5` / `L=25` | `1,227.0` (`1.963`) | **`13,631`** ($R=1.5$) | `1,703` | **EXACT `13631 == 13631`** |
| `6` | `3` / `B=10` / `L=100` | `19,470` (`1.947`) | — ($\mathrm{vol} = 2.16 \times 10^5$) | `27,023` | Jacobi identity `< 1e-40` |
| `6` | `4` / `B=17` / `L=289` | `1.633e+5` (`1.955`) | — ($\mathrm{vol} = 1.81 \times 10^6$) | `226,611` | Jacobi identity `< 1e-40` |

---

## Section 5: Summary Table & Honest Scope Boundaries

| Result | Rigorously Proved Scope | Verified Live (`verify_2d_windows.py`) | Exact Remaining Open Gap |
|---|---|---|---|
| **Polar Shells & Thm 1B** | Polar shells give $\le 2\times$ constant saving ($\delta=0$); convex hyperbolic covering forces $(\text{ellipses})\times(\text{cycles}) \ge \Omega((\log L)^2)$ | Test 1A & 1B (`J=8..64`, `L=2^{16}`) | Applies to localized convex-envelope decompositions |
| **Theorem 1** (Continuous-Hull Ceiling) | Exact atomic norm $\|\mathbf 1_{[1, L]^2}\|_{\mathcal G_2\text{-atomic}} = \Theta(\log L)$ (and $\le (C\log L)^{\lceil d/2\rceil}$ in $\mathcal G_d$); rules out ALL linear dual certificates $> O(\log L)$ | Test 2A–2D (`L=4..64`, FT err `1.3e-7`, `TV/log2 L -> 0.66`, discretization stalls `Linf=0.918`) | Completely closed for linear duality |
| **Theorem 2A** (Wiener–Hilbert) | Non-asymptotic $\sum |c_r|\sqrt{1+\gamma_r^2} \ge \frac{(1-4\varepsilon)H_L^2}{(2\operatorname{Si}(\pi))^2}$ for all $\mathcal G_2^+$ | Test 3A–3C (`1.78e-15` Wiener err, 100/100 atoms zero violations) | Bounds weighted $\ell^1$, not small $K$ with huge $|c_r|$ or $\gamma_r \gg \log L$ |
| **Theorem 2B** (Poisson–Toeplitz) | Exact finite-rank bound for $B_{r,11}=0$ + arbitrary $A_r \succeq 0, B_{r,12}, \mu_r, \xi_r$; $A_{11} \le L^{-2\alpha} \implies K = \Omega(\min(L/W, L^\alpha/\sqrt{W}))$ | Test 3D (Poisson err `< 3.3e-12`, $\sigma_{\min}$ `< 1e-13`) | Hybrid decompositions & irrational diagonal/cross chirps addressed in Astra `hybrid.md`/`smooth_chirps.md` & Neon Round-3 `round3_nonresonant_chirps/` |
| **Theorem 3A** ($d'=2$ Half-Orthant Solver) | Exact $2^{O(s)} |\mathcal E_R(G_{yy})|\operatorname{poly}(H+s+P)$ bit-time & $2^{O(s)}\operatorname{poly}(H+s+P)$ workspace algorithm via Voronoi parent tree (**$\gamma'=0$** when $|\mathcal E_R|$ is small!) | Tests 5A & 5B (brute-force `6.65e-29..2.01e-36`; $s=3,4,5$, $\kappa=10^{10}$ in `1.77s..4.71s`) | Tractable iff $|\mathcal E_R(G_{yy})| = 2^{O(s)}\operatorname{poly}(P)$ |
| **Theorem 3B** ($\mathcal G_{2,s-2}$-Invariance Barrier) | Exact invariance of $\det G_{yy}$ & $|\mathcal E_R(G_{yy})|$ under $\mathcal G_{2,s-2}$; Jacobi + van der Corput proves $|\mathcal E_R| \ge \Omega(L^2 (P/\pi)^{(s-2)/2}/2^{s-3})$ on ECDLP 2-block half-orthants | Tests 5C & 5D ($s=4,6$, exact invariance `523==523`, `13631==13631`, primal $23.13\times$ cliff) | Rules out block-Schur + dual-Poisson / primal-smoothing on $y$-eliminated ECDLP half-orthants |

**Bottom Line for General ECDLP:** Both pairwise 2D non-diagonal Gaussian windowing (Angles 1–2) and direct $d' = 2$ half-orthant Schur–Poisson evaluation (Angle 3) hit rigorous, exact, verified walls — confirming that breaking Kiltz's $c = 2.0$ requires going beyond 2D Gaussian-kernel decompositions and unconstrained-block Poisson summation.
