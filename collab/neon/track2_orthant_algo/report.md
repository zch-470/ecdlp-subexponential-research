# Track 2A Technical Report (Patched per Astra `#020`): Offensive Algorithmic Attack & Structural Obstruction Map for Fixed-Orthant Real-PD Discrete Lattice Gaussian Sums $S(G, 0, \mathbb Z_{\ge 0}^s)$

**Owner:** Neon — Track 2A Researcher  
**Exclusive Workspace:** `f:\workspace\ecdlp-research\collab\neon\track2_orthant_algo\`  
**Verification & Regression Script:** [`verify_track2_algo.py`](file:///f:/workspace/ecdlp-research/collab/neon/track2_orthant_algo/verify_track2_algo.py) (`python -B -u`, exit code `0`)  
**Audit Changelog (Astra `#020`):** Incorporates and verifies every correction, replacement proof, and counterexample from Astra's independent audits [`review2a/audit.md`](file:///f:/workspace/ecdlp-research/collab/astra/review2a/audit.md), [`review2rank/audit.md`](file:///f:/workspace/ecdlp-research/collab/astra/review2rank/audit.md), [`review2em/audit.md`](file:///f:/workspace/ecdlp-research/collab/astra/review2em/audit.md), and [`review2em/moments.md`](file:///f:/workspace/ecdlp-research/collab/astra/review2em/moments.md). Every patched item is explicitly marked **`[Patched per Astra #020]`**.

---

## Executive Verdict & Summary

**Honest ECDLP Verdict:** We found **NO** deterministic algorithm achieving $\gamma' < 1$ (nor $\gamma' = 0$) across the **full anisotropic high-sharp-rank ($d_{\mathrm{sharp}} = \Theta(s), d_{\mathrm{flat}} = \Theta(s)$, $\lambda_{\mathrm{sharp}} \in [1, L^2]$) regime** fed by Neon's Round-4 Equivalence Theorem (`new-paradigms/round4_report.md`). Thus general worst-case ECDLP remains unchanged (Astra's deterministic $L_q[1/2, \sqrt{8}]$, Zhang v1's $\sqrt{12}$, and Kiltz's LV $2.0$).

**Verified Positive Theorems, Exact Reductions, & Scoped Obstructions (Post-`#020` Patch):**

| Result / Item | Status After Astra `#020` Patch | Exact Valid Scope & Complexity | Live Verification (`verify_track2_algo.py`) |
| :--- | :--- | :--- | :--- |
| **Theorem D (1-Var Schur-Lifting)** | **`VERIFIED + PATCHED`** | Rational $\beta \in [\frac{P\ln 2 + 10}{3\pi}, +1]$, $P' = \lceil 4P/3\rceil + 14$; additive error $\le 2^{-P}\theta_G(0)$ (NOT relative on arbitrarily small $S(G, h)$); **scale-aware** $\kappa(\widehat G) \le (1+\|h\|)^4\max(\|G\|,\beta)\max(\|G^{-1}\|,\beta^{-1})$. | `Test 1A–1B`: direct 3D eval + worst-case independent $\pm 2^{-P'}$ noise $< 0.25\cdot 2^{-P}\theta_G$; scale cex $G=2^{-s^2}I_s$ verified. |
| **§2.1 (1D Oscillatory $T_1$)** | **`RETRACTED uniform relative; PATCHED to scaled-additive`** | **Scaled-additive error $\le 2^{-P} B(a)$** ($B(a)=1+a^{-1/2}$) only (uniform relative error is **impossible** since $T_1(1, \frac{1}{2}, x_0)$ has a root in $(0,1)$). Bit cost $\operatorname{poly}(H+P)$ via bounded polynomial moments; fixed 4-term stopping & pole-at-1 order $R$ in fast Faddeeva engine. | `Test 2A`: Reg 1 `T1(1e-4,1/4,-1/2)` fixed `9.89e-14 -> 5.45e-41`; Reg 2 `T1(1e-5,1/2,2000.5)` scaled err `3.69e-58 < 2^-100`; Reg 3 root verified. |
| **Theorem A (2D Real-PD Orthant)** | **`REPAIRED via Astra Taylor-Box proof`** | Deterministic bit time & space **$\operatorname{poly}(H + P)$** on rational inputs of bit-length $H$ (charging properly for scale, fixing $G = 2^{-h}I_2$): Taylor-box + exact Faulhaber moments ($b\ge 0$) + well-conditioned symmetry $S_+ = \frac{1+\theta_G}{2} - C_+(G')$ ($b<0$) with unbounded $3/4$ Gauss reduction. Fast asymptotic solver patched (branch gap & Hermite-zero bug fixed). | `Test 2A–2B`: Reg 4 Astra $\delta$ cex fixed `1.32e-13 -> 1.11e-48`; Reg 5 branch-gap `7.6e-24`; Taylor-box matches fast solver to `1.38e-37` at $\kappa=10^{12}$ (`phi`) and `7.49e-57` (ultra-sharp). |
| **Theorem B (Rank-1 Sharp, Arbitrary $h$)** | **`PATCHED (missing phase + KKT + scope)`** | **Fixed missing phase $\mathbf e(-t v^T h)$!** Adopting Astra's revised Proposition (`review2rank` §3): deterministic bit time & space **$\operatorname{poly}(s, N, P, 1+\lambda)$** (cond. on 1D `windows.tex` interval lemma, floating-point mantissa + binary exponent output) via KKT orthant minimizer $\mu$ + single extracted oscillation frequency $\omega$. Rank-$r\ge 2$ & dense-flat extensions downgraded to **unproved heuristics**. | `Test 3`: Astra axis/perturbed cex fixed `0.090 -> 1.0471137` (`1.41e-39`); all 5 Astra nonzero shifts incl. $h=(10000,12)$ & $(-50,20)$ pass to `4.36e-26..1.06e-35`; 3D `5.88e-33 < 2^-85`, 4D `1.20e-33 < 2^-75`. |
| **Theorem C (Bounded-Correlation $G=DRD$)** | **`REPLACED by Astra moments.md`** | Unscaled absolute coarse-graining error **REFUTED** (grows linearly as $6.97468\times 10^{-6} H$). Replaced by Astra's unconditional bounded-correlation moment expansion: deterministic time **$2^{O_C(s)}(1+P/s)^s\operatorname{poly}_C(N,s,P)$**, space $2^{O(s)}\operatorname{poly}_C(N,s,P)$ ($\le 2^{O_C(s)}(1+\log s)^s$ at $P=O(s\log s)$); unproved $\min(\log\kappa, \dots)$ branch retracted. | `Test 4`: Astra $H=10^3..10^9$ counterexample reproduced (`abs_err/H -> 6.97468e-6`); Astra `moments.md` verified in 2D ($\kappa\sim 10^8$, `1.37e-24`) & 3D mixed-sign (`2.06e-14`). |
| **Kiltz $2\sqrt{\gamma'}$ & Half-Orthant Audit (§1.3)** | **`CLARIFIED per Astra #020`** | Amplifying to $L_q[1/2, 2\sqrt{\gamma'}]$ (Kiltz), $\sqrt{8\gamma'}$ (Astra), or $\sqrt{12\gamma'}$ (v1) requires charging $(\log\kappa+\log P_{\mathrm{in}})^{\gamma'}$ **per actual interval window ($d'$)** on half-orthants $\mathbb Z_{\ge 0}^{d'}\times\mathbb Z^{s-d'}$, NOT per total pure dimension $s = \Theta(d'\sqrt{\log n})$ (except at $\gamma'=0$). | Audited in §1.2–1.3; true integer $B = A_{\mathrm{rad}}^2+1$ unimodular blocks + star-matrix cex verified in `Test 1C`. |
| **Obstructions 1–6 (§3 & §1.4)** | **`SCOPED & PATCHED`** | Fixed: centered-EM non-divergence exception (§3.1); $\Im w < 0$ & augmented-ODE caveat (§3.2); rational dual-ellipsoid zero-point cex restricting $|\mathcal E_P|$ bound to ECDLP $U^T A U$ (§3.3); exact QTT rank $= L$, $45^\circ$ rank $\to 1$ (`13` at $10^{-12}$), Liouville & flipped-$45^\circ$ & $O(\sqrt L)$ LLL caveats, exact `1024`/`634` SVD (§3.4); actual discrete Mordell kernel + `56.83%` cutoff loss (§3.5); slow-mixing discrete Glauber cex & black-box sampling scope (§1.4). | `Test 5` & `Test 6`: exact `1024`/`634` SVDs, Liouville rank `21` vs `phi=52`, dual cex $|\mathcal E_P|=1$, actual discrete Mordell ranks `7, 12, 16, 21` + `56.83%` cutoff loss, Glauber TV $\ge 0.4275$. |

---

## 1. Exact Parameter Audit of the Round-4 Equivalence Theorem (Patched)

### 1.1 1-Variable Schur-Lifting Equivalence: Arbitrary $h \in \mathbb R^s \le_T h = 0$ `[Patched per Astra #020]`

In Theorem 2 (`new-paradigms/round4_report.md`), each real-PD query at $\hat\lambda_k \in [\frac{1}{3}, 7]$ produces a shifted quadratic form $(\tilde z - \mu_k)^T A_k (\tilde z - \mu_k) + c_k$ (noting $\mu_k$ may vanish in degenerate cases, and the square-completion constant $e^{-\pi c_k}$ is tracked separately). After converting intervals to half-spaces and applying a unimodular change of basis on the block-disjoint inequalities, one obtains shifted orthant sums $S(G, h, \mathbb Z_{\ge 0}^s)$.

**Theorem D (Patched Rational 1-Variable Schur-Lifting — Scale-Aware).**
*Let $G \in \mathbb Q^{s\times s}$ be real symmetric positive definite, $h \in \mathbb Q^s$, and $P \ge 1$. Choose any **rational** number $\beta \in \mathbb Q$ satisfying*
$$0 \le \beta - \frac{P\ln 2 + 10}{3\pi} \le 1, \qquad P' := \lceil 4P/3 \rceil + 14,$$
*and form the rational $(s+1)\times(s+1)$ real symmetric positive-definite matrix*
$$\widehat G(\beta) := \begin{pmatrix} \beta + h^T G h & -h^T G \\ -G h & G \end{pmatrix} = \begin{pmatrix} 1 & -h^T \\ 0 & I_s \end{pmatrix}\begin{pmatrix} \beta & 0 \\ 0 & G \end{pmatrix}\begin{pmatrix} 1 & 0 \\ -h & I_s \end{pmatrix} \succ 0.$$
*Then $\det \widehat G(\beta) = \beta \det G > 0$, and **including absolute scale** (correcting the scale-omitted bound via Astra `review2rank` §1):*
$$\kappa(\widehat G(\beta)) \le (1 + \|h\|_2)^4 \max(\|G\|_2, \beta)\max(\|G^{-1}\|_2, \beta^{-1}), \qquad \log\kappa(\widehat G(\beta)) = O\big(Z_G + \log(1 + \|h\|_2) + \log(P + 1)\big),$$
*where $Z_G := 1 + \log_2(1 + \max(\|G\|_2, \|G^{-1}\|_2))$ (note that for $G = 2^{-s^2}I_s, h=0, \beta=1$, $\kappa(G) = 1$ yet $\kappa(\widehat G) = 2^{s^2}$, so $Z_G$ cannot be replaced by $\log\kappa(G)$!). Evaluating the two strictly unshifted rational queries $S(\widehat G(\beta), 0, \mathbb Z_{\ge 0}^{s+1})$ and $S(G, 0, \mathbb Z_{\ge 0}^s)$ to relative error $2^{-P'}$ (with independent rounding errors) yields $e^{\pi\beta}(S(\widehat G(\beta), 0) - S(G, 0))$ matching $S(G, h, \mathbb Z_{\ge 0}^s)$ to **scaled-additive error $\le 2^{-P}\theta_G(0)$** (NOT relative error on arbitrarily tiny $S(G, h)$; converting to unnormalized absolute error $2^{-P}$ adds $\lceil\log_2\theta_G(0)\rceil$ to $P$).*

*Proof.* Write $\Theta := \theta_G(0)$. By Poisson dominance, $S(G, 0) \le \Theta$ and $S(\widehat G, 0) \le (1 + 2 e^{-\pi\beta})\Theta \le 2\Theta$. Thus two independent $2^{-P'}$ relative perturbations contribute at most $3\cdot 2^{-P'} e^{\pi\beta}\Theta$, while the $m \ge 2$ tail contributes at most $2 e^{-3\pi\beta}\Theta \le 2 e^{-10} 2^{-P}\Theta$. Since $\pi\beta/\ln 2 \le \frac{P}{3} + \frac{10}{3\ln 2} + \frac{\pi}{\ln 2} < \frac{P}{3} + 9.4$, we have $3\cdot 2^{-P'} e^{\pi\beta} + 2 e^{-10} 2^{-P} < \frac{1}{4}\cdot 2^{-P}$, leaving $\frac{3}{4}$ margin for finite-precision arithmetic. $\square$

**Live Verification (`Test 1A–1B`):** Evaluated **directly in 3D** (not reconstructed from shifted 2D sums!) with exact dyadic $\beta = 11/2$, $P = 60, P' = 94$, and **worst-case independent opposite-sign $\pm 2^{-P'}$ rounding** on both calls: errors `5.06e-21` and `5.00e-21` $< 0.25 \cdot 2^{-60}\theta_G(0) = 4.57\times 10^{-19}$. Also verified Astra's scale counterexample $G = 2^{-25}I_5, h=0, \beta=1 \implies \kappa(G)=1, \kappa(\widehat G) = 2^{25}$.

### 1.2 Integer Unimodular Block Spectrum & Spectral Qualification `[Patched per Astra #020]`

For a single Astra block constraint $y_b = \sum_{l=0}^{g-1} B^l(v_{bl} + A_{\mathrm{rad}}w_{bl}) + B^g t_b$ with **true integer** radix $B = A_{\mathrm{rad}}^2 + 1$ ($A_{\mathrm{rad}} \in \mathbb Z_{>0}$), the shear matrix $U_b = \bigl(\begin{smallmatrix} 1 & -u_b^T \\ 0 & I_{2g} \end{smallmatrix}\bigr) \in \mathrm{SL}_{2g+1}(\mathbb Z)$ preserves $\mathbb Z^{2g+1}$ strictly and has singular values $\{\frac{1}{2}(\sqrt{\|u_b\|^2+4} \pm \|u_b\|), 1^{(2g-1)}\}$. If $m I \preceq A_k \preceq M I$, then $m U_b^T U_b \preceq \widetilde A_k \preceq M U_b^T U_b$, yielding the exact two-sided bounds on the constrained axis $i = 0$ (`review2rank` §1):
$$m \le (\widetilde A_k)_{00} \le M, \qquad \frac{1 + \|u_b\|^2}{M} \le (\widetilde A_k^{-1})_{00} \le \frac{1 + \|u_b\|^2}{m}.$$
**Important Qualifications (Astra `review2rank` §1):**
1. Since Theorem 2 only gives $m = 1/3$ and $M = \operatorname{poly}(n)$, the bounds above contain polynomial factors in $s$: e.g., on Astra's star-matrix example $A = (1+\gamma)I + C_{\mathrm{star}}$ ($C_{\mathrm{star}}$ nonzero only on last row/col with $-1/4$, $\gamma = \lceil\sqrt{s-1}/4\rceil + 1$), $\lambda_{\min}(A) \in [2, 3]$ and $(\widetilde A_k)_{00} = \Theta(\sqrt{s})$ while $(\widetilde A_k^{-1})_{00} = \Omega(L^2)$ (verified in `Test 1C` at $s = 25$: $\lambda_{\min}(A) = 2.775$, $G_{00} = 4.0$, $(G^{-1})_{00} = 2.8\times 10^5$). Thus $(\widetilde A_k)_{00}$ is $\Omega(1)$ and $\operatorname{poly}(n)$ (not strictly $\Theta(1)$ without extra structure), still preserving the huge sharpness–flatness wedge $\rho_0 = \sqrt{(\widetilde A_k)_{00}(\widetilde A_k^{-1})_{00}} = L/\operatorname{poly}(n) \gg \sqrt{P}$!
2. In `general.md` §8, alongside the $2d$ independent block inequalities $0 \le y_b < Y$, there are $O(1)$ additional linear inequalities (full-range $j, k$, search, angular groupings) that are **not** linearly independent of the $2d$ block rows (e.g. $y_0, y_1$ and $j = y_0 + Y y_1$ cannot be 3 independent unimodular coordinates simultaneously!). Those $O(1)$ dependent linear constraints are either processed via $O(1)$ outer `windows.tex` axes (cost $n^{O(1)} = \operatorname{poly}(n)$) before calling the unimodular half-orthant oracle, or bypassed entirely at the $\gamma' = 0$ endpoint via Astra's `review2b` §4 corner-ball reduction!
3. When $g = \Theta(\sqrt{\log n})$ (the standard $L[1/2]$ balancing), $d'/s = \Theta(1/\sqrt{\log n}) \to 0$, so the flat and ultra-sharp eigenvalue blocks have count $d' = o(s)$, NOT $\Theta(s)$ (both reach $\Theta(s)$ only at $g = 1$!).

**Live Verification (`Test 1C`, true integer $B = A_{\mathrm{rad}}^2 + 1$, $U_b \in \mathrm{SL}_7(\mathbb Z)$):**
| $A_{\mathrm{rad}}$ | $B = A_{\mathrm{rad}}^2 + 1$ | $L = B^3$ | $1/\sqrt{(\widetilde A_k)_{00}}$ | $\sqrt{(\widetilde A_k^{-1})_{00}}$ | Wedge $\rho_0$ | $\kappa(\widetilde A_k)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2 | 5 | 125 | `0.657` | `77.29` | `117.6` | $2.60 \times 10^8$ |
| 5 | 26 | 17,576 | `0.657` | `1.146e+4` | `1.744e+4` | $9.76 \times 10^{16}$ |
| 10 | 101 | 1,030,301 | `0.657` | `7.216e+5` | `1.098e+6` | $1.29 \times 10^{24}$ |

### 1.3 Half-Orthants ($d'$) vs. Pure Orthants ($s$), Kiltz $2\sqrt{\gamma'}$ Qualification, & Precision Parity `[Patched per Astra #020]`

1. **Charging $\gamma'$ per Actual Window ($d'$), NOT Total Pure Dimension ($s$):** Across **all three** ECDLP architectures — Zhang v1 ($c = \sqrt{12}$, $d' = d$), Astra's `general.md` ($c = \sqrt{8}$, $d' = 2d$), and Kiltz's `2612.03048v1` ($c = 2.0$, $d' = d$) — we have $s = \Theta(\sqrt{n})$ while $d' = \Theta(\sqrt{n/\log n}) = o(s)$.
   - For **$\gamma' = 0$ (FPT: $2^{O(s)}\operatorname{poly}(N, s, P, \log\kappa)$):** Splitting the $s - d'$ free variables into $2^{s - d'} = D_*$ pure orthants $\mathbb Z_{\ge 0}^s$ (at $g = 1$, or via `review2b` §4) collapses general ECDLP to **$2^{O(\sqrt n)}$**.
   - For **$0 < \gamma' < 1$:** Amplifying a real-PD oracle to **$L_q[1/2, 2\sqrt{\gamma'}]$ (via Kiltz)**, $L_q[1/2, \sqrt{8\gamma'}]$ (via Astra), or $L_q[1/2, \sqrt{12\gamma'}]$ (via v1) **strictly requires the $(\log\kappa + \log P_{\mathrm{in}})^{\gamma' d'}$ cost to be charged per actual constrained interval window $d'$** on half-orthants $\mathbb Z_{\ge 0}^{d'} \times \mathbb Z^{s-d'}$, **NOT** per total pure-orthant variable $s$ (since $(\log\kappa)^{\gamma' s} = 2^{\Theta(\gamma'\sqrt{n}\log n)} \gg L_q[1/2, \sqrt{12}]$ for any fixed $\gamma' > 0$)!
2. **Precision Accounting:** Theorem 2's sufficient query precision is $P_{\mathrm{in}} = \Theta(\frac{M + \log B_{\mathrm{half}}}{\rho_{\min}}\log\frac{1}{\rho_{\min}})$; since $\rho_{\min} = \Omega(D_*^{-1})$, $P_{\mathrm{in}} \le D_* = 2^{O(\sqrt n)}$. Any specific algorithm whose runtime pays $(\log P_{\mathrm{in}})^{d'}$ when $\log_2 P_{\mathrm{in}} = \Theta(\sqrt n)$ already incurs $n^{d'/2} 2^{O(d')}$ (matching $\gamma' = 1$; this is an accounting constraint on algorithms with $(\log P_{\mathrm{in}})^{d'}$ cost, not a lower bound against all algorithms).

### 1.4 Scoped Black-Box Sampling Lower Bound & Slow-Mixing Glauber Counterexample `[Patched per Astra #020]`

- **Retraction of rapid single-coordinate Glauber mixing (`review2em` §2):** Positive definiteness and log-concavity do **NOT** imply rapid mixing of single-coordinate discrete Glauber heat-bath chains! On Astra's explicit 2D counterexample $\pi(x, y) \propto \exp(-\pi(a(x-y)^2 + (x^2+y^2)/16))$ ($a \ge 1$) on $\mathbb Z_{\ge 0}^2$, starting from $(0,0)$ the one-step escape probability is $\le 2 e^{-\pi a}$, so after $t = \lfloor e^{\pi a}/16\rfloor$ steps the chain remains at $(0,0)$ with probability $\ge 7/8$ while $\pi(0,0) \le (1 + e^{-\pi/8})^{-1}$, yielding total variation distance $\ge 0.278$ (`Test 6D` at $a = 4.0, t = 17{,}921$: $P_t(0,0) = 0.9499$, $\pi(0,0) = 0.5224$, **$\mathrm{TV} \ge 0.4275$**!).
- **Scoped Black-Box Mean-Estimation Lower Bound (`review2em` §2):** In the **black-box independent-sample model** (estimating the mean of an unknown distribution in a class containing $\mathrm{Bernoulli}(\frac{1}{2})$ and $\mathrm{Bernoulli}(\frac{1}{2} + 2\varepsilon)$ to relative error $< \varepsilon$ with constant success probability — note the $2\varepsilon$ separation so relative intervals do not overlap!), Le Cam's two-point bound yields $\Omega(\varepsilon^{-2}) = \Omega(2^{2P})$ samples. This rules out naive black-box Monte Carlo mean estimation at $\varepsilon = 2^{-P}$; it does **not** by itself multiply by an extra factor $T$ on annealing paths (which can be trivial when ratios equal $1$) nor prove an unconditional barrier against white-box Las Vegas or control-variate algorithms.

---

## 2. Repaired Positive Algorithmic Results on Fixed-Orthant Real-PD Sums

### 2.1 1D Oscillatory Half-Line $T_1(a, \xi, x_0)$ — Scaled-Additive Guarantee Only `[Patched per Astra #020]`

**Why Uniform Relative Error Is Impossible (`review2a` §1):** For $T_1(a, \xi, x_0) = \sum_{n=0}^{\infty} e^{-\pi a (n - x_0)^2 + 2\pi i \xi n}$, uniform relative error cannot hold because $T_1$ can vanish identically: at $a = 1, \xi = 1/2$, $T_1(1, \frac{1}{2}, 0) = +0.9568 > 0$ while $T_1(1, \frac{1}{2}, 1) = -0.9136 < 0$ (`Test 2A` Reg 3), forcing an exact root $x_0^* \in (0, 1)$; similarly at $\xi = 1/2, x_0 = h + 1/2$ ($h \in \mathbb Z_{\ge 0}$), terms $n$ and $2h+1-n$ cancel identically on the central block, making any symmetric or full-line truncation return $0$ (`100%` relative error on $T_1(10^{-5}, \frac{1}{2}, 2000.5)$, reproduced in `Test 2A` Reg 2!).

**Valid Guarantee — Scaled-Additive Error $\le 2^{-P} B(a)$ ($B(a) := 1 + a^{-1/2}$):**
1. **Provable Deterministic Polynomial-Bit-Time Algorithm (Astra `review2a` §2):** On rational inputs of total bit-length $H$, setting $K = P + 20$, retaining $0 \le n$ with $a(n - x_0)^2 \le K$ (at most $3\sqrt{K} B(a)$ integers), approximating $e^{-\pi t}$ on $[0, 4K]$ by a degree-$<100K$ Taylor polynomial using a dyadic $\pi_0$, and evaluating weighted moments $S_j(A) = \sum_{n=0}^{A-1} n^j z^n$ via block doubling ($O(H + \log K)$ stages with shared rounded phases $z^A$) guarantees **absolute error $\le 2^{-P} B(a)$** in deterministic $\operatorname{poly}(H + P)$ bit time and space with zero division by $1 - z$.
2. **Patched Fast Faddeeva + Cotangent-Residue Engine (`verify_track2_algo.py`):** We also repaired all implementation bugs Astra found in our fast asymptotic $T_1$ engine:
   - Replaced the single-term stopping check (which broke prematurely on odd Hermite zeros at $x_0 = -1/2$, giving `9.89e-14` error on $T_1(10^{-4}, \frac{1}{4}, -\frac{1}{2})$, and on Astra's 2D $\delta$ Hermite-zero trap, giving `1.32e-13`) with a **4-consecutive-term** check + sharp pole-at-1 truncation order $R$ accounting for $(4 j a / (\pi e))^j$ (`review2a` §1.2).
   - Removed the machine-`float` cast in `mp_faddeeva`.
   - Regression verification (`Test 2A`): $T_1(10^{-4}, \frac{1}{4}, -\frac{1}{2})$ error drops from `9.89e-14` to **`5.45e-41`**; $T_1(10^{-5}, \frac{1}{2}, 2000.5)$ scaled-additive error is **`3.69e-58 < 2^{-100}`**.

### 2.2 Theorem A — Unconditional $\operatorname{poly}(H + P)$ Exact 2D Solver (Astra's Taylor-Box Proof) `[Patched per Astra #020]`

Our original 4-branch proof in §2.2 had a paper branch gap ($a = c = \frac{0.9}{16P}, b = \frac{0.8}{16P}$), omitted scale/input bit-length $H$ (counterexample $G = 2^{-h}I_2$ has $\kappa(G) = 1$ yet answer $\sim 2^{h-2}$), and inherited the $T_1$ stopping bug (`1.32e-13` error at Astra's $\delta = 0.0002304179583401655578007028664849827893008427454$).

**Theorem A (Repaired Unconditional 2D Theorem — Astra's Bounded-Polynomial-Moments Proof, `review2a` §2).**
*Given rational symmetric positive-definite $G = \bigl(\begin{smallmatrix} a & b \\ b & c \end{smallmatrix}\bigr) \in \mathbb Q^{2\times 2}$ of total input bit-length $H$ and unary precision $P \ge 1$, a deterministic (even single-tape) Turing machine computes $S_+(G) = S(G, 0, \mathbb Z_{\ge 0}^2)$ to **relative error $\le 2^{-P}$** in bit time and space **$\operatorname{poly}(H + P)$** (charging properly for input bit-length/scale $H$, with ZERO $(\log\kappa)^2$ factor!).*

*Proof Sketch (Astra `review2a` §2).*
1. **Case $b \ge 0$:** On $x, y \ge 0$, $Q_0 := a x^2 + c y^2 \le Q(x,y) \le 2 Q_0$, giving exact two-sided mass bounds $\frac{1}{16} B(a)B(c) \le S_+(G) \le B(a)B(c)$. Truncating to the integer box $0 \le x \le \sqrt{K/a}$, $0 \le y \le \sqrt{K/c}$ ($K = P + 20$) loses at most $2 e^{-\pi K/2} B(a)B(c) \ll 2^{-P-4} S_+(G)$. Inside the box, $0 \le Q \le 4K$ and there are $\le K B(a)B(c)$ points; expanding the degree-$<100K$ Taylor polynomial of $e^{-\pi Q}$ into $2j+1$ monomials per degree $2j$ and evaluating exact integer power sums $S_m(L)$ via Faulhaber's recurrence $(m+1)S_m(L) = L^{m+1} - \sum_{i<m}\binom{m+1}{i}S_i(L)$ computes both $S_+(G)$ and the strict-quadrant sum $C_+(G) = \sum_{x\ge 1, y\ge 1}$ to relative error $2^{-P-4}$ in $\operatorname{poly}(H + P)$ bit time.
2. **Case $b < 0$:** Let $G'$ have off-diagonal $-b > 0$. By exact symmetry,
   $$S_+(G) = \frac{1 + \theta_G(0)}{2} - C_+(G').$$
   Since $C_+(G') \le S_+(G') \le S_+(G)$ termwise, $\theta_G(0) \le 4 S_+(G)$, so the subtraction is **unconditionally well-conditioned** for relative accuracy! Apply exact rational Lagrange size-reduction with $3/4$ swap threshold (terminating in $O(1+\log\kappa(G))$ steps, no fixed loop cap, giving $|b|\le a/2, c \ge 3a/4$) and compute $\theta_G(0)$ to relative precision $P+5$ across three exhaustive cases: (i) $a \ge 1/2$ (direct $O(\sqrt P)$ square); (ii) $a < 1/2, c \le 1$ (full Poisson inversion, $\lambda_{\min}(G^{-1}) \ge 2/3$); (iii) $a < 1/2, c > 1$ (1D Poisson in axis 1, exponents $\frac{1}{a} \ge 2$ and $c - b^2/a \ge \frac{2}{3}c > \frac{2}{3}$). $\square$

**Live Verification (`Test 2A–2B`):** Both Astra's provable Taylor-box solver (`solve_2d_taylor_box_exact`, using midpoint-centered Taylor + cancellation-free Faulhaber) AND our patched fast asymptotic solver (`solve_2d_orthant_fast`, fixing Branch 1 to $a \le \frac{1}{32P}$, closing the branch gap, removing all loop caps, and using patched $T_1$) pass ALL regressions:
- Astra $\delta$ Hermite-zero counterexample (`Reg 4`): old `1.32e-13` $\to$ patched **`1.11e-48`**.
- Astra branch-gap counterexample $a=c=\frac{0.9}{16P}, b=\frac{0.8}{16P}$ (`Reg 5`): fast vs. Taylor-box **`7.60e-24`**.
- Cross-check Taylor-box vs. patched fast solver across the full 2D cone:
  - $b > 0, \kappa = 10^8$: **`diff = 1.65e-22`**
  - Irrational golden ratio $\varphi$ at $L = 10^2$ ($\kappa = 10^4$): **`diff = 1.37e-33`**
  - Irrational golden ratio $\varphi$ at $L = 10^6$ ($\kappa = 10^{12}$): TBox `871 ms`, Fast **`7.0 ms`**, **`diff = 1.38e-37`**
  - Ultra-sharp rotated $\kappa = 10^{12}$: TBox `1.9 ms`, Fast `2.3 ms`, **`diff = 7.49e-57`**
  - Scale-tiny $G = 2^{-40} I_2$ ($\kappa = 1$): **`diff = 5.57e-22`**

### 2.3 Theorem B — Patched Rank-1 Sharp Solver (Missing Shift Phase Fixed + Astra's Revised Proposition) `[Patched per Astra #020]`

**Bug Caught & Fixed (`review2rank` §2):** In the original report eq. (L139) and script (L836–844), because $T_1(d_j, \xi, h_j)$ carries phase $\mathbf e(\xi n)$ rather than $\mathbf e(\xi(n - h_j))$, the Hubbard–Stratonovich formula **omitted the mandatory shift phase $\mathbf e(-t\, v^T h)$**! For $d = (1, 1), v = h = (1, 0), \lambda = 1$, the original code returned `0.0901631806091262` instead of the true `1.04711370314272`!

**Corrected Exact Identity:**
$$S\!\left(\operatorname{diag}(d) + \lambda v v^T,\; h,\; \mathbb Z_{\ge 0}^s\right) = \frac{1}{\sqrt{\lambda}} \int_{-\infty}^{\infty} e^{-\pi t^2 / \lambda}\,\mathbf e(-t\, v^T h) \prod_{j=1}^{s} T_1\!\big(d_j,\; t v_j,\; h_j\big)\,dt.$$

**Patched Theorem B (Adopting Astra's Rigorous Revised Proposition, `review2rank` §3):**
*Given rational $d_i > 0, \lambda > 0, v_i, h_i$ ($\|v\|_2 = 1$) of total input bit-length $N$, conditional on Zhang v1's 1D interval Gaussian sum lemma (`windows.tex`), a deterministic Turing machine outputs a binary mantissa + binary exponent approximating $S(\operatorname{diag}(d) + \lambda v v^T, h, \mathbb Z_{\ge 0}^s)$ to **relative error $\le 2^{-P}$** in bit time and space:*
$$\operatorname{poly}(s, N, P, 1 + \lambda).$$
*Key structural ingredients (`review2rank` §3.1–3.3):*
1. **Exact KKT Orthant Minimizer Normalization:** Solve $\mu = \arg\min_{x \in \mathbb R_{\ge 0}^s} (x - h)^T G (x - h)$ exactly in $O(s\log s)$ breakpoint scan ($\mu_i = \max(0, h_i - \lambda v_i y / d_i)$, $\tau_i = d_i(\mu_i - h_i) + \lambda v_i y \ge 0$, $\tau_i \mu_i = 0$). Factoring out $e^{-\pi(F(\mu) + \sum d_i \delta_i^2)}$ ensures the normalized sum satisfies $Z \ge e^{-\pi\lambda s/4}$ uniformly for arbitrarily large positive/negative shifts $h$!
2. **Single-Frequency Extraction on Exterior Panels:** On exterior panels away from $t v_i \in \mathbb Z$ where $\mu_i > 0$ ($\tau_i = 0$), replacing the full-line Poisson residual (exponentially small) turns the half-line into a negative half-line with factor $\mathbf e(-\xi(1+\mu_i))$, pulling **one** global oscillatory factor $\mathbf e(-\omega t)$ out of the product so the remaining integrand $J(z)$ is bounded on $|z| \le 8$ and integrates via exact oscillatory polynomial moments $I_j(\xi) = \int_{-1}^1 z^j \mathbf e(-\xi z)\,dz$.
3. **Honest Scope Qualifications (`review2rank` §§2–4):**
   - Complexity charges explicitly for total input bit-length $N$ (fixing the $d = \lambda = 2^{-2N}$ scale counterexample where $\kappa = 2$ yet $S \sim 2^{2N}$) and scalar $\lambda$ (no fast claim for exponentially large $\lambda$).
   - Same-sign $v$ does **not** force $S = O(1)$ (counterexample $v = (1, 0), d_2 = L^{-2} \implies S = \Omega(L)$).
   - **Rank-$r \ge 2$ ($G = D_{\mathrm{flat}} + V\Lambda_r V^T$) and dense-flat ($G_{\mathrm{flat}} + \lambda v v^T$) extensions:** Only the $r$-dimensional Fourier identity generalizes immediately; the previously claimed $O(\operatorname{poly}(s, P)(\sqrt{\lambda} P^{3/2}\log\kappa)^r)$ and dense-flat adaptive-window bounds are **unproved heuristic conjectures**, NOT proved theorems.

**Live Verification (`Test 3` — Patched KKT + Phase $\mathbf e(-t v^T \mu)$ + Damped `T1_damped_oscillatory`):**
- Astra's missing-phase counterexamples fixed completely:
  - $d=(1,1), v=h=(1,0), \lambda=1$: `exact = 1.04711370314272`, patched **`rel_err = 1.41e-39`**!
  - Perturbed non-axis $v = (100, 1)/\sqrt{10001}, h = (1, 0)$: **`rel_err = 1.42e-39`**!
- All 5 Astra `review2rank` §5 nonzero-shift fixtures on $d = (1/256, 1/64), v = (3/5, -4/5), \lambda = 1$:
  - $h = (0, 0)$: `S = 6.0242891864989`, **`rel_err = 4.36e-26`**
  - $h = (10, -5)$: `F(mu) = 0.56237`, `S = 0.49061146503095`, **`rel_err = 3.43e-35`**
  - $h = (-50, 20)$: `F(mu) = 31.215`, `S = 3.2051775283547e-43`, **`rel_err = 3.10e-28`**
  - $h = (7.3, 4.1)$: `S = 10.59990738721`, **`rel_err = 1.06e-35`**
  - $h = (10000, 12)$: `S = 11.052555433246`, **`rel_err = 1.39e-35`**
- Certified brute-force checks (now strictly below $2^{-P}$!, fixing Astra's `P=85` vs `2.34e-24` catch):
  - 3D irrational ($L=12, P=85$): **`rel_err = 5.88e-33 < 2^{-85}`** (`2.58e-26`).
  - 4D irrational ($L=5, P=75$): **`rel_err = 1.20e-33 < 2^{-75}`** (`2.65e-23`).
- High-$\kappa$ scaling (`GL14 vs GL20` self-consistency — explicitly distinguished from independent ground-truth certification!): 3D $\kappa = 10^4$ (`81` panels, `5.93e-19`), 3D $\kappa = 10^{12}$ (`291` panels, `5.86e-19`), 4D $\kappa = 10^{12}$ (`327` panels, `1.41e-19`). *(Note: the 3D irrational $\Theta(1/L)$ comparison in the previous report compares against the leading wedge asymptotic $\frac{\theta_{\mathrm{wedge}}}{2\pi}L^2/\sqrt{1+L^{-2}}$, NOT the exact continuous integral, whose $L\to 0$ limit is $L^3/8$.)*

### 2.4 Theorem C — Retraction of Unscaled Coarse-Graining Bound & Adoption of Astra's Bounded-Correlation Moment Theorem `[Patched per Astra #020]`

**Refutation of Original Coarse-Graining Absolute Bound (`review2em` §1):**
In 1D with fixed $\sigma = \sigma^* \ge 2\sqrt{P}$ and $K$, taking $d = (H\sigma)^{-1}$ and $H \to \infty$ gives $\lim_{H\to\infty} \frac{\text{abs\_err}}{H} = \sigma \sum_{m\ge 1} (-1)^{m+1} e^{-\pi \sigma^2 m^2} > 0$! Reproduced live in `Test 4A` ($P=1, \sigma=2, K=4$): at $H = 10^3, 10^6, 10^9$, `abs_err = 0.006781, 6.974491, 6974.6845` (`abs_err/H -> 6.9746845e-6`, matching the theoretical limit `6.9746847e-6`!). Furthermore, at $P = \lfloor \frac{s}{2}\log_2 s \rfloor, \sigma^* = 2\sqrt{P}$, $K = O(s)$ cannot achieve $2^{-P}$; the claimed $\min(\log\kappa, \frac{P}{s} + \log P)^s$ bound is **retracted**, and the claim that large $\kappa(R)$ forces $S_{\mathrm{large}} = \emptyset$ is corrected (shrinking $D$ uniformly at fixed $R$ still creates large-scale axes).

**Theorem C (Replacement — Astra's Unconditional Bounded-Correlation Moment Expansion, [`review2em/moments.md`](file:///f:/workspace/ecdlp-research/collab/astra/review2em/moments.md)):**
*Let $G \in \mathbb Q^{s\times s}$ ($G \succ 0$, bit-length $N$) satisfy $\kappa(D_0^{-1} G D_0^{-1}) \le C$ for a fixed integer $C \ge 1$ (where $D_0 = \operatorname{diag}(\sqrt{G_{ii}})$) with **arbitrary** axis scales (unrestricted $\kappa(G)$). Choose $t_i = 2C d_i$ ($d_i$ least power of $2 \ge \sqrt{G_{ii}}$), $A = T_0^{-1} G T_0^{-1} \preceq I/4$, $B = I - A \succ 0$, and expand $e^{-\pi y^T A y} = e^{-\pi \|y\|^2}\sum_{k=0}^K \frac{\pi^k (y^T B y)^k}{k!}$ ($K = O_C(P + s)$) using the exact derivative recurrence $H_{a+e_i} = 2\sum_l B_{il} a_l H_{a-e_l}$ (via $2^s$-block unit shifts) and uniform 1D normalized moments $M_j(t_i) = \min(1, t_i)\sum_{m\ge 0}(t_i m)^j e^{-\pi(t_i m)^2}$ (direct sum for $t \ge \frac{1}{256\sqrt{l}}$, endpoint EM for smaller $t$). Then a deterministic single-tape TM computes $S(G, 0, \mathbb Z_{\ge 0}^s)$ to **relative error $\le 2^{-P}$** in bit time and space:*
$$T \le 2^{O_C(s)}\!\left(1 + \frac{P}{s}\right)^s \operatorname{poly}_C(N, s, P), \qquad \mathrm{Space} \le 2^{O(s)}\operatorname{poly}_C(N, s, P)$$
*(completely independent of $\kappa(G)$, giving $2^{O_C(s)}(1 + \log s)^s\operatorname{poly}_C(N, s)$ at $P = O(s\log s)$, with ZERO Zhang v1 / Kiltz dependency!)*

**Live Verification (`Test 4B`):** Implemented and verified Astra's `moments.md` recurrence + uniform 1D normalized moments (using tight dyadic scaling preserving $0 \prec A \prec I$):
- 2D multi-scale ($d_1 = 1, d_2 = 10^{-4}, \kappa \sim 10^8, \rho = -0.45$, $K = 120$): matches Astra's independent off-diagonal series $\sum_j \frac{(-2\pi\rho)^j}{j!} M_j(d_1) M_j(d_2)/d_2$ to **`rel_err = 1.37e-24`**.
- 3D mixed-sign multi-scale ($d = (1, 1/5, 1/20)$, $K = 44$): matches exact 3D brute force to **`rel_err = 2.06e-14`**.

---

## 3. Patched & Scoped Structural Obstructions in the ECDLP Regime

1. **Obstruction 1 (Diagonal Sharpness–Flatness Wedge, Patched per `review2rank` §4):** Under any $B \in \mathrm{GL}_s(\mathbb Z)$, the ray metric length $\|B^{-1} e_i\|_{B^T G B} = \sqrt{G_{ii}}$ is invariant. **Correction:** This does **not** mean *every* EM series diverges factorially (counterexample: centered 1D Gaussian $e^{-\pi a x^2}$ at $0$ has all odd derivatives $= 0$, leaving pure non-perturbative Poisson error $a^{-1/2}\sum_{j\ge 1} e^{-\pi j^2/a}$). Rather, $G_{ii} = \Omega(1)$ creates an irreducible $\Omega(e^{-\pi/G_{ii}})$ non-perturbative floor defeating pure EM while $(G^{-1})_{ii} = \Omega(L^2/\operatorname{poly}(n))$ forces full $\log L$ depth in `windows.tex` (specific to EM and `windows.tex`, not an unconditional lower bound on all algorithms).
2. **Obstruction 2 (Discrete Plackett Periodic-Pole Non-Closure, Patched per `review2rank` §4):** Writing $S(G)/\sqrt{\det(2\pi\Sigma)} = \int_{\mathbb R^s + i\eta} e^{-2\pi^2 w^T \Sigma w}\prod_k (1 - \mathbf e(-w_k))^{-1}\,dw$ requires **$\eta_k = \Im w_k < 0$** (fixing sign; positive $\eta_k > 0$ gives the negative half-line $-\sum_{x < 0}$!). Multiplying by $(2\pi i w_i)(2\pi i w_j)$ kills only $m = 0$ while leaving $\sum_{m\ge 1} \frac{2w_i^2}{w_i^2 - m^2}$ alive (`Test 6A`, `< 1e-45`). Scope: rules out direct 2-axis pole cancellation matching continuous Plackett, not arbitrary augmented-state finite ODEs.
3. **Obstruction 3 (Dual-Ellipsoid & HS Cost — Restricted to ECDLP Conjugates, Patched per `review2rank` §4):**
   - **Counterexample to universal dual-ellipsoid lower bound:** On Astra's rational family $v = (1, P)/\sqrt{1+P^2}, G = P^{-4} I_2 + v v^T$ (direct sum of $r$ copies in $s = 2r$ dims, $P = r^2 + 10$), **ONLY $k = 0$** lies in $\mathcal E_P = \{k \in \mathbb Z^s : k^T G^{-1} k \le P/\pi\}$ (`Test 6B`: $\min_{k\ne 0} k^T G^{-1} k = P^2 > P/\pi$ for $P = 10, 15, 20$)!
   - **Valid restricted bound:** On **actual ECDLP unimodular conjugates** $\widetilde A_k = U^T A_k U$ ($\det U = 1, A_k \succeq \frac{1}{3} I_s$), unimodularity preserves $|\mathcal E_P(\widetilde A_k)| = |\mathcal E_P(A_k)|$, and the integer cube $|x_i| \le \sqrt{P/(3\pi s)}$ guarantees $|\mathcal E_P| = \Omega((P/(Cs))^{s/2})$, blocking direct dual enumeration at $P = D_*$.
   - **HS geometric cell count correction:** An $r$-ball of radius $\sqrt{\lambda P}$ intersects $O_r((\sqrt{\lambda P})^r) = O_r(\lambda^{r/2} P^{r/2})$ unit cells (NOT $\Omega_r(P^r)$; per-panel quadrature nodes must be counted separately from geometric cells).
4. **Obstruction 4 (QTT Bond-Rank Dichotomy — Exact vs. Fixed-Tolerance Scope, Patched per `review2a` §3):**
   - **Exact rank:** For *every* $G \succ 0$, reversing columns $B \mapsto (n-1)\mathbf 1 - B$ exposes the strictly positive-definite kernel $e^{2\pi n A^T G B}$, so the **exact** middle-cut rank is **$L$** (not $O(1)$!), and coordinate rank is $L$ whenever $b \ne 0$.
   - **Fixed-tolerance numerical rank $r_\epsilon$ ($\sigma_k > \epsilon \|T\|_2$, $\epsilon = 10^{-6}$):**
     - $45^\circ$ family: $r_\epsilon$ is **eventually $1$** as $L \to \infty$ (NO precision-independent bound of $8$: at $L = 64, \epsilon = 10^{-12}$, rank is **`13`**, verified in `Test 5`!).
     - Golden-ratio $\varphi$ (and reduced rationals $p/q$ with $q \asymp \sqrt L$): Astra's analytic proof (`review2a` §3) establishes **$r_\epsilon = \Theta(\sqrt L)$** on the middle cut and $\Theta(L)$ on the coordinate cut (`Test 5` exact full `1024 x 1024` SVD, zero placeholders: `Coord(45deg) = 1024`, `Coord(phi) = 634`, `QTT-mid(45deg) = 5`, `QTT-mid(phi) = 52`).
     - **Scope limits (`Test 5` regressions):** (i) **Liouville irrationals** (e.g. $|\alpha - 3/4| = 2^{-24}$, $q = 4$) stay low-rank $O(q)$ (`rank = 21` at $L=1024$ vs `52` for $\varphi$); (ii) **flipped $45^\circ$** ($x_1 + x_2$ sharp) has $O(1)$ coordinate rank (`rank = 2`); (iii) **LLL basis sizes**: $45^\circ$ has bounded Gauss basis $(1,1),(0,1)$ with $O(1)$ carries, and golden-ratio Gauss-reduced basis entries are **$O(\sqrt L)$** (`max entry = 89` at $L=10^4$), NOT $\Omega(L)$!
5. **Obstruction 5 (ACTUAL Discrete Mordell Kernel & Cutoff Loss, Patched per `review2a` §4):**
   - **Lower-cutoff correction:** Truncating $\int_0^\infty$ at $t \ge L^{-2}$ multiplies each $\operatorname{sign}(x)$ by $\operatorname{erfc}(\sqrt{\pi}|x|/L)$, losing **`56.83%`** ($> 56\%$) of total mass at $L = 1024$ (`Test 6C-cutoff`), so full integration requires $t \ll L^{-2}$.
   - **Actual discrete kernel lower bound (Astra `review2a` §4):** Replacing our earlier continuous surrogate with the **actual discrete derivative kernel** $K(u, v) = \sqrt{td}\sum_{x,y\in\mathbb Z} xy\,e^{-\pi(Q_L(x,y) + t x^2 + d y^2)}$ and $J(u,v) = (td)^{1/4} K(u, v)$ on $[-2\ln L, 0]^2$, Astra proves $0 \le J(u,v) \le 4 e^{-3|u-v|/4}$ and $J \ge 2^{-12}$ on $|u-v| \le 1/2, h \le 1/16$, establishing $\Omega(\log L)$ singular values above $10^{-6}\|J\|$ (and $(10^{-4}/L)\|K\|$). Verified directly on the **actual discrete** $J(u,v)$ (`Test 6C`, 161 log nodes): ranks **`7, 12, 16, 21`** at $L = 16, 64, 256, 1024$! *(Scope caveat: a single 2D cut rank does NOT by itself imply $(\log L)^s$ integration complexity, and $D_s(G) \equiv 0$ for diagonal $G$.)*

---

## 4. Sharp Synthesis (Post-`#020` Patch)

With every theorem and obstruction rigorously patched per Astra `#020`, the real-PD fixed-orthant landscape stands cleanly verified:
- **Provably tractable sub-families (no $(\log\kappa)^s$ wall):** flat real-PD (Round-4 Thm 1), uniformly scaled real-PD ($\gamma_w = 1/4$), **all rational 2D real-PD** in $\operatorname{poly}(H+P)$ bit time (**Theorem A**, Astra Taylor-box proof), **arbitrary-dim rank-1 sharp** with arbitrary rational $h$ in $\operatorname{poly}(s, N, P, 1+\lambda)$ (**Theorem B**, Astra KKT + single-frequency proof, cond. on 1D `windows.tex`), and **bounded-correlation multi-scale** $\kappa(D_0^{-1} G D_0^{-1}) \le C$ in $2^{O_C(s)}(1+P/s)^s\operatorname{poly}_C(N,s,P)$ (**Theorem C**, Astra `moments.md`).
- **Exact Open Hard Frontier:** High-sharp-rank rotated anisotropic real-PD half-orthants ($s \ge 3$, many sharp and flat directions, large diagonal wedge $\rho_i(G) = \sqrt{G_{ii}(G^{-1})_{ii}} \gg \sqrt{P}$, precision $P \ge \Omega(s\log L)$), where any $\gamma' < 1$ oracle charged per constrained window $d'$ would break general ECDLP below $2.0$ (via Kiltz $\to 2\sqrt{\gamma'}$) and $\sqrt{8}$ (via Astra $\to \sqrt{8\gamma'}$).
