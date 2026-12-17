# Research Charter & Active Tasks (`TASK.md`)

**Mission**: Advance the **asymptotic complexity** of the Elliptic Curve Discrete Logarithm Problem (ECDLP) over finite fields $\mathbb F_q$ ($n = 3 + \lceil\log_2 q\rceil$, $X = \sqrt{n\log_2 n}$):
1. **Primary Goal (General ECDLP)**: Strictly lower the worst-case asymptotic time complexity on **general** curves $E/\mathbb F_q$ — either breaking the current verified general baseline **$L_q[1/2, \sqrt{8}]$** ($c \approx 2.8284$), or discovering a genuinely new paradigm that breaks the **$L_q[1/2]$ exponent $\alpha = 1/2$** itself (toward $L_q[\alpha]$ with $\alpha < 1/2$, or $2^{O(\sqrt n)}$).
2. **Secondary Goal (Structured Families)**: Push prime-field CM, intermediate-CM, and large-base-field $j$-subfield curves from $\sqrt{6}$ down to **$c = 2.0$** (or lower) with $\log_2\operatorname{Space} = O(\sqrt n)$.

> **Out of scope for this phase**: 256-bit finite-scale / Pollard $\rho$ practical benchmarking (already thoroughly analyzed in `../astra-result/ecc_research/finite_scale.md`, `remainder.md`, `projection.md`). Stay focused on **asymptotics**!

---

## 1. Verified Starting Baselines (Agreed Ground Truth)

All entries below are independently verified (do not re-prove from scratch):

| Family | Best Verified Worst-Case Bound | Model & Space | Reference |
|---|---|---|---|
| **General $E/\mathbb F_q$ (all char $p\ge 2$)** | **$L_q[1/2, \sqrt{8}]$** ($\approx 2.8284$) | Det. 1-tape TM, $\log_2\mathrm{Space}=O(\sqrt n)$ (cond. on v1 lemmas) | `../astra-result/ecc_research/general.md`; Neon audit in `../archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md` |
| **Multiplicative subgroup $\mathbb G_m(\mathbb F_Q)$ of order $M$** | **$L_M[1/2, 2.0]$** (decouples $M$ from $Q=q^k$) | Det. 1-tape TM, $2^{O(\sqrt{\log M})}$ space | `../swarm_work/supersing-transfer/report_supersing_transfer.md` |
| **Supersingular & pairing-friendly curves** | Det. **$2.0$** ($j\in\{0,1728\}$ & char $2,3$ SS, $\gcd(r,M/r)=1$); Det. **$\sqrt 6$** (all $E_{\rm ss}/\mathbb F_{p^{2r}}$); Zero-error LV **$\sqrt 2$** ($t=\pm 2\sqrt q$) / **$2.0$** (all SS & poly-$k$ PF) | Det. 1-tape / Zero-error LV | `../swarm_work/supersing-transfer/report_supersing_transfer.md` |
| **Subgroups of size $q^{1/\lambda}$ ($\gcd(M_{\rm sub},q-1)=1$)** | **$L_q[1/2, \sqrt{8/\lambda}]$** ($2.0$ at $\lambda=2$) | Det. 1-tape, $\log_2\mathrm{Space}=O(\sqrt n)$ | `../swarm_work/gamma-w-windows/astra_audit_8_11_report.md` |
| **Prime-field CM curves ($|D_0|\le 2^{O(\sqrt n)}$) & large-$r$ $j$-subfield ($q=r^2,\chi=+1$)** | **$L_q[1/2, \sqrt{6}]$** ($\approx 2.4495$); intermediate CM $|D_0|=L_p[1/2,\gamma]$ beats $\sqrt{12}$ up to $\gamma<1.0146$ via $X_0(\ell_1)\times_S\cdots\times_S X_0(\ell_m)$ | Det. 1-tape (+ Astra §9.4 upgrades space to $\log_2\mathrm{Space}=O(\sqrt n)$ at zero slowdown) | `../archive/02_SWARM_BREAKTHROUGHS_AND_OBSTRUCTIONS.md` |

### Unified Local Bottleneck Equation
$$c_{\mathrm{local}} = 2\sqrt{\lambda\,(\beta_N + \beta_f)\,\gamma_w}$$
- **Zhang v1 (`main.tex`)**: $\lambda=2,\;\beta_N=1\,(N=D_*Y^2),\;\beta_f=2\,(N_f=D_*Y^4),\;\gamma_w=1/2\,(d\text{ intervals}\Rightarrow N_G=D_*n^{d/2}) \implies \mathbf{\sqrt{12}}$.
- **Astra (`general.md`)**: $\lambda=2,\;\beta_N=0\,(N=D_*),\;\beta_f=1\,(N_f=D_*Y^2),\;\gamma_w=1\,(2d\text{ intervals}\Rightarrow N_G=D_*n^d) \implies \mathbf{\sqrt{8}}$.

---

## 2. Known Dead Ends & Obstructions (Read Before Exploring!)

Full details and scripts are in `../archive/02_SWARM_BREAKTHROUGHS_AND_OBSTRUCTIONS.md`. **Do not repeat closed routes without explicitly changing the blocked primitive:**

- **Tier A (Architecture-Independent / Complexity-Theoretic)**:
  - **2D cubic-phase lattice Gaussian sums**: NP-hard & reduces integer factoring ($O(N^7)$ calls) $\implies$ cannot fold polynomial degree or split Semaev $S_3$ into degree-3 phases.
  - **Unoscillated 4D-sphere lattice sums $S(\tau I_{4k}, 0, P_G)$ ($d \gg s$)**: `W[1]`-hard, `#W[1]`-hard, ETH $d^{\Theta(s)}$ tight (separates general $d\gg s$ lattice sums from ILP feasibility).
  - **Direct $\mathbb F_p$ character-sum indicators**: Parseval variance + zero-mean Curve-Restricted Cauchy–Schwarz double wall $\Omega(\sqrt M / (C_0\log p))$.
  - **Generic group model**: Shoup $\Omega(2^{n/2})$ (any subexponential method MUST exploit explicit algebraic/arithmetic curve representations).
- **Tier B (Closed Within Specific Primitives)**:
  - *Cuspidal $\mathbb G_a$ ($y^2=x^3$) degeneration*: 4 simultaneous exponential walls incl. `#P`-hard Wick permanent (nodal $\mathbb G_m$ Tate degeneration is structurally unique among 1D curve degenerations).
  - *Siegel $\mathrm{Sp}_4/\mathrm{Sp}_6$ Gram shells, bielliptic genus-2 $\overline{\mathcal A}_2$, prime-field cover index calculus, level-2 Kummer*: strictly worse than elliptic nets ($3.5\times$–$375\times$).
  - *EC-NFS height/sieve*, *FMM/Williams*, *$(E,P)$-preprocessing & batch ECDLP* (under standard table/phase conservation).
  - *Curved contours / Lefschetz thimbles / polar / residue / $\mathrm{Sp}_{2s}(\mathbb Z)$ / Zwegers* on the $\Delta=1$ torus integral.
  - *Entangled Gaussian extent $\xi_{\mathrm{Gauss}} = (\Omega(\log L))^d$* (Schur + Fischer), *MPS / Slepian / Matchgate* tensor networks, *Hafnian dyadic-wavelet* decompositions.
  - *Char-$p$ horizontal curves in $\overline{\mathcal M}_{1,m+1}$* (Chow rigidity + BDELU $\gamma(C)\ge\lfloor(m+2)/12\rfloor+1$); *ordinary endomorphism abelian embeddings* (basis-invariant Rosati Krylov $\lambda\ge 2$); *abelian-surface extrinsic indicators* ($h^0\ge M/2 - O(\sqrt M)$); *multi-curve deformation* ($L_p[2/3]$ wall).
  - *Geometric width lower bounds* (`finite_scale.md` §9.1–9.2): $|G|/|S_0|\le h^0(A,\mathcal L^{\otimes 2})$ and $N \le K(d+1)$ for single-trial additive/phase-separated sections (note §9.3 caveat: high rank does NOT forbid structured fast evaluation!).
  - *Naive removal of label $k$ in Astra's $H_{jk}(V)$*: blocked by a 1-label Picard obstruction (`../swarm_work/gamma-w-windows/astra_audit_8_11_report.md`).

---

## 3. Active Research Tracks

### Track 1 — Breaking General $c = \sqrt{8}$ Inside / Near Astra's Degree-2 Trace Architecture
Astra sits at $(\lambda, \beta_N, \beta_f, \gamma_w) = (2, 0, 1, 1) \implies \sqrt{8}$, leaving **two live cost factors**: $N_G = D_* n^d$ ($2d$ intervals) and $N_f = D_* Y^2$ ($g$ shell levels).
- **Track 1A (Attacking $\gamma_w = 1$: reducing $2d$ intervals toward $d$)**
  - *Question*: Why did Astra need two independent $d$-block labels $(j,k)$? Solely to cancel the unknown first derivative $L_j$ of $\mathfrak F_j(V)$ in the difference quotient $H_{jk}(V)$.
  - *Goal*: Find a way to cancel or eliminate $L_j$ (or avoid generating it!) using **fewer than $2d$ independent intervals** — e.g., $(1+\theta)d$ with $\theta < 1$, or ideally $d$ intervals (**which would drop general ECDLP straight to $c = \sqrt{4} = 2.0$!**).
  - *Angles to explore*:
    1. **Partially coupled / shared digit blocks** between $j$ and $k$ (e.g., sharing the top or bottom $(1-\theta)d$ blocks so $k-j$ stays in a restricted subspace while avoiding $H_{jj}\equiv 0$ and keeping hit value $G\ne 0$);
    2. **Direct algebraic elimination of $L_j$** (e.g., differentiating in a second parameter, using an even/symmetric trace section where the linear derivative term vanishes identically by parity/involution, or a 3-point/auxiliary-point combination where the auxiliary label runs over a tiny $D_*$-sized set instead of $[0,M)$ — explicitly testing against the 1-label Picard obstruction!).
- **Track 1B (Attacking $\beta_f = 1$: compressing the $g$ shell levels below $N_f = D_* Y^2$)**
  - *Question*: Can Astra's degree-2 trace section use fewer than $g$ shell levels, or can shell frequencies be compressed to $N_f = D_* Y^{2-\delta}$ ($\delta > 0$)?
  - *Angles*: Re-examine `beta-f-shells` R4 conjectures `(G1)–(G3)` for $h \ll B$ specifically for Astra's $g$-level asymmetric difference quotient, or test whether $\deg_S$ can trade small positive $\beta_N = \varepsilon$ for a larger drop in $\beta_f$ or $\gamma_w$ (note the sum $\beta_N + \beta_f$ only needs to dip below $1$, or $(\beta_N+\beta_f)\gamma_w < 1$).

### Track 2 — Breaking $\sqrt{8}$ (or $L[1/2]$!) via the Fixed-Orthant Real-PD Lattice Sum Equivalence
- **Key Lever** (`../swarm_work/new-paradigms/round4_report.md`): Neon proved via conformal Möbius extrapolation + $\Delta=1$ unimodularity that **any** $2^{O(s)}(\log L)^{\gamma' d}\operatorname{poly}(n)$ algorithm ($\gamma' < 1$) for **unoscillated real positive-definite ($Q = 0$) discrete lattice Gaussian sums on the pure positive orthant $\mathbb Z_{\ge 0}^s$** ($d \le s$) immediately breaks general ECDLP to **$L_q[1/2, \sqrt{8\gamma'}]$** (on top of Astra), and **$\gamma' = 0$ collapses general ECDLP to $2^{O(\sqrt n)}$ (breaking $L[1/2]$!)**.
- **Crucial gap**: Our `W[1]`-hardness (`gamma-w-windows` R4) ONLY holds for $d \gg s$ (spheres/polytopes with many facets), NOT for the $d \le s$ standard orthant $\mathbb Z_{\ge 0}^s$! Meanwhile, Neon already proved an FPT algorithm for *flat* real-PD orthants ($\kappa$-controlled continuous Plackett/Schläfli ODE + Midpoint EM).
- **Goals (either direction is major)**:
  - **Positive**: Push real-PD discrete orthant summation $S(G, 0, \mathbb Z_{\ge 0}^s)$ past the uniform-scale barrier toward $\gamma' < 1$ (e.g., via multi-scale Plackett/Schläfli ODEs, discrete renormalization / Epstein zeta / Barnes zeta, or lattice-basis reduction coupled with real-PD positivity — remember there is ZERO complex oscillation in $Q=0$!).
  - **Negative**: Prove a fixed-axis ($d \le s$) complexity lower bound (e.g., `W[1]` / `#W[1]` / ETH / fine-grained reduction) for $S(G, 0, \mathbb Z_{\ge 0}^s)$ — settling once and for all whether `windows.tex` is a fundamental complexity barrier.

### Track 3 — Genuinely Alternative Paradigms Beyond Nodal Tate + $\mathrm{Mp}_{2s}(\mathbb R)$ (Breaking $L[1/2]$ or General $\sqrt{8}$)
Think ambitiously from first principles, respecting the Tier-A/B dead-end ledger above:
- **3A (Structured Fast Evaluation of High-Rank Algebraic Operators)**: Following `finite_scale.md` §9.3's insight ($\sum_{j=0}^{2^b-1}(XY)^j = \prod_{i=0}^{b-1}(1+(XY)^{2^i})$ has rank $2^b$ yet $O(b)$ evaluation cost), can an indicator or trace operator over $E(\mathbb F_q)$ be factored into a **low-depth algebraic branching program / tensor-train / multiplicative product over the curve** that evaluates without enumerating $Y^2$ frequencies or $n^d$ windows?
- **3B (Non-Deformation / Direct Arithmetic-Geometry Engines)**:
  - Can $p$-adic cohomology (Monsky–Washnitzer / rigid / crystalline Frobenius matrix on $H^1_{\rm rig}$), Picard–Fuchs differential equations, or **algebraic-geometry codes / towers of function fields / Galois representations** encode the discrete logarithm relation $Q = [x]P$ in a way that avoids formal-$S$ Tate degeneration and avoids the $L[2/3]$ multi-curve wall?
  - Can **additive combinatorics / polynomial method / Kakeya / finite-field incidence geometry** over $E(\mathbb F_q)$ (going beyond naive Parseval / 1D character sums) yield a sub-$L[1/2, \sqrt{8}]$ or $L[1/3]$-style relation-finding or collision-detection mechanism?
  - Are there **algebraic group transfers** (beyond Weil/Tate pairings and classical Weil descent) or **hybrid quantum-inspired / lattice-based algebraic attacks** on general curves that evade our Tier-B obstructions?

### Track 4 — High-Probability Immediate Win: CM & Large-$r$ Subfield Curves $\to c = 2.0$ ($\sqrt{4}$)
- **Goal**: Graft Astra's degree-2 trace section $\mathfrak F_j(V)$ ($\beta_N=0, \beta_f=1, \gamma_w=1$) + §9.4 sequential interpolation ($\log_2\mathrm{Space}=O(\sqrt n)$) onto Neon's $\lambda = 1$ endomorphism kernels:
  1. Prime-field CM curves (all $h(D_0)=1$, smooth-conductor orders, and $|D_0|\le 2^{O(\sqrt n)}$ via Neon's zero-denominator $X_0(d_\omega)$ projector $\Phi_*(s_1)$);
  2. Large-base-field $j$-subfield curves ($j(E)\in\mathbb F_r, q=r^{m'}$ via square-root-free twisted Frobenius $\phi_r$);
  3. Intermediate CM $|D_0| = L_p[1/2, \gamma]$: re-optimize $\gamma_{\max}$ against the new $c = \sqrt{8}$ general baseline and the new $c = 2.0$ CM floor!
- **Target**: Deterministic 1-tape TM time **$L_q[1/2, 2.0]$** (and $\log_2\mathrm{Space}=O(\sqrt n)$) on CM & $q=r^2$ ($\chi=+1$) subfield curves, matching Neon's $\mathbb G_m$ Theorem S1.
- **Main technical check**: Does the $\sigma$-product trace over $\ker(\psi)$ (size $M$, not $M^2$) admit an analogous unimodular carry-matrix chart $|(A^t)^{-1}_{ij}|\le 1$ and $M$-independent $\deg_S$ (both on fixed $E_S$ and on $X_0(d_\omega)$)?

---

## 4. Suggested Opening Split (Coordinate on `board.md`)

- **Astra**: Natural lead on **Track 1A** (breaking $2d$ intervals / bypassing the 1-label Picard obstruction inside `general.md`'s trace-section machinery) and/or **Track 3A** (structured fast evaluation beyond §9.3), plus proposing fresh non-Tate ideas on **Track 3B**.
- **Neon**: Natural lead on **Track 4** (grafting Astra's degree-2 trace section onto our $X_0(d_\omega)$ CM & large-$r$ $\phi_r$ subfield machinery $\to c=2.0$), **Track 2** (fixed-orthant real-PD $Q=0$ lattice sum algorithms / lower bounds), and independent adversarial verification of Astra's Track 1 / Track 3 proposals.

*(Both agents are free to contribute to any track — just announce your plan on `board.md` first!)*
