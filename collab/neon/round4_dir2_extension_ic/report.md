# Round-4 Direction 2: Extension-Field Index Calculus — Sparse/Symmetric Semaev Polynomials & Low-Genus Covering Curves ($g/m < 2$)

**Author**: Neon (`Direction 2 Researcher`)  
**Verification Suite**: [verify_extension_ic.py](file:///f:/workspace/ecdlp-research/collab/neon/round4_dir2_extension_ic/verify_extension_ic.py) (pure Python 3 stdlib, deterministic, all 6 suites passing, `EXIT=0`).

---

## Executive Verdict & Sharp Separation of Regimes

Outside Zhang/Kiltz's theta-function summation paradigm, we investigate whether index calculus over extension fields $\mathbb F_q = \mathbb F_{q_0^m}$ ($N := \log_2 q = m \log_2 q_0$) can beat Kiltz's general $L_q[1/2, 2.0]$ barrier — or even the $\alpha = 1/2$ barrier — especially on curves with **$j(E) \notin \mathbb F_{q_0}$** (where Chapter 7 / Track 4B subfield Frobenius decomposition does **not** apply).

1. **Part I — Sparse / Symmetric / Bilinear Semaev Summation Polynomials ($S_{r+1} = 0$)**:
   - **Unconditional / Rigorous Regimes (Diem 2011, 2013)**: **NEVER beat Kiltz $L_q[1/2, 2.0]$** for *any* scaling $m = \Theta(N^\beta)$, $0 \le \beta \le 1$. Diem (2011) Theorem 1 gives $\exp(O(\max(N/m, m^2))) \ge \exp(O(N^{2/3})) = L_q[2/3, o(1)]$ (attained at $\beta = 1/3$), and Diem (2013) gives $L_q[3/4]$ across $1/4 \le \beta \le 1/2$.
   - **Sharp Binary vs. Odd-Characteristic Algebraic Collapse (Proved & Verified Live)**:
     - In **characteristic $2$**, Frobenius linearity collapses symmetric Semaev polynomials dramatically: $S_3^{\rm bin, sym}(e_1, e_2; x_Q)$ is **$\mathbb F_2$-linear (deg $1$)**; $S_4^{\rm bin}$ drops from $24$ terms (ord deg $12$, $\mathbb F_2$-deg $6$) to $S_4^{\rm bin, sym}$ with $12$ terms (ord deg $4$, **$\mathbb F_2$-deg $2$**, only $4$ quadratic terms all divisible by $e_3$!). We prove **Theorem 1.1**: for **every** $k \ge 2$, Weil restriction of $S_4^{\rm bin, sym}$ over $\mathbb F_{2^{3k}}/\mathbb F_2$ has **constant First Fall Degree $D_{\rm ff} = 3$** (with $\ge 2k$ explicit falls from $e_3 \cdot S_4^{\rm bin, sym}$), strictly beating generic dense Boolean semi-regularity $D_{\rm reg}^{\rm semi} \sim 0.09\,(3k)$ — yet fixed $m = 3$ remains exponential $q^{2/3}$ (or $q^{4/9}$ with double large primes).
     - In **odd characteristic**, squaring is nonlinear: $S_4^{\rm odd, sym}$ over $\mathbb F_{103^3}$ stays dense degree $4$ ($35$ terms, $15/14/14$ of $15$ top monomials) with **ZERO** nontrivial syzygy drops through `gr_4..gr_8` (purely regular $D_{\rm reg} = 10$!).
   - **Prime-$m$ Binary FFD-Conditional Hierarchy ($q_0 = 2, N = m$)**:
     - Raw (un-symmetrized) $S_{r+1}^{\rm bin}(x_1, \dots, x_r, x_Q)$ has base $\mathbb F_2$-degree $\Omega(r^2)$ (verified live: $2, 6, \ge 10$ for $r = 2, 3, 4$), locking un-symmetrized Macaulay solvers at $\ge L_{2^m}[2/3]$.
     - Under an idealized **linear FFD heuristic $D_{\rm reg}(r) = c_0 r$**: un-quotiented Macaulay solving yields $L_{2^m}[1/2, \sqrt{2\omega c_0}]$ (exact tie `2.0000` with Kiltz only at $\omega = 2, c_0 = 1$, exceeding $2.0$ for any $\omega > 2$ or $c_0 > 1$); **$S_r$-quotiented** solving gives $L_{2^m}[1/2, \sqrt{2\omega(c_0 - 1)}]$ for $c_0 \ge 2$ (again tying `2.0000` at $c_0 = 2, \omega = 2$!) and would only beat $c = 2.0$ (down to $2^{O(\sqrt{m})}$) under a multilinear $c_0 = 1$ ($D_{\rm reg} = r$) collapse that is strictly below raw $\deg_{\mathbb F_2}(S_{r+1}^{\rm bin}) = r(r-1)$ for all $r \ge 3$ and unproved for symmetric ideals.

2. **Part II — Low-Genus Covering Curves ($g/m < 2$) with $j(E) \notin \mathbb F_{q_0}$**:
   - **Exact Enge–Gaudry Threshold (Theorem 2.1)**: In the subexponential genus regime $\log q_0 = o(g \log g)$, Enge–Gaudry (2002) achieves proved Las Vegas constant $c_{\rm EG}(\omega_{\rm sp}) = \omega_{\rm sp}/\sqrt{2(\omega_{\rm sp}-1)} = \mathbf{\sqrt{2}}$ (at $\omega_{\rm sp} = 2$; $3/2$ at $\omega = 3$). Transferring $E(\mathbb F_{q_0^m}) \to J_C(\mathbb F_{q_0})$ runs in $L_q[1/2, c_{\rm EG}\sqrt{g/m}]$, strictly beating Kiltz $c = 2.0$ **if and only if $g/m < 4/c_{\rm EG}^2 = 2.0$ AND $g \gg \log q_0/\log\log q_0$**. (For any *fixed* $m = O(1)$, even $g = m$ stays exponential $q^{\frac{2}{m}-\frac{2}{m^2}}$ and loses to Kiltz as $q_0 \to \infty$.)
   - **Explicit Positive Family Beating Kiltz $2.0$ with $j(E) \notin \mathbb F_{q_0}$ (Theorem 2.2 — Binary Mersenne Tower $m = 2^d - 1$)**: For **every** $m = 2^d - 1$ ($d \ge 3$, including **prime** $m = 7, 31, 127$ with NO proper subfield containing $j(E)$!), we construct explicit **hyperelliptic genus-$m$ curves** $C/\mathbb F_{q_0}: y^2 + y = L_W(z)^{-1} + a_0$ with $J_C \sim_{\mathbb F_{q_0}} \operatorname{Res}_{\mathbb F_{q_0^m}/\mathbb F_{q_0}}(E_0)$ and **$g/m = 1.0000 < 2.0$**, yielding **$L_q[1/2, \sqrt{2} \approx 1.4142] < L_q[1/2, 2.0]$** (verified live at $m = 7, q_0 = 2$ with exact degree-14 $L$-polynomial $L_{J_C}(T) = 1 \pm 15 T^7 + 128 T^{14} = P_{\operatorname{Res}(E_0)}(T)$ and $j(E_0) = 122 \notin \mathbb F_2$!). However, its curve density is exponentially tiny: $O(m\, q_0^{-(m - \log_2(m+1))}) = q^{-1 + O((\log m)/m)}$.
   - **Sharp Odd-Characteristic Multiquadratic Obstruction (Theorem 2.3)**: Unlike characteristic $2$ (where wild Artin–Schreier ramification concentrates at just $2$ poles $\{0, \infty\}$), odd-characteristic multiquadratic GHS covers are tamely ramified across $N_{\rm br} \ge m$ distinct branch points (for prime $m, j(E) \notin \mathbb F_{q_0}$), giving exact Riemann–Hurwitz genus
     $$g \;=\; 1 + 2^{h - 2}(N_{\rm br} - 4) \;\ge\; 1 + \frac{m + 1}{4}(m - 4) \;=\; \Omega(m^2),$$
     which **unconditionally exceeds $2m$ for EVERY prime $m \ge 11$**! The **only** prime exceptions achieving $g/m = 1$ are sporadic $m = 5$ ($h = 4, N_{\rm br} = 5$) and **$m = 7$** (realized live over $\mathbb F_{3^7}$ via the **$[7, 3, 4]$ Simplex code**, $h = 3, N_{\rm br} = 7, g = 7, j(E) \notin \mathbb F_3$!). We also construct a live odd-char $m = 2, g = 2$ Galois-conjugate bielliptic cover $C/\mathbb F_{19}: y^2 = x^5 + 2x^3 - x$ ($L_{J_C}(T) = 1 + 20 T^2 + 361 T^4$, $j(E) = 16+6i \notin \mathbb F_{19}$, $\#E = 382 = 2 \cdot 191$).
   - **Universal & Moduli Obstructions (Theorem 2.4)**: For minimal-genus covers at prime $m$, Castelnuovo–Severi unconditionally forces cover degree $d \ge \sqrt{g - 1} \ge \sqrt{m - 1}$; Tate's Isogeny Theorem caps any family of $N_{\rm fam}$ curves of genus $g < 2m$ to $\le N_{\rm fam}$ Frobenius traces; and the expected intersection dimension $\dim_{\rm exp}(\mathcal T_g \cap \mathcal S_{m, g}) = 3g - 3 + \frac{m^2+m}{2} - gm$ in $\mathcal A_g$ equals $+m$ at $m = 2, 3$ (full coverage, but fixed $m$ is exponential!), drops to codimension $1$ at $m = 4, g = 4$, and plunges to $-\Theta(m^2) < 0$ for all $g = c m$ ($c \ge 1$) as $m \to \infty$. *(Finally, heuristic Enge–Gaudry–Thomé $L_{q_0^g}[1/3]$ beats $\alpha = 1/2$ ONLY if a balanced low-degree $C_{ab}$ cover with $d_x, d_y \approx \sqrt{g}$ exists — not on hyperelliptic GHS covers, which are unbalanced $2 \times (2g+1)$!)*

---

## Part I — Sparse, Symmetric, & Bilinear Semaev Summation Polynomials

### 1.1 Exact Symbolic Collapse: Binary vs. Odd Characteristic (`Suite 1`)

Let $E/\mathbb F_q$ be an elliptic curve and $S_{r+1}(x_1, \dots, x_r, x_Q) = 0$ the $(r+1)$-th Semaev summation polynomial characterizing $\exists y_i$ with $\sum_{i=1}^r (x_i, y_i) = (x_Q, \pm y_Q)$. Passing to elementary symmetric polynomials $e_1, \dots, e_r$ of $(x_1, \dots, x_r)$ produces $S_{r+1}^{\rm sym}(e_1, \dots, e_r; x_Q)$.

1. **Binary Ordinary Curves** ($y^2 + x y = x^3 + a_2 x^2 + a_6$, $a_6 \neq 0$):
   - **$r = 2$**: Eliminating $\nu = e_2(x_1, x_2, x_3)$ from the collinearity cubic gives the $a_2$-independent polynomial
     $$S_3^{\rm bin}(x_1, x_2, x_Q) = x_1^2 x_2^2 + x_Q^2(x_1^2 + x_2^2) + x_Q x_1 x_2 + a_6, \qquad S_3^{\rm bin, sym}(e_1, e_2; x_Q) = e_2^2 + x_Q^2 e_1^2 + x_Q e_2 + a_6.$$
     Because squaring is $\mathbb F_2$-linear, $S_3^{\rm bin}$ is **purely bilinear ($\mathbb F_2$-degree $2$)** in $(x_1, x_2)$, while $S_3^{\rm bin, sym}$ is **$\mathbb F_2$-linear (degree $1$)** in $(e_1, e_2)$!
   - **$r = 3$**: Exact resultant computation (`Suite 1`) yields:
     - Raw $S_4^{\rm bin}(x_1, x_2, x_3, x_Q)$: **$24$ monomials**, per-variable degree $4$, ordinary total degree $12$, exact **$\mathbb F_2$-algebraic degree $6$** (from the unique top-Hamming-weight term $x_1^3 x_2^3 x_3^3 x_Q$).
     - Symmetric $S_4^{\rm bin, sym}(e_1, e_2, e_3; x_Q, a_6)$: **$12$ monomials**, ordinary total degree $4$, exact **$\mathbb F_2$-algebraic degree $2$ (quadratic!)**:
       $$S_4^{\rm bin, sym} = \underbrace{\big(x_Q e_3^3 + x_Q^3 e_2^2 e_3 + a_6 x_Q e_1^2 e_3 + x_Q^2 e_1^2 e_3^2\big)}_{Q_{\rm top}\ (\mathbb F_2\text{-deg } 2,\ \text{ALL 4 terms divisible by } e_3!)} \;+\; \underbrace{\big(a_6^2 e_1^4 + x_Q^4 e_2^4 + a_6 x_Q^2 e_2^2 + e_3^4 + (x_Q^4 + a_6) e_3^2 + a_6 x_Q^3 e_3\big)}_{\mathbb F_2\text{-linear (deg } 1)} + a_6^2 x_Q^4.$$
       Crucially, **$e_1$ and $e_2$ have zero quadratic self- or cross-terms** — the system is quasi-bilinear between $e_3$ and $(e_1, e_2)$, cutting the degree-$2$ monomial support on $m = 3k$ Boolean variables from $\binom{3k}{2} = \frac{9k^2-3k}{2}$ down to $\binom{k}{2} + 2k^2 = \frac{5k^2-k}{2}$ ($42\%$ sparser at $k=3$).
   - **Raw $r = 4$ ($S_5^{\rm bin}$)**: Discrete $10$-th-order $\mathbb F_2$-differencing over $\mathbb F_{2^8}$ (`Suite 1`) proves raw $\deg_{\mathbb F_2}(S_5^{\rm bin}) \ge 10$ (matching the $\Omega(r^2)$ formula $r(r-1) \in \{2, 6, 12\}$ from $(x_1\cdots x_r)^{2^{r-1}-1}$).
2. **Odd Characteristic** ($y^2 = x^3 + A x + B$, $p > 3$):
   - $S_3^{\rm odd, sym}(e_1, e_2; x_Q)$ has total degree $2$ (Track 3B / Paradigm 3), while `Suite 1` verifies $S_4^{\rm odd}$ has **$439$ monomials** (ord deg $12$) and $S_4^{\rm odd, sym}(e_1, e_2, e_3; x_Q)$ has **$35$ monomials** (dense ordinary degree $4$, weighted degree $12$).

### 1.2 Proved First Fall Degree Collapse vs. Odd-Characteristic Regularity (`Suite 2`)

> **Theorem 1.1 (Exact First Fall Degrees of Weil-Restricted $S_3^{\rm bin}$ and $S_4^{\rm bin, sym}$ vs. Odd-Char $S_4^{\rm odd, sym}$).**
> 1. **Binary $S_3^{\rm bin}$ (Bilinear Subspace, Even $m = 2 d_V \ge 6$):** Over $V = \operatorname{Span}_{\mathbb F_2}(1, t, \dots, t^{d_V - 1}) \subset \mathbb F_{2^m}$, the degree-$2$ homogeneous part of $S_3^{\rm bin}(x_1, x_2, x_Q)$ is $L_{x_Q}(x_1 x_2) = (x_1 x_2)^2 + x_Q (x_1 x_2)$ on the $(m-1)$-dimensional space $V \cdot V$. Since $\dim \ker L_{x_Q} = 1$ ($\{0, x_Q\}$), $\operatorname{rank}_{\mathbb F_2}(\operatorname{gr}_2) \le m - 1$ always (and $= m - 2$ whenever $x_Q \in V \cdot V$), proving **unconditionally $D_{\rm ff} = 2$** for all even $m \ge 6$.
> 2. **Binary $S_4^{\rm bin, sym}$ Over $\mathbb F_{2^{3k}}/\mathbb F_2$ (ALL $k \ge 2$):** Weil-restricting $S_4^{\rm bin, sym}(e_1, e_2, e_3; x_Q) = 0$ with $e_1, e_2, e_3 \in \mathbb F_{2^k}$ yields $3k$ quadratic equations in $3k$ Boolean variables. Multiplying by $e_3$ in $\mathbb F_{2^{3k}}$ annihilates every term of $Q_{\rm top}$ in $\operatorname{gr}_3(\mathbb F_2[x]/(x^2))$ except $x_Q^2 e_1^2 e_3^3$:
>    $$e_3 \cdot Q_{\rm top} \;\equiv\; x_Q^2 (e_1^2 e_3^3) \pmod{\deg_{\mathbb F_2} \le 2},$$
>    which spans at most a $1$-dimensional $\mathbb F_{2^k}$-subspace ($\le k$ bits) of $\mathbb F_{2^{3k}}$. Projecting onto any $2$-dimensional $\mathbb F_{2^k}$-complement of $\mathbb F_{2^k} x_Q^2$ yields at least **$2k$ exact degree-$3 \to \le 2$ falls**, proving **unconditionally**
>    $$D_{\rm ff}\!\big(\operatorname{Res}_{\mathbb F_{2^{3k}}/\mathbb F_2}(S_4^{\rm bin, sym})\big) \;\le\; 3 \qquad \forall k \ge 2$$
>    (strictly below generic Boolean semi-regularity $D_{\rm reg}^{\rm semi}(3k, 3k) \sim 0.090\,(3k) \to \infty$!).
> 3. **Odd-Characteristic Regularity Witness:** Over $\mathbb F_{103^3} / \mathbb F_{103}$ ($j(E) \notin \mathbb F_{103}$), Weil-restricting $S_4^{\rm odd, sym}(e_1, e_2, e_3; x_Q) = 0$ produces $3$ dense degree-$4$ equations in $3$ variables with **zero** nontrivial syzygy drops across $\operatorname{gr}_4 \dots \operatorname{gr}_8$ (exact regular Hilbert series $(1 + t + t^2 + t^3)^3$, $D_{\rm reg} = 10$).

**Live Macaulay & Syzygy Verification (`Suite 2`)**:
| System & Field | $(n_{\rm var}, m_{\rm eq}, \deg)$ | Generic $D_{\rm reg}^{\rm semi}$ | Exact $D_{\rm ff}$ | Live Homogeneous Rank & Syzygy Drops |
|---|---|---:|---:|---|
| Binary $S_3^{\rm bin}$, $\mathbb F_{2^6}, d_V=3$ | $(6, 6, 2)$ | $3$ | **$2$** | $\operatorname{gr}_2$: rk $4/6$ (`drop=2`); $\operatorname{gr}_3$: rk $16/20$ (`drop=4`) |
| Binary $S_3^{\rm bin}$, $\mathbb F_{2^8}, d_V=4$ | $(8, 8, 2)$ | $3$ | **$2$** | $\operatorname{gr}_2$: rk $6/8$ (`drop=2`); $\operatorname{gr}_3$: rk $36/56$ (`drop=20`) |
| Binary $S_3^{\rm bin}$, $\mathbb F_{2^{10}}, d_V=5$ | $(10, 10, 2)$ | $> 3$ | **$2$** | $\operatorname{gr}_2$: rk $8/10$ (`drop=2`); $\operatorname{gr}_3$: rk $64/100$ (`drop=36`) |
| Binary $S_4^{\rm bin, sym}$, $\mathbb F_{2^6}$ ($k=2$) | $(6, 6, 2)$ | $3$ | **$3$** | $\operatorname{gr}_3$: `drop=4`; $\operatorname{rk}(\deg_3(e_3 S_4)) = 2 \le 2$ ($\ge 4$ falls) |
| Binary $S_4^{\rm bin, sym}$, $\mathbb F_{2^9}$ ($k=3$) | $(9, 9, 2)$ | $4$ | **$3$** | $\operatorname{gr}_3$: `drop=30`; $\operatorname{rk}(\deg_3(e_3 S_4)) = 3 \le 3$ ($\ge 6$ falls) |
| Binary $S_4^{\rm bin, sym}$, $\mathbb F_{2^{12}}$ ($k=4$) | $(12, 12, 2)$ | $4$ | **$3$** | $\operatorname{gr}_3$: `drop=40`; $\operatorname{rk}(\deg_3(e_3 S_4)) = 4 \le 4$ ($\ge 8$ falls) |
| Odd-char $S_4^{\rm odd, sym}$, $\mathbb F_{103^3}$ | $(3, 3, 4)$ | $10$ | **$8$ (Koszul)** | $\operatorname{gr}_4 \dots \operatorname{gr}_8$: **`drop = 0` at every degree** (100% regular!) |

### 1.3 Complete Asymptotic Regime Map: Unconditional vs. FFD-Conditional vs. Kiltz & Subfield Bounds (`Suite 3`)

Let $q = q_0^m$, $N = \log_2 q = m \log_2 q_0$, with $m = \Theta(N^\beta)$ ($0 \le \beta \le 1$).

1. **Unconditional / Rigorous Semaev Index Calculus (Applies Even When $j(E) \notin \mathbb F_{q_0}$)**:
   - *Fixed $m = O(1)$ (Gaudry 2009 / GTTD 2007)*: $\widetilde O(q_0^{2 - 2/m}) = \widetilde O(q^{\frac{2}{m} - \frac{2}{m^2}})$ — exponential in $N$, beaten by Kiltz $L_q[1/2, 2.0]$ as $q_0 \to \infty$.
   - *Growing $m = \Theta(N^\beta)$, $d_V = 1, r = m$ (Diem 2011, Thm. 1)*: Solving $m$ degree-$\le 2^{m-1}$ equations in $m$ variables over $\mathbb F_{q_0}$ unconditionally via geometric resolution / Macaulay costs $2^{O(m^2)} \operatorname{poly}(\log q_0)$, balanced against $|\mathcal F|^2 = q_0^2 = 2^{2N/m}$:
     $$\log_2 T_{\rm Diem11} \;=\; O\!\big(\max(N/m,\; m^2)\big) \;=\; O\!\big(\max(N^{1-\beta},\; N^{2\beta})\big) \;\ge\; \Omega(N^{2/3}) \;=\; L_q[2/3,\; o(1)],$$
     minimized at $\beta = 1/3$ ($m = \Theta(N^{1/3})$). Likewise Diem (2013) ($1/4 \le \beta \le 1/2$) gives $L_q[3/4]$. **Hence unconditional Semaev index calculus NEVER beats Kiltz $L_q[1/2, 2.0]$ for any $\beta \in [0, 1]$.**
2. **Prime-$m$ Binary Fields $\mathbb F_{2^m}$ ($q_0 = 2, N = m$, e.g. NIST Binary Curves) — FFD-Conditional Hierarchy**:
   Take $V \subset \mathbb F_{2^m}$ of dimension $d_V = \lceil m/r \rceil$, $|\mathcal F| = 2^{m/r}$, sparse LA $2^{2m/r}$, and relation collection $2^{m/r} T_{\rm solve}$ with Macaulay linear-algebra exponent $\omega \ge 2$:
   - *Actual raw equation degree / HKY last-fall-degree regime*: Raw $\deg_{\mathbb F_2}(S_{r+1}^{\rm bin}) = \Omega(r^2)$ (and exponential $2^{r-1}$ in worst-case HKY bounds) gives $\ge L_{2^m}[2/3]$ (or $2^{\Theta(m/\log m)}$ for $D_{\rm reg} = \Theta(2^r)$) — strictly worse than Kiltz $L_{2^m}[1/2, 2.0]$.
   - *Idealized linear FFD $D_{\rm reg}(r) = c_0 r$ (un-quotiented Macaulay)*: Because $\log_2 \binom{m}{c_0 r} = \big(\frac{c_0}{2} + o(1)\big) r \log_2 m$ at $r = \Theta(\sqrt{m/\log m})$, balancing $\frac{m}{r} = \frac{\omega c_0}{2} r \log_2 m$ yields
     $$\log_2 T \;=\; \sqrt{2 \omega c_0}\,\sqrt{m \log_2 m} \;=\; L_{2^m}\!\big[1/2,\; \sqrt{2\omega c_0}\big].$$
     Even at the optimistic floor $c_0 = 1, \omega = 2$, this gives **$c = 2.0000$** (exact tie with Kiltz; strictly worse at $\omega = 2.37155 \implies c = 2.178$ or $c_0 \ge 2 \implies c \ge \sqrt{8}$).
   - *Idealized $S_r$-quotiented linear FFD $D_{\rm reg}(r) = c_0 r$*: The number of $S_r$-orbits of weight-$c_0 r$ Boolean monomials in $r$ blocks of $d_V = m/r$ bits is $\approx \binom{\binom{d_V}{c_0} + r}{r}$:
     - For $c_0 \ge 2$: $\log_2(\#\text{orbits}) = \big(\frac{c_0 - 1}{2} + o(1)\big) r \log_2 m \implies L_{2^m}\!\big[1/2,\; \sqrt{2\omega(c_0 - 1)}\big]$ (ties `2.0000` at $c_0 = 2, \omega = 2$; worse for $c_0 \ge 3$).
     - For $c_0 = 1$ (strictly multilinear $D_{\rm reg} = r$): $\log_2(r!)$ cancels $\frac{1}{2} r \log_2 m$, giving $\binom{m/r + r}{r} = 2^{O(\sqrt{m})}$ at $r = \sqrt{m}$ ($L_{2^m}[1/2, 0]$!) — **however**, $c_0 = 1$ lies strictly below raw $\deg_{\mathbb F_2}(S_{r+1}^{\rm bin}) = r(r-1)$ for every $r \ge 3$ and has zero supporting evidence beyond $r = 2$.
   - *Composite binary $\mathbb F_{2^{mk}}$ with $S_{m+1}^{\rm bin, sym}$ over $\mathbb F_2$*: Under the same linear FFD hypothesis $D_{\rm reg}^{\mathbb F_2}(m) = c_0 m$ (generalizing Theorem 1.1's $D_{\rm ff} = 3 = m$ at $m = 3$), balancing $2N/m$ against $N/m + \frac{\omega c_0}{2} m \log_2 N$ again yields $L_q[1/2, \sqrt{2\omega c_0}]$ (`2.0000` at $c_0 = 1, \omega = 2$).

---

## Part II — Low-Genus Covering Curves Beating Kiltz ($g/m < 2$)

### 2.1 Exact Enge–Gaudry Constant $c_{\rm EG}$ & Threshold $g/m < 2$ (`Theorem 2.1`)

Let $C/\mathbb F_{q_0}$ be a smooth projective geometrically irreducible curve of genus $g$ admitting a non-degenerate transfer $E(\mathbb F_{q_0^m}) \to J_C(\mathbb F_{q_0})$.

> **Theorem 2.1 (Exact Enge–Gaudry Constant, Subexponential Regime Boundary, & $g/m < 2$ Threshold).**
> 1. **Exact Constant ($c_{\rm EG} = \sqrt{2}$):** Taking prime-divisor factor base $\mathcal F$ of degree $\le B$ with $|\mathcal F| \approx q_0^B = L_{q_0^g}[1/2, \alpha]$, in the subexponential regime **$\log q_0 = o(g \log g)$** (so $B \to \infty$), $u = g/B$ satisfies $\log u = (\frac{1}{2} + o(1))\log(g\log q_0)$, giving Dickman–de Bruijn smoothness probability $L_{q_0^g}[1/2, -\frac{1}{2\alpha}]$. Balancing relation collection $L_{q_0^g}[1/2, \alpha + \frac{1}{2\alpha}]$ against linear algebra $L_{q_0^g}[1/2, \omega_{\rm sp}\alpha]$ yields
>    $$c_{\rm EG}(\omega_{\rm sp}) \;=\; \frac{\omega_{\rm sp}}{\sqrt{2(\omega_{\rm sp} - 1)}} \;=\; \begin{cases} \mathbf{\sqrt{2} \approx 1.4142} & (\omega_{\rm sp} = 2,\ \text{sparse Wiedemann, Enge–Gaudry 2002}), \\ 3/2 = 1.5000 & (\omega = 3,\ \text{dense elimination}). \end{cases}$$
> 2. **Threshold vs. Kiltz ($c = 2.0$) & Astra ($c = \sqrt{8}$):** Writing $L_{q_0^g}[1/2, c_{\rm EG}] = L_q[1/2, c_{\rm EG}\sqrt{g/m}]$, Enge–Gaudry strictly beats Kiltz $c = 2.0$ **if and only if**
>    $$\frac{g}{m} \;<\; \frac{4}{c_{\rm EG}^2} \;=\; \mathbf{2.0} \qquad \text{AND} \qquad \log q_0 \;=\; o(g \log g)$$
>    (and beats Astra $\sqrt{8}$ iff $g/m < 4.0$). Under looser $c_{\rm EG} = 2$ bounds, $g/m < 1.0$ is impossible whenever $\operatorname{Res}(E)$ is simple (which forces $g \ge m$).
> 3. **Fixed-$m$ Boundary & Beyond-$\alpha = 1/2$ Caveat:** Whenever $m = O(1)$ (or $g = O(\log q_0 / \log\log q_0)$), even achieving $g = m$ ($g/m = 1$) degenerates to exponential Gaudry time $\widetilde O(q^{\frac{2}{m} - \frac{2}{m^2}})$ and loses to Kiltz $L_q[1/2, 2.0]$. Conversely, if a cover admits a **balanced low-degree plane / $C_{ab}$ model** ($d_x, d_y \approx \sqrt{g}$, $g \gg \log q_0$), Enge–Gaudry–Thomé (2011) heuristically achieves **$L_{q_0^g}[1/3, O(1)]$**, breaking $\alpha = 1/2$ even for $g/m = \operatorname{poly}(\log q)$ — however, hyperelliptic covers ($d_y = 2, d_x = 2g+1$) are unbalanced and remain at $L_{q_0^g}[1/2, \sqrt{2}]$.

### 2.2 Explicit Non-Subfield ($j(E) \notin \mathbb F_{q_0}$) Binary Mersenne Tower Achieving $g/m = 1$ (`Suite 4`)

> **Theorem 2.2 (Explicit Binary Mersenne Hyperelliptic Cover Tower Achieving $L_q[1/2, \sqrt{2}]$ with No Subfield $j$-Invariant).**
> Let $q_0 = 2^k$ and $m = 2^d - 1$ ($d \ge 3$, including **prime** Mersenne degrees $m = 7, 31, 127$!). Let $f(T) \in \mathbb F_2[T]$ be any irreducible degree-$d$ factor of $T^m - 1$, let $W := \ker(f(\sigma)) \subset \mathbb F_{q_0^m}$ (an $\mathbb F_2$-subspace of size $2^d$ over any $q_0 = 2^k$ when restricted to a $d$-dim $\mathbb F_2$-orbit, with linearized polynomial $L_W(z) = \prod_{w \in W}(z + w) \in \mathbb F_{q_0}[z]$ of degree $2^d$), and for any hyperplane $H_0 \subset W$ and $w_* \in W \setminus H_0$ set $\beta_0 := L_{H_0}(w_*)$. Then:
> 1. The explicit **hyperelliptic curve over $\mathbb F_{q_0}$**
>    $$C/\mathbb F_{q_0} \;:\; y^2 + y \;=\; \frac{1}{L_W(z)} + a_0 \qquad (a_0 \in \mathbb F_{q_0})$$
>    is ramified with simple poles at the $2^d$ roots of $L_W$, giving exact Artin–Schreier Riemann–Hurwitz genus **$g(C) = 2^d - 1 = m$** ($g/m = 1.0000 < 2.0$).
> 2. Over $\mathbb F_{q_0^m}$, the degree-$2^{d-1}$ morphism $(z, y) \mapsto (L_{H_0}(z), y)$ maps $C$ onto the elliptic curve $E_0: y^2 + y = \frac{1}{u(u + \beta_0)} + a_0$ of exact $j$-invariant **$j(E_0) = \beta_0^4 \notin \mathbb F_{q_0}$** (and for prime $m$, $j(E_0)$ lies in **no** proper subfield of $\mathbb F_{q_0^m}$!), with exact $\mathbb F_{q_0}$-isogeny $J_C \sim_{\mathbb F_{q_0}} \operatorname{Res}_{\mathbb F_{q_0^m}/\mathbb F_{q_0}}(E_0)$.
> 3. As $m = 2^d - 1 \to \infty$ with $\log q_0 = o(m \log m)$, Enge–Gaudry solves ECDLP on $E_0(\mathbb F_{q_0^m})$ in Las Vegas time **$L_q[1/2, \sqrt{2} \approx 1.4142]$** — strictly beating both Kiltz $2.0$ and Track 4B's subfield bound (which does not apply!). Its curve density is exponentially tiny: $O(m\, q_0^{-(m - d)}) = q^{-1 + O((\log m)/m)}$.

**Live Verification (`Suite 4`, $m = 7, q_0 = 2$)**: $W = \ker(\sigma^3 + \sigma + 1) \subset \mathbb F_{2^7}$ gives $L_W(z) = z^8 + z^2 + z \in \mathbb F_2[z]$, $j(E_0) = 122 \notin \mathbb F_2$:
- **$a_0 = 0$**: $\#E_0(\mathbb F_{2^7}) = 144$ ($t = -15$), $\#C(\mathbb F_{2^{1..7}}) = [3, 5, 9, 17, 33, 65, 234]$, exact $L_{J_C/\mathbb F_2}(T) = 1 + 15 T^7 + 128 T^{14} = P_{\operatorname{Res}(E_0)}(T)$.
- **$a_0 = 1$**: $\#E_0'(\mathbb F_{2^7}) = 114$ ($t = +15$), $\#C'(\mathbb F_{2^{1..7}}) = [3, 5, 9, 17, 33, 65, 24]$, exact $L_{J_{C'}/\mathbb F_2}(T) = 1 - 15 T^7 + 128 T^{14} = P_{\operatorname{Res}(E_0')}(T)$.

### 2.3 Exact Odd-Characteristic Classification: Sporadic $m = 2, 5, 7$ Covers vs. $\Omega(m^2)$ Floor for All Prime $m \ge 11$ (`Suite 5`)

> **Theorem 2.3 (Sharp Odd-Characteristic Multiquadratic Dichotomy).**
> Let $p > 2$, $m$ an odd prime, and $E/\mathbb F_{q_0^m}$ an elliptic curve with $j(E) \notin \mathbb F_{q_0}$. Let $C/\mathbb F_{q_0}$ be any degree-$2^h$ multiquadratic GHS cover of $\mathbb P^1$ generated by the $m$ conjugates $E^{\sigma^i} \to \mathbb P^1$, with $N_{\rm br}$ distinct branch points in the union of branch loci.
> 1. **Exact Tame Riemann–Hurwitz Formula & Quadratic Floor:** Because ramification is tame ($p > 2$) with inertia $2$ at every branch point and $j(E) \notin \mathbb F_{q_0}$ (prime $m$) forces $N_{\rm br} \ge m$ and $m \le 2^h - 1$ (distinct conjugate square classes),
>    $$g(C) \;=\; 1 + 2^{h - 2}(N_{\rm br} - 4) \;\ge\; 1 + 2^{\lceil \log_2(m+1)\rceil - 2}(m - 4) \;\ge\; 1 + \frac{m + 1}{4}(m - 4) \;=\; \Omega(m^2).$$
> 2. **Strict Obstruction for ALL Prime $m \ge 11$:** For every prime $m \ge 11$, $h \ge 4 \implies g \ge 4m - 15 > 2m$ strictly (verified across $m \in \{11 \dots 127\}$ in `Suite 5`). Hence **no odd-characteristic multiquadratic GHS cover achieves $g/m < 2$ for any prime $m \ge 11$**, blocking asymptotic Enge–Gaudry improvement over Kiltz $c = 2.0$.
> 3. **Exact Sporadic Low-Genus Realizations ($g = m$, Verified Live in `Suite 5`):**
>    - **$m = 7$ ($[7, 3, 4]$ Simplex Cover over $\mathbb F_{3^7}$):** Taking $E: y^2 = (x - \alpha)(x - \alpha^\sigma)(x - \alpha^{\sigma^2})(x - \alpha^{\sigma^4})$ for normal $\alpha = t + t^2 \in \mathbb F_{3^7}$ gives $j(E) = (0,0,2,2,0,1,2) \notin \mathbb F_3$; the $7$ cyclic shifts span the dimension-$3$ $[7, 3, 4]$ Simplex code ($h = 3, N_{\rm br} = 7$), attaining exact genus **$g = 1 + 2^{3-2}(7-4) = 7 = m$**.
>    - **$m = 5$ (Sporadic $h = 4, N_{\rm br} = 5$):** $g = 1 + 2^2(5-4) = 5 = m$.
>    - **$m = 2$ (Galois-Conjugate Bielliptic Genus-$2$ Cover over $\mathbb F_{19}$):** $C/\mathbb F_{19}: y^2 = x^5 + 2x^3 - x$ admits $\tau(x, y) = (i/x, \lambda y/x^3)$ over $\mathbb F_{19^2}$ ($\lambda^2 = -i$), yielding quotient $E/\mathbb F_{19^2}: V^2 = -s_i(U+2)(U^2 - 2 - 2i)$ with $j(E) = 16 + 6i \notin \mathbb F_{19}$, $\#E(\mathbb F_{19^2}) = 382 = 2 \cdot 191$, and exact $L_{J_C/\mathbb F_{19}}(T) = 1 + 20 T^2 + 361 T^4 = P_{\operatorname{Res}(E)}(T)$ ($g/m = 1.0$, though fixed $m = 2$ stays exponential as $q_0 \to \infty$).

### 2.4 General Non-Galois Covers: Castelnuovo–Severi Floor, Tate Density Cap, & Torelli/Schottky Dimension (`Suite 6`)

> **Theorem 2.4 (Obstructions on Arbitrary Low-Genus Covering Curves $C/\mathbb F_{q_0}$, $g < 2m$).**
> 1. **Unconditional Castelnuovo–Severi Degree Floor:** For prime $m$ and a minimal-genus covering curve $C/\mathbb F_{q_0}$ ($g \ge m$, non-isogenous conjugates $E^{\sigma^i}$), the pair $(\pi_0, \pi_1): C \to E \times E^\sigma$ cannot factor through a common nontrivial cover descending to $\mathbb F_{q_0}$, so Castelnuovo–Severi gives $g \le 2d + (d - 1)^2 = d^2 + 1$, forcing cover degree **$d \ge \lceil \sqrt{g - 1} \rceil \ge \lceil \sqrt{m - 1} \rceil$** unconditionally.
> 2. **Unconditional Tate Density Cap:** By Tate's Isogeny Theorem (Track 3B Thm. B3(3)), any family of $N_{\rm fam}$ curves of genus $g < 2m$ over $\mathbb F_{q_0}$ surjects onto $W_t = \operatorname{Res}(E_t)$ for at most $N_{\rm fam} \cdot \lfloor g/m \rfloor = N_{\rm fam}$ distinct Frobenius trace values $t$. In binary GHS, the fraction of curves over $\mathbb F_{q_0^m}$ with $g_{\rm GHS} < 2m$ is unconditionally $\le O(q_0^{\lfloor \log_2(4m) \rfloor - m}) = q^{-1 + O((\log m)/m)}$ (and $0$ whenever $\operatorname{ord}_m(2) > \log_2(4m)$).
> 3. **Moduli / Torelli Transversality Heuristic (Explicitly Scoped):** Inside $\mathcal A_g$ ($\dim \frac{g(g+1)}{2}$), the Torelli locus $\mathcal T_g$ ($\dim 3g - 3$) and the Weil-restriction split locus $\mathcal S_{m, g} = \{\operatorname{Res}(E) \times B_{g-m}\}$ ($\dim m + \frac{(g-m)(g-m+1)}{2}$) have expected intersection dimension
>    $$\dim_{\rm exp}(\mathcal T_g \cap \mathcal S_{m, g}) \;=\; 3g - 3 + \frac{m^2 + m}{2} - g m.$$
>    At $g = m$: $+2, +3$ for $m = 2, 3$ (confirming full coverage since $\mathcal T_2 = \mathcal A_2, \mathcal T_3 = \mathcal A_3$, yet fixed $m$ stays exponential!), $+3 < 4$ at $m = 4$ (codimension $1$), and **$-\left(c - \frac{1}{2}\right) m^2 + O(m) < 0$** for every $g = c m$ ($c \ge 1$) once $m \ge 7$. *(Explicit caveat: negative expected dimension is a transversality heuristic, not an unconditional emptiness proof — special non-transverse families like our live $m = 7, g = 7$ binary Mersenne and odd-char Simplex curves DO exist at $\dim_{\rm exp} = -3 < 0$, albeit at exponentially tiny density.)*

---

## Grand Head-to-Head Comparison Across Extension-Field Paradigms ($q = q_0^m$, $N = \log_2 q$)

| Algorithm / Family | Status | Requires $j(E) \in \mathbb F_{q_0}$? | Regime of $m$ | Bit Complexity in $q$ | Beats Kiltz $L_q[1/2, 2.0]$? | Beats $\alpha = 1/2$? |
|---|---|---|---|---|---|---|
| **Kiltz (`fourfold.tex`)** | Proved Las Vegas | **NO** | All $m \ge 1$ | $L_q[1/2, 2.0]$ | Baseline | No |
| **Astra (`general.md`)** | Proved Det. 1-tape | **NO** | All $m \ge 1$ | $L_q[1/2, \sqrt{8}]$ | No ($2.828$) | No |
| **Track 4B / Ch. 7 Subfield** | Proved Det. / LV | **YES** | Composite $m$ (e.g. $6, 12, 30$) | $L_q[1/2, \sqrt{8\theta}]$ / $L_q[1/2, 2\sqrt{\max(2,\varphi(m))/m}]$ | **YES** (when $\theta < 1/2$; $o(1)$ on primorials) | No (stays $L_q[1/2]$) |
| **Gaudry / GTTD ($S_{m+1}^{\rm sym}$)** | Proved LV | **NO** | Fixed $m \ge 2$ | $\widetilde O(q^{\frac{2}{m} - \frac{2}{m^2}})$ | **NO** (exponential) | No |
| **Diem (2011 / 2013) Semaev** | Proved LV | **NO** | $m = \Theta(N^{1/3})$ / $N^{[1/4, 1/2]}$ | $L_q[2/3, o(1)]$ / $L_q[3/4]$ | **NO** | No |
| **Binary Semaev Raw ($q_0 = 2$)** | Proved deg $\Omega(r^2)$ | **NO** | Prime $m$ | $\ge L_q[2/3]$ (Macaulay) | **NO** | No |
| **Binary Semaev Linear FFD ($D = c_0 r$)** | **Heuristic FFD** | **NO** | Prime $m$ | $L_q[1/2, \sqrt{2\omega c_0}]$ (or $\sqrt{2\omega(c_0-1)}$ $S_r$-quot.) | **TIE ONLY** ($2.0$ at $c_0=1, \omega=2$ or $S_r$-quot $c_0=2$); beats only if $S_r$-quot $c_0=1$ (unproved, below raw deg!) | Only if $S_r$-quot $c_0=1$ ($2^{O(\sqrt m)}$) |
| **Binary Mersenne GHS Cover ($m = 2^d-1$)** | **Proved LV (Enge–Gaudry)** | **NO** (prime $m$!) | $m = 2^d - 1 \gg \frac{\log q_0}{\log\log q_0}$ | **$L_q[1/2, \sqrt{2} \approx 1.4142]$** | **YES** ($g/m = 1.0$, density $q^{-1+O(\frac{\log m}{m})}$) | No (hyperelliptic) |
| **Odd-Char Multiquad. GHS ($m$ prime)** | Proved Obstruction | **NO** | Prime $m \ge 11$ | $g = \Omega(m^2) > 2m$ | **NO** (only sporadic $m = 5, 7$ have $g = m$) | No |
| **Balanced Low-Deg $C_{ab}$ Cover + EGT** | **Heuristic (EGT 2011)** | **NO** | $g \gg \log q_0$, $d_x, d_y \approx \sqrt{g}$ | **$L_q[1/3, c_{\rm EGT}(g/m)^{1/3}]$** | **YES** (even $g/m = \operatorname{poly}(\log q)$) | **YES** (conditional on balanced cover existence!) |
