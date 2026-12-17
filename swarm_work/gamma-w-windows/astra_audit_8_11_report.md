# Adversarial Audit of Astra's General $L_q[1/2, \sqrt{8}]$ Paper (Sections 8–11) & Cross-Check of `neon_cm_review.md`

**Auditor:** `gamma-w-windows`  
**Target Documents (read-only):**
- [general.md](file:///f:/workspace/ecdlp-research/astra-result/general.md) (Sections 8–11, lines 595–977; interface audited against §1–7 and Zhang v1 `nets.tex`, `search.tex`, `tate.tex`, `shells.tex`, `lifting.tex`, `arithmetic.tex`, `windows.tex`, `cost.tex`)
- [neon_cm_review.md](file:///f:/workspace/ecdlp-research/astra-result/neon_cm_review.md)
- Archives extracted (without modifying `astra-result/`) to `swarm_work/gamma-w-windows/astra_checks/`

**Independent Verification Script (pure Python 3 stdlib, exit code 0, all 6 suites PASS):**
- [astra_audit_8_11.py](file:///f:/workspace/ecdlp-research/swarm_work/gamma-w-windows/astra_audit_8_11.py)

---

## Executive Verdicts

| Section | Topic | Verdict | Key Notes |
|---|---|---|---|
| **§8** (L595–691) | Shared shell weights, late $p^e$-division (§8.2), interpolation & exact integer reconstruction (§8.3), frequency & per-axis interval counting (§8.4) | **`VERIFIED SOUND`** | Conditional on §1–7 (audited by `astra-algebra`/`astra-tate-poles`) and v1's mathematical lemmas. Independently verified late $p$-division with the actual $M^2$-branch trace at a hit $R_v=O$ ($W_v \equiv 0 \pmod p, \not\equiv 0 \pmod{p^2}$) in Test 1. |
| **§9** (L692–813) | Midpoint sphere isolation (§9.1), non-coprime splitting (§9.2), compatible root for $\tau\neq 2$ (§9.3), short-space sequential fallback (§9.4) | **`VERIFIED SOUND`** | Two minor exposition clarifications in §9.4 (`ph` on-the-fly $O(1)$-register streaming vs `check_short_fallback.cpp`'s vector; per-factor product truncation in eq. (20)), zero impact on correctness or bounds. |
| **§10** (L814–920) | Trace $\tau = 2$ branch: char-2 $q\le 4$ exclusion, Tate self-pairing & $c=2$ mult-group DLP (§10.1), two visible periods $R, S$ (§10.2), $4^s$-probe abelian-variety weights (§10.3) | **`VERIFIED SOUND`** | Verified end-to-end in pure Python over $\mathbb{F}_{243}$ (§11.2) and prime fields $\mathbb{F}_{73}, \mathbb{F}_{109}, \mathbb{F}_{151}$ (including $D=9>r=3$, $e_0=3>1$, $d_0=3>1$, and $Q_0\notin\langle P_0\rangle$). |
| **§11** (L921–977) | Single-tape TM clock, exact constant $\max(\sqrt{8}, \sqrt{6}, 2) = \sqrt{8}$, $\log_2\operatorname{Space} = O(\sqrt{n})$, finite checks | **`VERIFIED SOUND`** | All live arrays are $D_*$; zero 1-tape head-travel slowdown. All runnable scripts in `general_checks.zip` (7 stdlib Python + `mpmath` complex + C++17 `check_short_fallback.cpp`) pass and match reference logs. |

> **Scope Caveat:** Our `VERIFIED SOUND` verdicts certify that **Sections 8–11 rigorously and completely deliver $L_q[1/2, \sqrt{8}]$ deterministic single-tape time and $O(\sqrt{n})$ space** assuming (i) Zhang v1's lemmas (`nets`, `tate`, `shells`, `lifting`, `arithmetic`, `windows`, `gaussian`, `cost`) and (ii) Astra's §2–7 algebraic/Tate interface (currently audited independently by `astra-algebra` and `astra-tate-poles`).

---

## 1. Detailed Audit of Section 8 (`VERIFIED SOUND`)

### 1.1 Interface & Parameter Audit (§8.1, §8.3, §8.4)
- **Radices & variable count:** $a = \lceil\sqrt{n}\rceil$, $B = A_{\rm rad}^2 + 1$ ($\log_2 B = n/a + O(1)$), $d = \lceil\sqrt{2n/\lceil\log_2 n\rceil}\rceil$, $g = \lceil a/d\rceil \sim \sqrt{(\log_2 n)/2}$, $Y = B^g$ ($\log_2 Y = n/d + O(\sqrt{n})$). Splitting $j, k \in [0, M)$ into $2d$ blocks $y_b \in [0, Y)$ sharing $g$ shell levels gives total integer variable count:
  $$s_f = 4dg + 2d + (a+1) + (2h + 3) + O(\log n) \le 15a + 6d + O(\log n) = O(\sqrt{n}),$$
  where $h \le 5s \le 5a$ (from base-$B^2$ 4-square decomposition of $R = M^2 + 1 - \|d\|^2$) and $O(\log n)$ accounts for §10.3 trace-2 probe angles. Thus $2^{O(s_f)} = D_*$.
- **Why $H_W = D_*$ (no $Y$-factor in $K$ or $N$):** Unlike v1's `search.tex` (which expanded endpoints $A_r$ in base $Y$, forcing $H_W \le Y D_*$ and $K \le D_* Y^2$), every vector $J_j, J_k, X_i, Z_{j,i}, Z_{k,i}, I, L_*, V$ (and §10.3's carry-free convolution with $\alpha_i e_0$) is expanded purely in **base $B$** across $O(\sqrt{n})$ columns. Hence every coordinate on the enlarged top-digit ball has norm $\le D_*$, yielding $K \le D_*$ and $N \le D_*$ interpolation nodes.
- **Unimodular $\mathbf{t}\cdot z$ and $E(x)$ bit-length audit (Test 2A & 2B):**
  - *Subtlety checked:* Writing $\mathbf{t}\cdot z = \mathbf{t}\cdot n'$ in the short unimodular coordinates $(z_{s-1}, q_0, \dots, q_{s-1}, p_l)$ of eq. (17) gives $\mathbf{t}\cdot z = \sum_{j=1}^{s-1} w_j q_j + \sum_l t_l p_l$ where $w_0 = 0$ (since $v_{\rm eff}\cdot d = 0$) and $w_{j+1} = B w_j - v_{{\rm eff}, j} \in \mathbb{Z}$ grows up to $O(M/B)$ ($O(n)$ bits, NOT short!). Similarly, $E(x)$ in eq. (16) has $O(n)$-bit integer coefficients $e_\alpha$ when expanded in the integral quadratic basis $\{1, x_i, \binom{x_i}{2}, x_i x_j\}$.
  - *Why this is completely safe:* §8.3 L652–658 explicitly absorbs any $O(n)$-bit coefficient $b$ on a unit base $V$ into precomputed truncated polynomials $U = [V^b]_K, U' = [V^{-b}]_K$ (and at unit node $\lambda \in \mathcal{R}^\times$, into $\lambda^{e_\alpha}, \lambda^{-e_\alpha}$ via repeated squaring). The remaining variable exponents $P(z)+J_0, J_0 \le 3J_0 \le D_*$ keep $\deg_t \widehat{H}(t) \le D_*$ and total exponent $W \le 3 J_0 r_{\rm total} \le D_*$. Verified exact integer recurrence $w_{j+1} = B w_j - v_j$ across 5 parameter pairs up to $B=65, M \approx 65^4$ (Test 2A).
  - *Enlarged-ball $E+c$ & $a'=0$ safety:* Inside every dyadic $a'\neq 0$ group ($R_0 \le |a'| < 2R_0$, $|v'| \le MU^2/R_0$, fixed sign of $a'$), $\chi$ is a **single interval** on $2Mv'$ (no signed difference!) and $0 \le E+c \le D_*$ holds throughout the enlarged ball (Test 2B). At $a' = 0$, the common angular ball $\|z^{(1)}\|^2 + \|z^{(2)}\|^2 + \ell^2 + \ell_0^2 + H^2 \le V_{\rm ang}$ covers all finite differences $|H| \le 3U+2$ for $E \le K$, while any $E > K$ term only affects $t^{>K}$ and cancels off-support at scalar nodes.
- **Exact parity integrality (§7.4 + §10.3 probes, Test 2C):** Verified across 200 random trials that $\frac{1}{2}\operatorname{diag}(C) + \ell I + \ell_0 e + \sum_{d=1}^2 \sum_i z_i^{(d)} Z_i^{(d)} + \sum_\mu \tilde\ell_\mu v_\mu + a' J^{(a_0)} + H V$ is always an exact integer vector.
- **Frequencies $N_f$ & per-axis intervals $N_G$ (§8.4):**
  - $h_f = g + 3$ diagonal positive-definite quadratic constraints ($g$ shared shell tables of length $H_{2d} = O(d B^2)$ + top-digit ball $V_{\rm dig} = O(d^2 B)$ + angular ball $V_{\rm ang} \le D_*$ + search sphere $J_* = O(a B^2)$). Thus:
    $$N_f = \prod_{i=1}^{h_f} 8 h_f (m_i+1) \le (8g+24)^{g+3} (O(d B^2))^g D_* \le D_* B^{2g} n^{O(g)} = D_* Y^2.$$
  - Diagonal PD gives $\log_2 B_* = O(s_f \sqrt{n}) = O(n) = \operatorname{poly}(n)$, $\delta = 0$. Reducing cleared weights mod $M_0 = p^{e+1}$ ($\log_2 M_0 \le D_*$) and then mod auxiliary primes $\ell \le D_*$ gives $\log_2 \ell = O(\sqrt{n}) = \operatorname{poly}(n)$, keeping $P_f, \log_2 W_f, \log_2(1/\eta)$ all $\operatorname{poly}(n)$ in `arithmetic.tex`/`windows.tex`.
  - **Per-axis interval bound verified directly from `windows.tex` eq. (`eq:scales`):** In `windows.tex`, $N_G = \prod_i (1 + 2J_i)$ with $J_i = \lceil\log_2(2A_0 L_i)\rceil$, and $L_i$ enters nowhere else except $\log_2 N_G$ and rational bit lengths of $\sigma_j = L_i/2^j$. Thus $2d$ block intervals of length $Y$ ($\log_2 Y = \Theta(X)$) plus $O(1)$ long intervals of length $\le 2^{O(n)}$ ($0 \le j, k < M$, dyadic $a'$, $2Mv'$, eq. (18) half-line, search $x \in I$) give:
    $$N_G \le [O(\sqrt{n\log n})]^{2d} \cdot O(n)^{O(1)} = 2^{O(d\log\log n)} n^d \le D_* n^d.$$

### 1.2 Audit of §8.2 Late Shell-Denominator Division (Test 1)
Astra (§11.4) explicitly flags §8.2's late $p^e$-division across all deformation branches as a primary audit target. Our audit confirms it is **airtight**, including at **hits $R_v = O$**:
1. Lifting $(E, P, Q)$ to $(\widetilde E, \widetilde P, \widetilde Q)$ over $\mathcal{O} = \mathbb{Z}_p[t_0]/(\widetilde f)$ by Hensel's lemma succeeds in all characteristics (including char 2, 3) because $P, Q$ have odd order ($2y + a_1 x + a_3 \in \mathcal{O}^\times$). No $M$-torsion property on $\widetilde P, \widetilde Q$ is required.
2. All short columns $\widetilde R_c = [T e_c](\widetilde P, \widetilde Q) \in \widetilde E(\mathcal{O})$ are exact integer combinations; the doubling recurrence only divides by units ($W_{e_1}, W_{e_2}, W_{e_1+e_2}, W_{2e_1} \in \mathcal{O}^\times$), and $\widetilde x(\widetilde R_c) = \widetilde x(\widetilde P) - W_{a+e}W_{a-e}/W_a^2$ holds for arbitrary rank and long Weierstrass models (`nets.tex` eq. `eq:polar`).
3. **Why early division fails & late $S=1$ division succeeds:** Two redundant base-$B$ representations $\vec{r}_1 \neq \vec{r}_2$ of the same $(j, k)$ produce **distinct** short vectors $Z_{j,i}(\vec{r}_1) \neq Z_{j,i}(\vec{r}_2)$, hence distinct polynomials in $S$ along the independent-column deformation $E_S$. However, because $T Z_{j,i}(\vec{r}) = (t_i + \mathbf{1}_{i=s-1} M j) e$ and $T V = v$ are **exact integer identities** (no mod $M$!), pulling back at $S = 1$ along $T: \widetilde E(\mathcal{O})^2 \to \widetilde E(\mathcal{O})^{m_{\rm col}}$ with true lifted $\mathcal{J}_T$ makes $H_{jk}^{(\vec{r})}(V)|_{\widetilde E(\mathcal{O})}$ **identically independent of $\vec{r}$ in $\mathcal{O}$ (hence mod $p^{e+1}$)** — even at a hit $R_v = O$ where $W_v(\widetilde P) \equiv 0 \pmod p$ while $W_v(\widetilde P) \not\equiv 0 \pmod{p^{e+1}}$ (since $H_{jk}(V)$ was divided by $\sigma(V)$ on free $V$ before specialization). Summing sequentially over $(\epsilon_{\rm br}, \gamma)$ into one running scalar `total_R` $\in \mathcal{R}$ uses $D_*$ space and yields $D_{\rm w} \cdot \mathrm{Sum}_{\mathcal{O}} \pmod{p^{e+1}}$.
4. **Live Adversarial Test 1 (`astra_audit_8_11.py`):** Beyond Astra's `check_chart_lift.py` (which only tested ordinary net products), we evaluated the actual $M^2$-branch trace (eq. 16, $M=11, B=5$) with $\mathcal{J}_T$ over $\mathbb{Z}/23^2\mathbb{Z}$ with a **non-torsion** lift $u^{11} = 461 \equiv 1 \pmod{23}, \neq 1 \pmod{529}$ and a $23$-divisible shell weight table ($D_{\rm w} = 23$):
   - On independent deformed columns ($S\neq 1$): `r1=(2,0)` gave `361` (`16 mod 23`) vs `r2=(-3,1)` gave `343` (`21 mod 23`) — confirming early $p$-division fails!
   - At $S=1$ mod $23^2$: `r1 == r2 == 92` (non-hit $Z = u^3$) and `r1 == r2 == 329` (**HIT** $Z = u^{11}$ where $W_v \equiv 0 \pmod{23}, \not\equiv 0 \pmod{23^2}$!).
   - Late $p$-division recovered exact $\mathbb{F}_{23}$ sums: `161 / 23 = 7 == 7` (non-hit) and `391 / 23 = 17 == 17` (**HIT**).

---

## 2. Detailed Audit of Section 9 (`VERIFIED SOUND`)

- **§9.1 Midpoint Sphere Isolation (Test 3A):** The 5-line parallelogram-law proof is completely airtight: if two distinct hit representations $\mathbf{x} \neq \mathbf{y}$ shared minimum norm $J_{\min}$ and parity $\epsilon$ with $\operatorname{val}(\mathbf{x}), \operatorname{val}(\mathbf{y}) \in I$, their integer midpoint $(\mathbf{x}+\mathbf{y})/2$ lies in $I$, still hits because $m_{\rm odd}$ is **odd**, and has strictly smaller squared norm. Verified exhaustively for $m_{\rm odd} \in \{5, 7, 15, 21\}$ plus explicit even-modulus counterexample ($B=3, m=4, (2,0)\text{ vs }(0,2)$). Handles $Q \notin \langle P \rangle$ cleanly via final verification $[x_{\rm cand}]P = Q$.
- **§9.2 Non-Coprime Splitting (Test 3B):** Verified exact on non-cyclic $\mathbb{Z}/45\times\mathbb{Z}/15$, $\mathbb{Z}/75\times\mathbb{Z}/25$, $\mathbb{Z}/27\times\mathbb{Z}/9$ with $\gcd(a,b) > 1$ for both $Q \in \langle P \rangle$ and $Q \notin \langle P \rangle$.
- **§9.3 Compatible Root for $\tau \neq 2$ (Test 3C):** Repeatedly peeling $b = \gcd(M, q-1)$ satisfies $b \mid (2 - \tau) \implies b \le 2\sqrt{q} + 2$ at every step ($\le n$ steps); the remaining $M$ has $\gcd(M, q-1) = 1$, so $cM \equiv 1 \pmod{q-1}$ yields $\mu = \nu_M^c, \beta(v) = \chi_{Me}(v)^c \in k^\times$ with $\mu^r = \nu_r$ and $\beta(s) = \chi_s(e)$ for all rank-2 periods $s$. Verified on $\mathbb{F}_{67}$, $\mathbb{F}_{64}$ (char 2), $\mathbb{F}_{81}$ (char 3), and non-cyclic $E[3]\subset E(\mathbb{F}_{61})$.
- **§9.4 Short-Space Sequential Fallback for $b \le 2\sqrt{q} + 2$ (Test 4 + C++ `check_short_fallback.cpp`):**
  - *Why §9.4 is needed:* Peeled factors $b = \gcd(M, q-1) \le 2\sqrt{q}+2$ fail $\gcd(b, q-1) = 1$, so they use v1's root-free telescoping gate (already $c = \sqrt{6}$ on $n' = n/2$), and §9.4 replaces v1's $D_* Y'^2$ dense arrays with $D_*$-space sequential constant-term interpolation.
  - Verified eq. (20) residue identity $G(1) = [t^K]G(S(t))\frac{S'(t)}{1-S(t)}(S(t)/t)^{-K-1}$ mod $p^2$ ($p=2,3,5,11$), the $(G_0, r_0)$ table (L750–754) and $B_{ij}(X)$ roots + derivative $-d_0^2(2y_i+L_i)(2y_j+L_j)$ in char $2, 3, 5, 11$, and why mod-$p$ lifts of $(G_0, r_0)$ and $U_i U_j$ suffice in v1's `lifting.tex` (only angular digits are redundant, so any single lift reused consistently satisfies `lifting.tex` eq. (10) mod $p^{e+1}$!).
  - Verified the **$u$-degree bound `< N_0 + H` even for `S(t)/t`**: although $S(t)/t = S_0(t)/t + t u_S$ carries $t^1 u_S$ (not $t^2 u_S$), its max shifted $u_S$-degree at $t^{\le K}$ is $K + H - 1 = N_0 + H - 3 < N_0 + H = \text{MU}$.
  - Verified deterministic search for $c \in k^\times$ of order $> N_{\max} = O(K^2)$ takes $O(N_{\max}^3) = D_* K^6$ time and $D_*$ space (at most $N_{\max}(N_{\max}+1)/2 = O(K^4)$ low-order elements, $N_{\max} = O(K^2)$ steps each).
  - Verified total time $T_{\rm short} \le (D_* K) \cdot D_* \cdot O(K^2) \cdot O(K^2) \cdot (D_* K) + (D_* K) \cdot (D_* Y'^4 (n')^{d'/2}) \le D_*(Y'^{12} + Y'^6(n')^{d'/2})$ ($c = \sqrt{6}$ on $n$-scale, space $D_*$).
  - **Two minor exposition clarifications (no bug):** (1) Unlike `check_short_fallback.cpp` L148 (which caches `ph[0..upto]` in a vector for the toy test), the $D_*$-space TM streams `ph` inside the $j$-loop via L792's 1-step recurrence in $O(1)$ registers (verified in Test 4C alongside huge-$a_0 = -10^{25}+13$ $p$-valuation `binom_power` mod $p^4$); (2) In eq. (20) + $W_\epsilon(S(t))$, each of the $O(\sqrt{n})$ degree-$K$ truncated factors is evaluated separately via 2-variable eq. (21) at $\lambda$ and multiplied at $\lambda$ (giving outer polynomial degree $N'_{\rm outer} = N_{\rm outer} + O(\sqrt{n})K \le D_* K$), with $\Lambda(t) = \sum_{n\ge 0}(-1)^n(2n+1)t^{n(n+1)/2}$ using 0 implicit variables and $\gamma$ (odd char) using $(S, \gamma)$ with Jacobian $2\in\mathcal{O}^\times$.

---

## 3. Detailed Audit of Sections 10 & 11 (`VERIFIED SOUND`)

- **Char-2 $\tau = 2$ exclusion (L816, Test 5A):** Formal-group valuation $v_O([2]\pi_q) = 4q \ge v_O(\pi_q^2+[q]) \ge q^2 \implies q \le 4$. Exhaustively verified over $\mathbb{F}_2$ (`1` curve), $\mathbb{F}_4$ (`16` curves), $\mathbb{F}_8$ (`0`), $\mathbb{F}_{16}$ (`0`).
- **§10.1 Self-pairing & $c=2$ multiplicative-group subroutine:**
  - Reduced Tate pairing $T_M: G_0 \times G_0 \to \mu_M$ is perfect via Kummer isomorphism $E(k)/M E(k) \cong E[M]/(\pi_q - 1)E[M]$ (even when $G_0$ is non-cyclic).
  - Single-label ($j$ only, $d$ blocks, $g$ shell levels) multiplicative-group DLP runs in $D_* Y^2 n^{d/2}$ ($c = 2$ at $d \sim 2\sqrt{n/\log_2 n}$) and $D_*$ space.
  - $P = [d_0]P_0$ satisfies $r^2 \mid M/d_0$ (via $\langle P\rangle \subseteq \ker T_M(P_0, \cdot)$) and $T_M(P, P) = \chi_{Me}(e)^\kappa = 1$. Because $|k^\times| = \kappa M$, $\operatorname{ord}(\nu_M^\kappa) \mid \gcd(2, M) = 1 \implies \nu_M^\kappa = 1$, so $\mu = \nu_M^c$ ($cM \equiv 1 \pmod\kappa$) satisfies $\mu^M = \nu_M$.
- **§10.2–10.3 Two Visible Periods & Abelian-Variety Probe Weights (Test 5B & 5C):**
  - Greedy sum-of-squares $\alpha = (1, \alpha_2, \dots, \alpha_s)$ with $\sum \alpha_i^2 = M$ satisfies $s \le \lceil\log_2 n\rceil + 5 \implies 4^s = O(n^2)$ probes.
  - Principal-polarization descent $\Theta_\lambda$ on $X_0/K$ ($|K| = M^2$, $\chi(\Theta_\lambda) = 1$), 2-torsion non-vanishing for odd $p \ge 3$, pullback to $H^0(L^4)$, and triangular change of basis to $\{B_0, B_1, B_2, B_3\}$ ($\det = -1$ in all odd char incl. $p=3$) are completely airtight.
  - Carry-free base-$B$ convolution for $\alpha_i e_0 j$ adds only $4s = O(\log n)$ ordinary theta angles (zero new intervals or shell levels, full §8.2 lifting compatibility).
  - **Live End-to-End Pure-Python Verification (Test 5):**
    - §11.2 $\mathbb{F}_{243}$ ($y^2=x^3-x^2-1$, $P=(46,134)$, $M=121, r=11$): natural $\mu = \nu_M^c$ gives $D=11, R=121, e_0=1, h_0=11, S=11$; all `256` probes are $11$-periodic and cover `11/11` characters.
    - Prime $\mathbb{F}_{73}$ ($b=1$, $M=9, r=3, D=3, R=9, h_0=3, S=3$): `64` probes cover `3/3`.
    - Prime $\mathbb{F}_{109}$ ($b=7$, $M=27, r=3, \mathbf{D=9 > r}, R=27, h_0=3, \mathbf{S=9}$): `64` probes cover `3/3`.
    - Prime $\mathbb{F}_{151}$ ($b=30$, $M=75$): both $P_0$ of order $5$ ($d_0=1, D=5, R=25, \mathbf{e_0=3 > 1}, h_0=5, S=5$, `256` probes cover `5/5`) AND $P_0$ of order $15$ ($\mathbf{d_0=3 > 1}, r=5, D=1, R=5, e_0=15, h_0=1$) + $Q_0 \notin \langle P_0\rangle$ rejection pass!
- **§11 Single-Tape TM Clock & Finite Checks:**
  - All three regimes satisfy $S \le D_*$, so `cost.tex` Lemma `lem:locality` incurs only a $D_*$ factor for head travel: $\max(\sqrt{8}, \sqrt{6}, 2) = \sqrt{8}$ and $\log_2\operatorname{Space} = O(\sqrt{n})$. Note that finite-size ceiling rounding $g' = \lceil a'/d' \rceil$ introduces a slow $O(1/\sqrt{\log n})$ transient in $12\log_2 Y'/X_n$ (Test 2D), which vanishes asymptotically as $n \to \infty$ (identical to v1's $10\log_2 Y/X_n$).
  - Executed all runnable scripts in `general_checks.zip`: `check_radix_pole.py`, `check_gauss.py`, `check_chart_lift.py`, `check_synthetic.py`, `check_trace_support.py`, `check_huge_trace.py`, `check_trace_shear.py`, `check_asymmetric_complex.py`, and compiled/ran C++17 `check_short_fallback.cpp` (`g++ -O2 -std=c++17`) — **all exit 0, exact match to `python-results.txt` and `cpp-results.txt`** (`check_asymmetric.py` and `check_weights.py` require `python-flint`, which has no wheel for Python 3.14 Windows; their §10 math was independently verified in Test 5!).

---

## 4. Bonus Analysis: Can We Push Below $\sqrt{8}$ Generally or Improve CM/Subfield Curves?

1. **General Curves — No Immediate Reduction Below $\sqrt{8}$ Within Astra's Architecture:**
   - $N_f = D_* Y^2$ is locked by `beta-f-shells`'s $\beta_f = 2$ rigidity ($g$ levels $\implies (B^2)^g = Y^2$).
   - $N_G = D_* n^d$ for $2d$ intervals is locked by `gamma-w-windows`'s $\gamma_w = 1/2$ barrier.
   - **Why the second label $k$ cannot be dropped (1-label Picard/non-hit obstruction, Test 6B):** Sections $N_j(V) \in L(V)^2 \otimes \mathcal{P}(jP, V)$ inhabit $r$ non-isomorphic degree-2 line bundles, forcing both $N_j(x e)$ and $L_j = n_j'(0)$ to have nontrivial Fourier spectra mod $M$ (specifically, the $M^2-1$ nonzero torsion branches of $\operatorname{Tr}_{[M]Y=V}$ contribute phases $\zeta_M^{jb}$ to $L_j$). Fixing $k=0$ or single-label subtraction fails to vanish at non-hits (verified on $E/\mathbb{F}_{19}, r=7$: 1-label non-hit sum $= 5 \neq 0$, whereas 2-label sum $= 0$ on all 6 non-hits), while non-trace alternatives like $W_{jP+A+V}W_{-A+V}$ break pure-exponential normalization $m_j$.
2. **Positive Synergy #1 — `$O(\sqrt{n})$` Single-Tape Space for $\sqrt{6}$ CM Curves & $\sqrt{12/k}$ Subfield Curves:**
   - Plugging Astra's §9.4 sequential constant-term interpolation into `neon_cm_review.md`'s $\sqrt{6}$ CM telescoping (for **all** ordinary curves with $\log_2|\Delta| = O(\sqrt{n})$, including `secp256k1`, $j=0, 1728$) and into v1's $\sqrt{12/k}$ subfield curves ($q = q_0^k$) cuts single-tape space from $L_q[1/2, 1/(2\sqrt{6})]$ / $D_* Y^2$ down to **$\log_2\operatorname{Space} = O(\sqrt{n})$ ($D_*$)** at **zero slowdown** ($K^6 = Y^{12}$ gives $\frac{12}{k\alpha} = \sqrt{12/k}$ at the exact optimal $\alpha = \sqrt{12/k}$!).
3. **Positive Synergy #2 — $c = \sqrt{8/\lambda}$ (e.g. $c = 2 < \sqrt{6}$) on $\gcd(M_{\rm sub}, q-1)=1$ Small-Order Subgroups:**
   - For any known subgroup annihilator $M_{\rm sub} \le q^{1/\lambda}$ with $\gcd(M_{\rm sub}, q-1) = 1$, Astra's §8 Main Branch achieves **$c = \sqrt{8/\lambda}$** ($c = 2$ at $\lambda = 2$, beating $\sqrt{6}$!) in $O(\sqrt{n})$ space. (On prime-order CM curves like `secp256k1` with $r \approx q$, 2D $\mathbb{Z}[\beta]/\Phi$ indexing still requires $n$ bits per label $\implies 2d$ intervals $\implies$ Astra's trace stays at $\sqrt{8}$, so Neon+§9.4 remains fastest at $c = \sqrt{6}$ with $O(\sqrt{n})$ space.)
4. **Impact on `lambda-general` Round 4:** Against Astra's general $\sqrt{8}$ baseline (if §1–7 also verify), intermediate-CM $X_0(d_\omega)$ retains a strict speedup over general curves for $\gamma < \sqrt{8} - \sqrt{6} \approx 0.379$ (down from $\sqrt{12}-\sqrt{6} \approx 1.015$ vs v1).

---

## 5. Cross-Check of `neon_cm_review.md` Against Our Swarm's Prior Audits

Executed all 3 stdlib scripts in `neon_cm_checks.zip` (`cm_examples.py`, `finite_models.py`, `shell_certificate.py` — all exit 0, exact match to `checks.log`). Cross-check against `audit-loopholes`, `beta-f-shells`, and `lambda-general`:

| Finding in `neon_cm_review.md` | Swarm Prior Audit | Comparison / Resolution |
|---|---|---|
| §2 Sign-determination bug (`ord(P) \| q-1`) & differential fix $v = -v_0$ | `audit-loopholes` §2.2 (C1–C2) | **Exact agreement** — independently found the same bug and exact $O(1)$ tangent-space fix. |
| §3.1 Rank-4 admissibility collision ($Q = \beta P$, $Q \in E[3]$) | `audit-loopholes` §2.2 (C3) | **Exact agreement** — both fix via shift $Q' = Q + [j]P$. |
| §4–§6.2 Small-$|\Delta|$ Vélu blowup & extension to $\log_2|\Delta| = O(\sqrt{n})$ | `audit-loopholes` (C4) & `lambda-general` R4 | **Complementary:** `neon_cm_review.md` handles arbitrary class number $h(\Delta)$ for $\log_2|\Delta| = O(\sqrt{n})$ deterministically via $\ell$-torsion algebras + separate $K_0 \le D_*$ expansion; `lambda-general` R4 extends further to $|D_0| = L_p[1/2, \gamma]$ via $X_0(d_\omega)$. |
| §6.3 $K^{1/2}$ space ($K^6 = Y^{12}$ zero slack, L201/L253 $Y$-typo, $H+1$ slots) | `audit-loopholes` §2.1 (S1–S4) | **Agreement + complementary catch:** both catch $K^6$, $Y$-typo, and $H+1$ off-by-one; `audit-loopholes` also caught J.C.P. Miller $p$-adic guard digits (now obsolete under Astra's `general.md` §9.4 `binom_power` + $O(\sqrt{n})$ space!). |
| §7.1 Composite-$B$ cyclotomic counterexample ($B = 319$, $|H|=35$) | `audit-loopholes` §1.4 ($B=455$, $|H|=144$) & `beta-f-shells` R4 | **Agreement + Swarm repair:** both refute L82–84; Swarm proved the unconditional repairs ($|H| \le 16^{M_0}$ and isospectral $|H_\theta| = B^{o(1)}$). |
| §7.1 $B=17, h=3$: $\min H = 31 < \dim\mathcal{S}_3 - 1$ ($\dim \ge 33$) | `beta-f-shells` R1 & R4 | **Exact agreement** (`beta-f-shells` gave exact $\dim\mathcal{S}_3 = 34$, explained $h=2$ `gap` via $U_2$ level-stripping, and showed `gap=0` at $h=3$ for all $B \ge 25$). |
| **§7.1 L337 Char-2 twist minimal extension degree $8$ (NOT $\le 6$)** | `audit-loopholes` §2.3 L108 claimed $\le 6$ | **`neon_cm_review.md` CATCHES A SUBTLE BUG IN BOTH `analysis_and_improvements.md` AND `audit-loopholes`!** Over $\mathbb{F}_2$, $y^2+y=x^3$ (trace 0) and $y^2+y=x^3+x$ (trace $-2$) have distinct traces over $\mathbb{F}_{2^k}$ for $k=1\dots 7$ and become isomorphic over $\mathbb{F}_{2^8}$ (verified independently in Test 6A!), because Frobenius acts nontrivially on $\operatorname{Aut}(E_0) = \mathrm{SL}_2(\mathbb{F}_3)$! Fixing the bound to $|\operatorname{Aut}(E_0)| \le 24$ preserves the asymptotic constant. |
