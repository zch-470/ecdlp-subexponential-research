# Adversarial Verification Report: `astra-result/general.md` Sections 1–5

**Auditor:** `astra-algebra`  
**Target:** `f:\workspace\ecdlp-research\astra-result\general.md` (§1–5, lines 1–396), `check_identities.py`, and `general_checks.zip`  
**Independent Verification Suite:** `f:\workspace\ecdlp-research\swarm_work\astra-algebra\`

---

## Executive Verdicts

| Section | Lines | Verdict | Summary |
|---|---|---|---|
| **§2 (Two Lattices, Carry Matrix $A$, $\delta$, $\mathbf{t}$)** | 50–139 | **VERIFIED SOUND** | Eq. (1)–(2), shift compensation, greedy $b_l = c_l \cdot d$ ($0 \le c_{l,i} \le 2B-2 < 2B$), and deterministic all-nonzero short $\mathbf{t}$ hold across all characteristics ($p \nmid M$), non-cyclic $E(k)$, and all edge cases ($M = B$, $a_{s-1} = 1$, $B \mid M$, etc.). |
| **§3 (Degree-2 Trace Section $\mathfrak{F}_j(V)$ & $H_{jk}(V)$)** | 140–228 | **VERIFIED SOUND** | Eq. (3)–(7) are algebraically rigorous over $\mathbb{Z}[1/M]$. $\mathfrak{F}_j(V)$ is genuinely a regular global section of $\prod_i L(Z_i) L(V)^2 \mathcal{P}(J_j, V)$ commuting with base change with $\mathfrak{F}_j(O) = \mathfrak{m}_j$. $H_{jk}(V)$ is regular even at $W_V = 0$ or $I = 0$, and independent of redundant digit representations $J_j, J_k$ even on lifted non-torsion fibers $\widetilde{E}/\mathcal{O}$. |
| **§4 (Double Sum, Derivative Cancellation & Support)** | 229–321 | **VERIFIED SOUND** | Eq. (8)–(12) verified with exact signs and exponents. Unreduced $i = k+1-j$ cancels $L_j, L_k, \sigma'(u_P)/\sigma(u_P)$, and $i f_i$ identically in all characteristics (incl. char 2, 3). Exact support on $r\mathbb{Z}$ (compatible) / $rD\mathbb{Z}$ (constant-weight incompatible) and exact rank-2 shift behavior. |
| **§5 (Non-Vanishing Hit Value $G$ & Integral Reduction)** | 322–396 | **VERIFIED SOUND** | Theta-group symmetric lift $T_a = u^{-1}v^{(r-1)/2}g$ needs no division by 2 (valid in char 2). Complex identification eq. (13), Gauss-sum splitting for arbitrary roots (incl. mixed-gcd $g, r_1, D_1 > 1$ and $r_1 = 1$), and unramified local-ring reduction over $W(k_1)$ prove $G \in k^\times$ unconditionally for every smooth curve (ordinary or supersingular, cyclic or non-cyclic) with $p \nmid M$. |

---

## Detailed Section-by-Section Audit

### 1. Section 2: Two Lattices, Carry Matrix $A$, Vector $\delta$, Offset $\mathbf{t}$ (Lines 50–139)

- **§2.1 (Lines 54–84) — Period Lattice & Eq. (1):**
  - From v1's complex normalization $W_v = \sigma(z_v)/B_{v^2}$ (`hexagon-2612.02490v1-source/nets.tex` eq. (1)), setting $\rho(s) = \epsilon_{z_s} e^{\eta_{z_s} z_s/2}/B_{s^2}$ and $\chi_s(v) = e^{\eta_{z_s} z_v}/B_{v \odot s}$ yields every identity in eq. (1):
    - $W_{v+s} = \rho(s)\chi_s(v) W_v$,
    - $\chi_s(s) = \rho(s)^2$ (also algebraically from $W_{-v} = -W_v$ without dividing by 2),
    - $\chi_s(t) = \chi_t(s)$ for $R_t = O$ (from commuting shifts / Legendre's relation),
    - $\rho(cs) = \rho(s)^{c^2}$ and $\chi_{cs} = \chi_s^c$ by induction.
  - Because $E[M]$ is finite étale over $W(k)$ for $p \nmid M$, any smooth curve $E/k$ (including supersingular or non-cyclic $E(k)$ in char 2, 3) and $M$-torsion points $P, Q$ lift uniquely to $W(k)$ preserving all lattice relations.
  - Rational formulas (line 71) $\rho(s) = W_{s+e}^2 W_{2e}/W_{s+2e}$, $\chi_s(e_j) = W_{s+e_j}/\rho(s)$ have nonzero unit denominators whenever $P, Q$ have odd order $> 1$ and $Q \ne \pm P$ (so $W_{e_j} = 1$, $W_{2e} = Z_1 \ne 0$, $W_{s+2e} \ne 0$).
  - For odd $m_0$ with $r \mid m_0$, $\nu_{m_0} = \rho(m_0 e)\chi_{m_0 e}(e)^{-(m_0-1)/2}$ directly yields $\nu_{m_0}^2 = \chi_{m_0 e}(e)$, $\nu_{m_0}^{m_0} = \rho(m_0 e)$, and $\nu_M = \nu_r^{M/r}$ (all exponents integral since $M, r, M/r$ are odd).

- **§2.2 (Lines 85–103) — Short Columns vs. Original Columns:**
  - $n = 3 + \lceil \log_2 q\rceil \ge 4 \implies a = \lceil\sqrt{n}\rceil \ge 2 \implies A_{\rm rad} \ge 2$ even $\implies B = A_{\rm rad}^2 + 1 \ge 5$ odd, $B^a > 2^n$.
  - With $l$ existing columns (including $P$, and $Q$ in rank 2), a new column $B^u P + c P$ avoids $O$ and $\pm R_1, \dots, \pm R_l$ (at most $2l+1$ points); testing $2l+2$ consecutive shifts $c$ suffices whenever $r \ge 2l+2$ (guaranteed by the small-order scan threshold in §9.1 line 696).
  - Defining $p_u = f_u - c_u f_0$ gives exact integer equality $T(p_u) = B^u e$, hence $X_0 = J$ and $T(X_i) = B^i j e$ even for redundant/negative digit representations without assuming $X_i = B^i J$ in the free lattice. Non-carrying convolution by $O(n)$-bit multipliers stays within $O(\sqrt{n})$ columns and short coefficients.

- **§2.3 (Lines 104–139) — Carry Matrix $A$, $\delta$, $\mathbf{t}$, and Eq. (2):**
  - **Edge case $M < B$:** Handled directly by §9.1 line 696 ($B = D_*$), so §2.3 always has $M \ge B \implies s \ge 2$ and $a_{s-1} \ge 1$.
  - **$d^t A = M e_0^t$:** Holds identically for all $s \ge 2$ (including $s = 2$, $a_{s-1} = 1$, $B \mid M$) since $d_{s-2} = a_{s-1}$, $d_i = B d_{i+1} + a_{i+1}$ ($0 \le i \le s-3$), and $M = B d_0 + a_0$.
  - **$R > 0$ & 4-square decomposition:** $\|d\|^2 = 1 + \sum_{i=0}^{s-2} d_i^2 < 1 + M^2/(B^2-1) \implies R = M^2+1-\|d\|^2 > M^2(1 - 1/(B^2-1)) > 0$ for all $B \ge 2$. Base-$B^2$ 4-square decomposition produces at least one $b_l > 0$, total length $h \le 5s = O(\sqrt{n})$, $\|\delta\|^2 = M^2+1$, and $\sum_i \delta_i \equiv \|\delta\|^2 = M^2+1 \equiv 0 \pmod{2}$ ($M$ odd).
  - **Greedy $b_l = c_l \cdot d$ (line 118):** Since $d_0 > d_1 > \dots > d_{s-2} \ge d_{s-1} = 1$ and $0 < b_l \le M - 1 = B d_0 + a_0 - 1$, every greedy quotient satisfies $0 \le c_{l, i} \le 2B - 2 < 2B$, even when $a_{s-1} = 1$ ($d_{s-2} = d_{s-1} = 1$).
  - **Deterministic all-nonzero short $\mathbf{t}$ (line 120):** The $h - 1$ relations ($v^{(i)}$ for $0 \le i \le s-3$, $v^{(s-2)}$, and $v^{(l)}$ for $s \le l < h$) form a $\mathbb{Z}$-basis of $\delta^\perp$ and cover **all $h$ coordinates**: coords $0, \dots, s-2$ and $s, \dots, h-1$ each have $+1$ on the diagonal, and coord $s-1$ has $-a_{s-1} \ne 0$ in $v^{(s-2)}$. At each step, at most $|S_k| \le h$ coordinates make their final nonzero appearance, each excluding at most one $\lambda_k \in \mathbb{Z}$, giving $|\lambda_k| \le h$ and $|t_j| \le 2 h^2 B = D_*$ (in fact $\le 2 h B$ if $\lambda_k$ is chosen minimal in magnitude).
  - **Eq. (2) (line 131–133):**
    - Free lattice: $\sum_i \delta_i Z_{j,i} = (d^t A) X + (\delta \cdot \mathbf{t}) e = M X_0 = M J_j$.
    - Original lattice: $T Z_{j,i} = (t_i + \mathbf{1}_{i=s-1} M j) e$ holds as an **exact integer vector equality** (without reducing mod $r$ or $M$).

---

### 2. Section 3: Degree-2 Trace Section $\mathfrak{F}_j(V)$ and Asymmetric Difference Quotient $H_{jk}(V)$ (Lines 140–228)

- **§3.1 (Lines 142–172) — Net Frame & Column Change Eq. (3):**
  - Every symmetric integer matrix $C$ decomposes as $C = \sum_i A_i(C) e_i^2 + \sum_{i<j} C_{ij} (e_i+e_j)^2$, so $B_C = \prod_i \sigma(R_i)^{A_i(C)} \prod_{i<j} \sigma(R_i+R_j)^{C_{ij}}$ trivializes $\mathcal{L}(C) = \prod_i L(R_i)^{C_{ii}} \prod_{i<j} \mathcal{P}(R_i, R_j)^{C_{ij}}$ with period-sign parity $\epsilon_\omega^{C_{ii}}$.
  - Substituting $\sigma(R_{T e_i}) = W_{T e_i} B_{(T e_i)^2}^{\rm orig}$ and $\sigma(R_{T(e_i+e_j)}) = W_{T(e_i+e_j)} B_{(T(e_i+e_j))^2}^{\rm orig}$ gives $B_C^{\rm new} / B_{T C T^t}^{\rm orig} = \mathcal{J}_T(C)$ (eq. (3)). By §2.2, $R_{T e_i} \ne O$ and $R_{T e_i} + R_{T e_j} \ne O$, so all bases in eq. (3) are units.

- **§3.2 (Lines 173–201) — Trace Section $\mathfrak{F}_j(V)$ Eq. (4) & Normalization Eq. (5):**
  - Over any base $S/\mathbb{Z}[1/M]$, $[M]: E_S \to E_S$ is finite étale of degree $M^2$. The divisor $[M]^*([O]) - [O] = E[M] \setminus [O]$ is effective Cartier, so $\sigma([M]Y)/\sigma(Y)$ is a regular section of $L([M]Y) L(Y)^{-1}$ taking rigidified value $M$ at $Y = O$ and vanishing on $E[M] \setminus [O]$.
  - By the Theorem of the Cube, $L([m]Y) \cong L(Y)^{m^2}$, $\|\delta\|^2 = M^2 + 1 \implies M^2 - 1 + \|\delta\|^2 = 2 M^2$, and free-lattice eq. (2) $\sum_i \delta_i Z_i = M J_j \implies \mathcal{P}(\sum \delta_i Z_i, Y) \cong \mathcal{P}(J_j, [M]Y)$. Analytic cross-check confirms the period signs match exactly because $\sum_i \delta_i$ is even ($\epsilon_\omega^{\sum \delta_i} = +1$).
  - Thus the integrand is a regular section of $[M]^*(\prod_i L(Z_i) L(V)^2 \mathcal{P}(J_j, V))$. By the projection formula for finite flat morphisms, $\mathfrak{F}_j(V) = \frac{1}{M} \operatorname{Tr}_{[M]}(\dots)$ is a regular global section of $\prod_i L(Z_i) L(V)^2 \mathcal{P}(J_j, V)$ commuting with arbitrary base change, and evaluating on the étale fiber over $V = O$ gives $\mathfrak{F}_j(O) = \frac{1}{M}(M \mathfrak{m}_j + 0) = \mathfrak{m}_j$.
  - Tensor of $F_j(V)$: $C_j + 2 V^2 + J_j \odot V$ (using $\mathcal{P}(R_i, R_i) = L(R_i)^2$).
  - Eq. (5): $m_j = \prod_i W_{(t_i + \mathbf{1}_{i=*} M j)e} = m_0 \rho(Me)^{j^2} \chi_{Me}(t_* e)^j$. Since all $t_i \ne 0$, scanning $r \le \max_i |t_i| \le D_*$ guarantees $m_0, m_j \in k^\times$. Crucially, $m_j$ is never inverted during deformation.

- **§3.3 (Lines 202–228) — Asymmetric Difference Quotient $H_{jk}(V)$ Eq. (6)–(7):**
  - Both numerator terms in eq. (6) have identical tensor $C_j + C_k + I^2 + e^2 + 3 V^2 + L_* \odot V$ ($L_* = J_k + e = I + J_j$) and agree identically at $V = O$ (since $\mathfrak{F}_j(O) = \mathfrak{m}_j$).
  - Dividing by $\sigma(V)$ on the free curve $E_S$ before specializing $V$ yields a regular section of tensor $C = C_j + C_k + I^2 + e^2 + 2 V^2 + L_* \odot V$ (eq. (7)), completely well-defined at $W_V = 0$ and $I = 0$ (and $H_{jj}(V) \equiv 0$ on the original fiber).
  - **Representation independence (line 227):** Because $T Z_{j,i} = (t_i + \mathbf{1}_{i=s-1} M j) e$ and $T J_j = j e$ are exact integer equalities, BOTH the specialized section $\mathfrak{H}_{jk}(v)$ AND the original net-frame tensor $T C T^t$ depend strictly on integer $(j, k, v)$ — independent of redundant digit representations $J_j, J_k$, **even over the lifted ring $\mathcal{O}$ where $\widetilde{P}$ is not $M$-torsion** (verified directly in `test_sec3_rep_independence.py` to $10^{-56}$).

---

### 3. Section 4: Double Sum, Derivative Cancellation, and Support (Lines 229–321)

- **§4.1 (Lines 231–265):**
  - With $\mu^M = \nu_M$, $b = \nu_r/\mu^r$ has odd order $D \mid (M/r)$ ($p \nmid D$). Eq. (8) ($f_{-i} = -f_i$, $f_{i+ur} = b^{ru^2+2ui} f_i$) follows from eq. (1) and $\rho(re) = \nu_r^r, \chi_{re}(e) = \nu_r^2$.
  - Pairing $i$ with $M - i$ ($M$ odd, $f_0 = 0$) gives $\sum_{i \bmod M} f_i = 0$ in all characteristics including char 2; since $D$ is odd, every $z \in \langle b\rangle$ has the form $z = b^{2u}$, and shifting $i \mapsto i + ur$ proves eq. (9) $\sum_{i \bmod M} z^i f_i = 0$.

- **§4.2 (Lines 266–285):**
  - At non-hits $v = xe$ ($r \nmid x$), Term 1 has exponent $(i+x)^2 - i^2 - 2x(k+1) = x^2 - 2jx$ and sums to $0$ over $k$ for each fixed $j$; Term 2 sums to $0$ over $j$ for each fixed $k$ by expanding $h_0$-periodic $w_j$ ($h_0 \mid D, p \nmid D$) over $\mu_{h_0}(\overline{k}) \subseteq \langle b\rangle$ and applying eq. (9). Neither requires periodicity of $N_j$ in $j$.
  - Period shift $v \mapsto v + s$ ($R_s = O$) multiplies $N_j(v)$ by $\rho(s)^2 \chi_s(2v + je)$ and $H_{jk}(v)$ by $\rho(s)^2 \chi_s(2v + (k+1)e)$ (also at zeros of $W_V$ by comparing regular sections), yielding eq. (11): $\rho(s)^2 \chi_s(2v) (\chi_s(e)/\beta(s))^{k+1}$.
  - For rank 2 ($v = xe - e_Q$) in the compatible case ($\beta(s) = \chi_s(e)$ for all rank-2 periods $s$, realized by $\beta(v) = \chi_{Me}(v)^c$ when $\gcd(M, q-1) = 1$ via $\chi_{Me}(s) = \chi_s(e)^M$), $Q = [x_0]P \implies s_0 = x_0 e - e_Q$ is a period, giving exact support $x \equiv x_0 \pmod r$. For $Q \notin \langle P\rangle$, §4.2 rightly makes no vanishing claim (our test on $E(\mathbb{F}_{16}) \cong \mathbb{Z}/5 \times \mathbb{Z}/5$ confirms $\mathcal{D}_1(xe - e_Q)$ can be nonzero for all $x$, which §9.1 safely catches via the final point verification).

- **§4.3 (Lines 286–321):**
  - Differentiating eq. (6) at $z = 0$ in the analytic trivialization (where $\sigma'(0) = 1$) yields $(\mu\sigma(u_P))^{-i^2}\sigma'(i u_P) + f_i(L_j - L_k - \sigma'(u_P)/\sigma(u_P))$ (gauge-invariant under $\sigma(z) \mapsto e^{cz^2}\sigma(z)$).
  - At $s = ure$, eq. (11) inserts $\rho(ure)^2 z_0^{k+1}$ with $z_0 = b^{2u}$. Every row sum and column sum of $w_j z_0^{k+1} f_{k+1-j}$ vanishes identically, annihilating $L_j$, $L_k$, $\sigma'(u_P)/\sigma(u_P)$, **and** $i f_i = ((k+1) - j) f_i$ (crucially relying on unreduced integer $i = k+1-j$).
  - Replacing $(\mu\sigma(u_P))^{-i^2}\sigma'(iu_P)$ by $g_i = (\mu\sigma(u_P))^{-i^2}(\sigma'(iu_P) - \frac{i\eta_{Mu_P}}{M}\sigma(iu_P))$ gives $g_{i+ur} = b^{ru^2+2ui} g_i$ and $M$-periodicity; factoring $z_0^{k+1} = z_0^{i+j}$ and shifting $i \mapsto i+ur$ produces eq. (12) $\mathcal{D}_w(ure) = \rho(ure)^2 b^{-ru^2} G \sum_{j=0}^{M-1} w_j b^{2uj}$ with no missing factor of 2.

---

### 4. Section 5: Non-Vanishing of the Hit Value $G$ After Reduction (Lines 322–396)

- **§5.1 (Lines 324–352):**
  - For $H = \langle P\rangle$ of odd order $r$ ($p \nmid r$), $\phi: E \to E' = E/H$ and $\pi = \widehat{\phi}$ are étale of degree $r$; $A \in \pi^{-1}(P)$ has exact order $r$ and $E'[r] = J \oplus K$ ($J = \langle A\rangle, K = \ker\pi$). Nondegeneracy of the Weil pairing forces $e_r(A, K) = \mu_r$ even for composite $r$.
  - For $\mathscr{L} = \pi^* L \simeq \mathcal{O}_{E'}(r[O'])$, any lift $g \in \mathcal{G}(\mathscr{L})$ over $a \in E'[r]$ satisfies $g^r = u$, $\delta_{-1}(g) = v g^{-1} \implies u = \delta_{-1}(g^r) = v^r u^{-1} \implies v^r = u^2$. Setting $T_a = u^{-1} v^{(r-1)/2} g$ ($r$ odd, no division by 2!) satisfies $T_a^r = 1$ and $\delta_{-1}(T_a) = T_a^{-1}$; uniqueness holds in all characteristics (including char 2) because $\alpha^r = \alpha^2 = 1 \implies \alpha = 1$.
  - $T_A^i s'$ are eigenvectors for $r$ distinct $K$-characters, hence linearly independent $\implies S_A = \sum_{i \bmod r} T_A^i s' \ne 0$. By uniqueness of $T_J$, $S_A$ descends to the 1-dimensional space $H^0(E'/J, \mathcal{O}([O'']))$; étaleness of $E' \to E'/J$ and $\pi$ forces simple zeros at $O'$, so $R_A = S_A'(0)/(s')'(0) \in \overline{k}^\times$. Twisting by $B_0 \in K$ yields $T_{A+B_0}^i s' = c^{-i^2/2} T_A^i s'$ covering all $\xi \in \mu_r$.

- **§5.2 (Lines 353–373):**
  - Verified every sign and constant on $\mathbb{C}/(\mathbb{Z}\omega + \mathbb{Z}\omega')$ with $u_P = \omega/r$ and $\eta_\omega \omega' - \eta_{\omega'}\omega = 2\pi i$: $\Psi(z) = e^{-\eta_\omega z^2/(2\omega)}\sigma(z)$ has multipliers $-1$ and $-\exp(-2\pi i r(z + r\omega'/2)/\omega)$, identifying $(T_A f)(z) = -f(z+\omega/r)$; $\nu_r = -e^{\eta_\omega u_P/2}/\sigma(u_P)^r = \mu_0^r$; and $g_i = \xi^{-i^2}(-1)^i \Psi'(iu_P)$ (eq. (13)). Compatible $\mu$ ($\xi \in \mu_r$) gives $G = (M/r) R_{A+B_0}$.

- **§5.3 (Lines 374–390):**
  - For arbitrary $\mu^M = \nu_M$, $\theta = \xi^r = b^{-1}$ of odd order $D \mid (M/r)$, $g = \gcd(D, r)$, $r_1 = r/g$, $D_1 = D/g$, $\eta = \theta^g$, $t r_1 \equiv 1 \pmod{D_1}$:
    - Shifting $l \mapsto l + D_1$ multiplies the $j$-th inner sum by $\theta^{-2jD_1}$, killing $g \nmid j$.
    - For $j = gk$, completing the square mod $D_1$ gives $\frac{M/r}{D_1} \Gamma (\xi^{g^2}\eta^{-t})^{-k^2}$ with $(\xi^{g^2}\eta^{-t})^{r_1} = \eta^{1-tr_1} = 1$, $\Gamma \overline{\Gamma} = D_1 \in k^\times$ (odd $D_1$ makes $(l,l') \mapsto (l'-l, l'+l)$ bijective), and remaining $k$-sum equal to $R_{A_1+B_1}$ on $[g]P$ (or $\Psi'(0) = 1$ when $r_1 = 1$, including $r_1 = 1, D_1 > 1$).

- **§5.4 (Lines 391–396):**
  - Over $R = W(k_1)$ (unramified DVR for finite extension $k_1/k$ splitting $E[M], E'[r], \mu_M$), smooth curve lift (ordinary or supersingular), étale lifts of $E[M], \phi, \pi, \psi$, freeness of invertible $R$-modules $\operatorname{Isom}(\mathscr{L}, t_a^* \mathscr{L})$, unit normalization of $T_a$, simple-zero check on special fiber ($R_{A+B_0} \in R^\times$), and Hensel lift of $\mu$ embed into $\mathbb{C}$ via a finitely generated characteristic-0 subring $R_0 \subset R$, transferring eq. (12)–(13) integrally to $R$ and hence to $k$ ($p \nmid M$).

---

## Computational Verification Summary

1. **Astra's Scripts (all reproduced cleanly):**
   - `check_identities.py`: all 10 checks OK.
   - `general_checks/`: `check_gauss.py` (1,707 triples, 191 Gauss norms), `check_synthetic.py` (11,022 tests), `check_chart_lift.py` (2,700 short charts, 9,801 zero tails, mod-$29^2$ lift), `check_asymmetric.py` (797 local, 306 orbit incl. char 2), `check_asymmetric_complex.py` (96-dps, worst err $9.26 \times 10^{-41}$). All matched `python-results.txt` identically.
2. **Independent Adversarial Test Suite (`f:\workspace\ecdlp-research\swarm_work\astra-algebra\`):**
   - [`test_sec2_edge_cases.py`](file:///f:/workspace/ecdlp-research/swarm_work/astra-algebra/test_sec2_edge_cases.py): 448 edge-case `(B, M)` instances ($B \in \{3, 5, 17, 65\}$, $M = B, B+2, 2B-1, B^2, B^3, \dots, B^{13}$, $B \mid M$, $a_{s-1}=1$, 4 relation orderings). Max greedy coeff/$B = 1.5882 < 2$; max $|t_i|/(hB) = 0.84$. All eq. (2) checks passed.
   - [`test_sec3_rep_independence.py`](file:///f:/workspace/ecdlp-research/swarm_work/astra-algebra/test_sec3_rep_independence.py): Verified 121-branch analytic trace $F_j(V)$ ($B=5, M=11$, shifted columns) across 3 distinct redundant digit representations of $j = 7$ on a **non-torsion** $P$ — exact agreement to $2.6 \times 10^{-56}$.
   - [`test_sec5_complex_mixed_gcd.py`](file:///f:/workspace/ecdlp-research/swarm_work/astra-algebra/test_sec5_complex_mixed_gcd.py): 80-digit complex check of §5.2–5.3 across 22 cases incl. mixed gcd $(M=135, r=9, D=15, g=3, r_1=3, D_1=5)$ — worst relative error $3.0 \times 10^{-57}$ ($5.5 \times 10^{-78}$ on mixed gcd).
   - [`test_sec2_to_5_adversarial.py`](file:///f:/workspace/ecdlp-research/swarm_work/astra-algebra/test_sec2_to_5_adversarial.py): Pure-Python $\mathbb{F}_{p^m}$ + confluent rank-1/rank-2 elliptic nets:
     - **TEST 1:** 4 non-cyclic odd groups (char 2 supersingular $\mathbb{Z}/3\times\mathbb{Z}/3, \mathbb{Z}/5\times\mathbb{Z}/5, \mathbb{Z}/9\times\mathbb{Z}/9$; odd char $\mathbb{Z}/6\times\mathbb{Z}/6$) + char 2 ord $\mathbb{F}_{32}$, char 3 ord $\mathbb{F}_9$, char 3 ss $\mathbb{F}_{27}$, $\mathbb{F}_{19}$; 7 full rank-2 DLP checks ($Q \in \langle P\rangle$ and $Q \notin \langle P\rangle$).
     - **TEST 2:** **Literal $M^2$-branch trace eq. (4)** evaluated directly from all $M^2$ preimages on actual finite-field curves (char 2 ss $\mathbb{F}_{64}$, char 5 $\mathbb{F}_{25}$, char 19 $\mathbb{F}_{19}$, char 131 $\mathbb{F}_{131}$ $M=5$ giving exact $\mathcal{D}_1([2]P) = \mathcal{D}_1([3]P) = 0$ for all 5 roots $\mu$).
     - **TEST 3:** 318 curves, 1,081 `(curve, P, M, mu)` instances across char 2 (ordinary & supersingular, incl. $r=9, M=81$ over $\mathbb{F}_{64}$), char 3 (ordinary & supersingular, incl. exact reproduction of §11.2's $\mathbb{F}_{243}$ trace-2 example), and 3 mixed-GCD curves over $\mathbb{F}_{271}$ ($r=9, M=135$, 216 instances with $g=3, r_1=3, D_1=5$). **Zero failures; $G \ne 0$ in 100% of cases.**
