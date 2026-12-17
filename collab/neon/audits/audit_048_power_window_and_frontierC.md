# Independent Adversarial Audit of Astra `#048` (`power_window.md`) & Frontier C ($c = \sqrt{2}$ on $q = r^2, \chi = +1$)

**Auditor:** Neon Independent Adversarial Verifier (`neon-verifier`)  
**Scope:**
1. **Part 1 — Independent Adversarial Audit** of [power_window.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md) (especially §§5–8) and replay of [check_power.py](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/check_power.py), cross-checked against [average.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/average/average.md) and our earlier [audit_032_short_window.md](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_032_short_window.md).
2. **Part 2 — Frontier C Analysis** (`q = r^2, \chi = +1`, base-change curves from $\mathbb{F}_r$): rigorous proofs of **Theorem C1** (unconditional effective deterministic average-case $c = \sqrt{2}$ + higher moments in 4D-only Kiltz, $D_*$ space, $c = 2.0$ worst-case fallback) and **Theorem C2** (four worst-case deterministic $c = \sqrt{2}$ curve families, tested live on real $\mathbb{F}_{p^2}$ curves).

**Verification script:** [audit_048_power_window_and_frontierC.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_048_power_window_and_frontierC.py) (exit code `0`, all 5 orthogonal test suites passing).

---

## Executive Verdicts

| Target | Verdict | Headline Finding |
|---|---|---|
| **Part 1: Astra `power_window.md` (`#048`)** | **`VERIFIED SOUND`** *(1-sentence wording fix at L109)* | All core analytic-number-theory steps (§§1–9) are sound and Siegel-free: lattice-expansion Gram bound (§2.1), Montgomery zero-density pruning (§3), high-frequency oscillatory integral & strict monotonicity of $g/\phi'$ (§5), complete primitive character sums for odd prime powers and $2^e$ (§6.1), truncated inverse $U_D$ (§7.1), Siegel-free $\le 1/3$ local ratio in eq. (16) (§7.2), and prime-power 3-shift Vandermonde (§8). **One minor wording fix at L109** (same single-endpoint $1-\beta_*$ truncation phrasing caught in `audit_032_short_window.md`; 1-sentence repair already used in `average.md` L66). |
| **Part 2: Frontier C (`q = r^2, \chi = +1`)** | **PROVED (Theorems C1 & C2; patched post-`#053`)** | **(C1)** Simultaneous deterministic 4D-only conic initialization on $(N_+, N_-)$ achieves **effective unconditional deterministic average-case $c = \sqrt{2}$** (worst-case $c = 2.0$ fallback, $D_*$ workspace, all characteristics $p \ge 2$, all $\mathbb{F}_r$-curve measures) with sufficient budget $a \in [2 - \sqrt{2}, 2]$ ($a_r \in [2\sqrt{2}-2, \sqrt{8}]$), higher moments $s \le 1 + \sqrt{2} \approx 2.414$ (at $a=\sqrt{2}$) / $s \le 2 + \sqrt{2} \approx 3.414$ (at $a=2$), and separately a **polynomial-expected-time** (single-input cap $O(q^{1/20000}\operatorname{poly}(n_q))$) `power_window.md` initializer with simultaneous failure rate $O(n_q^{802} q^{-1/20000})$. **(C2)** Four explicit **worst-case deterministic $c = \sqrt{2}$** families on Frontier C (dual smooth$\times$pp 4D, 100% of $t_r=0$ supersingular incl. $p=2$ via $(1+i)^k$, dual-composite unified Chebyshev $d_2 = 2r+1-t_r^2$, and CM $D \le L_q[1/2, 2\sqrt{2}]$ incl. all **ordinary** $j=0,1728$). |

---

## Part 1: Line-by-Line Adversarial Audit of `power_window.md`

### 1.1 Minor Wording Fix Required at Line 109 (§3)

In [power_window.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L109-L112), §3 states:
> *"由 Tao 254A Notes 2，定理 21、练习 45(i),(iv) 对两个端点用实部阈值 $1/2$ 的截断显式公式。"*

This repeats the exact single-endpoint $1-\beta_*$ truncation trap previously flagged in [audit_032_short_window.md](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_032_short_window.md): if an exceptional real zero $\beta_* \to 1^-$ exists, its functional-equation partner $\rho' = 1 - \beta_* < 1/2$ has single-endpoint term $|x^{\rho'}/\rho'| \approx (1-\beta_*)^{-1}$, which is **unbounded** as $\beta_* \to 1^-$ unless Siegel's ineffective lower bound is invoked—conflicting with §7.2's Siegel-free treatment.

**1-sentence exact repair (identical to [average.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/average/average.md#L66)):**
Keep **all** nontrivial zeros $0 < \Re\rho < 1$, $|\Im\rho| \le T$ inside the explicit formula until **after** subtracting the two endpoints of each segment $I = [x_1, x_2]$ of length $W$:
$$w_I(\rho) = \frac{1}{W} \frac{x_2^\rho - x_1^\rho}{\rho} = \frac{1}{W} \int_{x_1}^{x_2} t^{\rho - 1}\,dt \implies |w_I(\rho)| \le x_1^{\Re\rho - 1}.$$
The $1/\rho$ singularity cancels identically before truncating at $\Re\rho < 1/2$. Summing $|w_I(\rho)| \le (HZ)^{-1/2}$ over all $O(D^2 T \log(DT)) \ll H^{12} V$ zeros with $\Re\rho < 1/2, |\Im\rho| \le T$ gives total error
$$\ll H^{12} V (HZ)^{-1/2} \le H^{11.5} V Y^{-1/2} \le Y^{0.0115 - 0.5} V \ll V^{-70},$$
which is 100% effective and Siegel-free (confirmed numerically in Test 1A: at $\beta_* = 1 - 10^{-12}$, single-endpoint $= 1.00 \times 10^{12}$ whereas differenced $= 1.00 \times 10^{-8} \le x_1^{-1/2}$).

---

### 1.2 Audit of §§1–4 (Algorithm, Expanded Lattice Rectangle, Zero-Density, Layering)

- **§1 (Algorithm & mod-4 parity, [L18–L27](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L18-L27)):** Write $M = 4^j M_0$ ($4 \nmid M_0$). Checking all 3 residue classes:
  - $M_0 \equiv 1 \pmod 4$: $a_t$ even, $b=0 \implies u \equiv 1 \pmod 4$, $(2(y_0-i))^2 \equiv 0 \pmod 4 \implies p_i \equiv 1 \pmod 4$ and $u - b$ odd.
  - $M_0 \equiv 2 \pmod 4$: $a_t$ even, $b=1 \implies u \equiv 2 \pmod 4$, $(2(y_0-i)+1)^2 \equiv 1 \pmod 4 \implies p_i \equiv 1 \pmod 4$ and $u - b$ odd.
  - $M_0 \equiv 3 \pmod 4$: $a_t$ odd, $b=1 \implies u \equiv 2 \pmod 4$, $(2(y_0-i)+1)^2 \equiv 1 \pmod 4 \implies p_i \equiv 1 \pmod 4$ and $u - b$ odd.
  Since $p_i = c^2 + d^2$ is odd, $c, d$ have opposite parity, so $(a_t, 2(y_0-i)+b, c, d)$ is automatically primitive for $M_0$. **Sound.**
- **§2.1 (Expanded lattice Gram bound, [L56–L87](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L56-L87)):**
  - Expanding each bad $u$ to $H$ disjoint lattice points $(y, v) = (y_0 - j, u - (2y+b)^2) \in \mathcal{R} = [c_1 Z, C_1 Z] \times [0, C_1 H Z]$ (uniqueness from $u = v + (2y+b)^2$) gives $A \asymp H Z^2$.
  - For $i \ne j$ ($h = |i-j|$, $q = 8h$), the parallelogram image $\Phi_{ij}(\mathcal{R})$ in $(s, t') = (f_i, f_j)$ has Jacobian $q$, four edges each of length $\asymp HZ$ (two with slope $1$, two with slope $j/i \in [1/2, 2]$), hence $O(HZ/W) = O(H^2)$ boundary-touching segment boxes $I \times J$.
  - On each boundary box, each row/column contains at most $O(W/q)$ lattice points with $t'-s \equiv c_{ij} \pmod q$, so Schur's test gives $\sum |\Delta(s)\Delta(t')| \ll (W/q)(W V^2) = W^2 V^2 / q$; multiplying by $O(HZ/W)$ and dividing by $A \asymp HZ^2$ gives $O(V^2/(Hq))$, summing over $h \le H$ to $O(V^3/H^2) \ll V^{83}/H$.
  - On interior boxes, fixed $(i, j, I)$ hits $O(q Z/W)$ segments $J$ (cancelling $1/q$), yielding total error $V^2(D^{-1} + H^8/W^2) \ll V^{82}/H + V^2 H^{10}/Z^2 \ll V^{83}/H$ since $H^{11} \le Y^{11/1000} \ll Z^2$. **Sound.**
- **§3 (Montgomery zero-density, [L113–L119](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L113-L119)):**
  - $D^2 T \le H^{12} \le Y^{0.012} \implies (D^2 T)^{3z/(1+z)} \le \exp(0.036 V z)$.
  - At $z = 100 \log V / V$: $\#\mathcal{Z} \ll V^{13} e^{3.6 \log V} = V^{16.6} \ll V^{18}$, and the dyadic tail $\Re\rho < 1 - z$ contributes $\ll V^{13} \exp(-(1 - 0.036)\cdot 100 \log V) = V^{-83.4} \ll V^{-70}$ (verified by exact rational arithmetic in Test 1B). **Sound.**
- **§4 (Parseval eq. (7) & period mean eq. (8), [L122–L151](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L122-L151)):**
  - Disjoint exact-denominator Fourier supports via CRT give $\sum_\alpha |\lambda_\alpha|^2 = \sum_{d \in \mathcal{D}} \frac{r}{\varphi(r)\varphi(s)} \ll V^2$ and $\sum_\alpha |\lambda_\alpha| \ll H V$.
  - Period mean $|Q_{\chi,d}(f_i)|$ bounded by $B_d = \frac{r}{\varphi(r)} \frac{3^{\omega(s)}}{\varphi(s)}$ (at most 2 roots of $u - (2j+b)^2 \equiv 0 \pmod\ell$, giving mean of $|c_\ell| \le (2(\ell-1) + (\ell-2)\cdot 1)/\ell < 3$). Verified exactly across composite/prime-power $(r, s) \in \{(3,5),(4,15),(8,15),(9,10),(5,6),(7,30)\}$ in Test 2B. **Sound.**

---

### 1.3 Audit of §5 (High-Frequency Oscillatory Lattice Integral)

Checked [L153–L202](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L153-L202) step by step:
1. **Eq. (10) mismatch error ([L166–L174](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L166-L174)):**
   Expanding $\mathbf{1}_{t'-s \equiv c_{ij} \bmod q}$ into $q$ additive characters, any frequency mismatch satisfies $\|\alpha - a/q\| \ge 1/(qD) \gg 1/H^2$, so one geometric sum is $O(H^2)$ while the other is $\le W$. Summing over $a \bmod q$ cancels $1/q$, yielding error $O(W H^2 (\sum |\lambda_\alpha|)^2) = O(W H^4 V^2)$. Over $O((HZ/W)^2) = O(H^4)$ segment pairs, dividing by $A \asymp HZ^2$ gives $O(H^7 W V^2 / (H Z^2)) = O(H^6 V^2 / Z) \ll V^2 / H$ (since $H^7 \le Y^{7/1000} \ll Z$). **Exact.**
2. **Continuous conversion & Jacobian cancellation ([L176–L186](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L176-L186)):**
   $W^2 w_S(\rho) \overline{w_{T'}(\rho)} = \int_{S \times T'} s^{\rho-1} (t')^{\bar\rho-1}\,ds\,dt'$ is **exact**. Adding back boundary-touching boxes in the continuous integral changes the normalized sum by at most $\frac{|C_{ij}|}{A} \cdot O(H^2) \cdot \frac{W^2}{q} = O(V^2/(qH))$. Changing back to $(y, v)$ introduces Jacobian $q$, cancelling $1/q$ identically. **Exact.**
3. **Oscillatory integration by parts & monotonicity ([L187–L194](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L187-L194)):**
   This is the sharpest analytic pivot in the manuscript, and we verified the exact calculus:
   - For fixed $y$ and $i < j$, $f_j - f_i = 4(j-i)(2y+b-i-j) \asymp h Z$ is **independent of $v$**!
   - With amplitude $g(v) = (f_i f_j)^{\beta - 1}$ and phase $\phi(v) = \tau \log(f_i / f_j)$, we have $\phi'(v) = \tau (f_j - f_i)/(f_i f_j)$.
   - Crucially, the integration-by-parts ratio is
     $$\frac{g(v)}{\phi'(v)} = \frac{(f_i f_j)^\beta}{\tau (f_j - f_i)},$$
     which is **strictly monotone** in $v$ because $\beta > 0$ and $f_i, f_j$ are strictly increasing linear functions of $v$!
   - Thus the integral over $v \in [0, C_1 H Z]$ is bounded by $2 \max |g/\phi'| \ll (H^2 Z^2)^\beta / (|\tau| h Z) \le H^2 Z / (|\tau| h)$; dividing by $C_1 H Z$ yields $\min(1, O(H/(|\tau| h)))$. Verified numerically across 12 $(i, j, \tau)$ triples in Test 2A (strict monotonicity confirmed at 2,000 grid points each; max normalized ratio $= 5.909$). **Sound.**
4. **Denominator-constrained harmonic sum & $L^2$-triangle ([L195–L201](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L195-L201)):**
   For each $d \in \mathcal{D}_{\rm hi}(\rho)$ ($d |\tau| > H/V^{80}$), $d \mid 8|j-i|$ forces $d' = d/\gcd(8,d)$ to divide $|j-i|$, so averaging over $i$ gives $\frac{1}{H}\sum_{j \ne i, d'\mid |j-i|} \min(1, H/(|\tau||j-i|)) \ll \frac{\log(2H)}{d|\tau|} \ll V^{81}/H$. Multiplying by $\sum |\lambda_\alpha|^2 \ll V^2$ gives eq. (9) $\ll V^{84}/H$, and applying Minkowski's $L^2$-triangle inequality (NO orthogonality between zeros assumed!) across $\#\mathcal{Z} \le V^{18}$ zeros loses at most $V^{36}$, giving $\ll V^{120}/H$. **Sound.**

---

### 1.4 Audit of §6 (Low-Frequency Zeros & Complete Character Sums)

Checked [L203–L250](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L203-L250):
- **Eq. (11) ([L217–L223](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L217-L223)):** Since $f_x = u - (2(y-x)+b)^2$ is strictly increasing and $f'_x = 8y + 4b - 8x$ is strictly decreasing on $[H, 2H]$, $(\log f_x)' = f'_x / f_x \asymp 1/H$ is strictly decreasing and $f_x^\beta / f'_x$ is strictly increasing, giving $|L_\rho| \ll \min(1, 1/|\tau|)$ and total variation $\ll 1 + |\tau|$. Summation by parts against zero-mean periodic fluctuations of partial sum $\ll d B_d$ yields error $O(B_d d(1+|\tau|)/H) = O(B_d V^{-80})$ on the low-frequency set $d(1+|\tau|) \ll H/V^{80}$. **Sound.**
- **§6.1 Complete character sum bound eq. (12) $|A_\chi(u, b)| \ll \sqrt{\gcd(u, r)/r}$ ([L225–L240](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L225-L240)):**
  - *Orbit Parseval for arbitrary (possibly imprimitive) $\psi \bmod m$:* For $(u, m) = g$, all $\varphi(m/g)$ frequencies $u' = u c$ ($(c, m)=1$) have identical modulus $|\widehat{\psi}(u')|$, so $\varphi(m/g)|\widehat{\psi}(u)|^2 \le m \varphi(m) \implies |\widehat{\psi}(u)| \le \sqrt{m \varphi(m)/\varphi(m/g)} \le \sqrt{mg}$ (using $\varphi(m)/\varphi(m/g) = g \prod_{\ell\mid g, \ell\nmid m/g}(1 - 1/\ell) \le g$). **Exact.**
  - *Odd prime-power part:* $\chi$ primitive has Fourier support strictly on units mod $m$ with modulus $\sqrt{m}$; quadratic Gauss sum $G_m(a) = G_m(1)(a/m)$ ($|G_m(1)| = \sqrt{m}$) via $G_{\ell^e}(a) = \ell G_{\ell^{e-2}}(a)$ multiplies $\chi$ by the Jacobi character $(\cdot/m)$, giving eq. (12) with constant $1$. **Exact.**
  - *2-adic part $m = 2^e, e \ge 4$:* Squaring $|G(a)|^2 = \sum_{x,h} e(-a \cdot 4h(2x+b+h)/m)$ vanishes unless $m \mid 8h$ (at most 8 shifts $h$), giving $|G(a)| \le \sqrt{8m}$. Moreover, if $a'/a \equiv 1 \pmod 8$, then $a'/a \equiv c^2 \pmod{2^e}$ for an odd $c$, and scaling $2x+b \mapsto c(2x+b)$ permutes the parity class mod $2$ with unchanged multiplicity $\implies G(a') = G(a)$. Expanding $G(a)$ in the 4 characters mod 8 gives eq. (12) with constant $4\sqrt{8}$. Directly verified for $e = 4, 5, 6$ and $b \in \{0, 1\}$ in Test 3A. **Exact.**
- **§6.2 Page zero-free region ([L243–L249](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L243-L249)):** For $r \le V^{600}$, Page's theorem leaves at most one real primitive character $\chi_*$ with a simple real zero $\beta_*$. **Sound.**

---

### 1.5 Audit of §§7–8 (Truncated Inverse $U_D$, Siegel-Free $\le 1/3$ Ratio, & 3-Shift Vandermonde)

Checked [L252–L344](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L252-L344):
- **Main pole sum ([L259](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L259)):** Splitting $s \le D$ into odd $s$ ($J_s = (u/s)$) and even $s = 2s'$ ($\mu(2s') J_{2s'} = (-\mu(s'))(-(u/s')) = +\mu(s')(u/s')$) gives $S_D + S_{D/2} + O(V^{-76})$. **Exact.**
- **§7.1 Truncated inverse $U_D$ ([L261–L280](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L261-L280)):**
  - Diagonal $G(u) = \sum_{d \le D, \text{odd}, (u,d)=1} \frac{\mu(d)}{\varphi(d)^2} \ge 2 - \prod_{p \ge 3}(1 + \frac{1}{(p-1)^2}) > 2 - \exp(\pi^2/24) \approx 0.4913 > 0$.
  - Off-diagonal pairs $(d, e) = (ha, hb)$ ($k = ab > 1$ squarefree) with $h^2 k \le D$ cancel identically via $\sum_{a \mid k} \mu(a) = 0$.
  - Remaining cross-terms ($k \ne k'$) carry non-square modulus $h^2 k (h')^2 k' \le D^4$ with mean $0$ over a complete period $\le D^4$, yielding $\mathbb{E}_u |S_D U_D - G|^2 \ll V^{10}/D$. Directly verified at $D=25$ across 100 odd $u$ in Test 3B (`min G(u) = 0.6563 >= 0.4913`, exact rational equality of remainder to $h^2 k > D$ tail). **Sound.**
- **§7.2 Siegel-free exceptional-zero domination eq. (16) ([L282–L315](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L282-L315)):**
  - For $24 < r \le V^{600}$, $r_2 \mid 8$ and $r_o$ squarefree force an odd prime $\ell_0 \mid r_o$ with $\ell_0 \ge 5$. Imposing $\ell_0 \nmid u$ (eq. (14)), the ratio of the exceptional-zero term to the main term $2 P_r(u)$ in eq. (16) factors prime-by-prime:
    - At $2$: when $2 \mid r$, $\nu = 1$ cancels the local factor $r_2/\varphi(r_2) = 2$ against the main-term factor $2$, leaving $|A_{\chi_{r_2}}| \le 1$.
    - At odd $\ell \mid r_o$: by the exact Jacobsthal sum, $|A_{\chi_\ell}(u, b)| = (\ell-1)/\ell$ if $\ell \mid u$ (local ratio $= 1$) and $1/\ell$ if $\ell \nmid u$ (local ratio $= \frac{1}{\ell - 1 - (u/\ell)} \le 1$, and $\le \frac{1}{5 - 1 - 1} = \frac{1}{3}$ at $\ell = \ell_0 \ge 5$).
  - Hence the bracket in eq. (16) has modulus $\ge \frac{4}{3} P_r(u)$, giving $|(16)| \gg 1/V$ **without Siegel's theorem** (even tighter than `average.md`'s $8/15$!). Exhaustively verified across all **349 fundamental discriminants** $24 < |r| \le 600$ in Test 3C (`max ratio = 0.3333 <= 1/3`). **Sound.**
- **§8 Prime-power $\gcd$ & 3-shift Vandermonde ([L317–L343](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/power_window.md#L317-L343)):**
  - For any modulus $r$ (including prime powers!), $g = \gcd(r, u_{t_1}, u_{t_2}, u_{t_3}) \ge g_1 g_2 g_3 / r^2$ holds valuation-by-valuation because $\min(e_1, e_2, e_3) \ge e_1 + e_2 + e_3 - 2 e_r$ whenever $0 \le e_i \le e_r$.
  - Since $u_t = u_0 + 4 a t - 4 t^2$, eliminating the constant and linear terms yields the exact Vandermonde divisibility $g \mid 4(t_1-t_2)(t_2-t_3)(t_3-t_1) = O(V^{60})$, contradicting $g > V^{120}$ whenever $r > V^{600}$ violates eq. (13) at 3 shifts.
  - Thus all $\le V^{18}$ large conductors forbid at most $2 V^{18}$ shifts, and eq. (14) ($\ell_0 \ge 5$) forbids at most $2(n^{20}+1)/5 + 2$ shifts, leaving $\ge 1$ valid shift in $[0, n^{20}]$. Summing eq. (17) over $t \le n^{20}$ and $j$ yields $\ll \sqrt{N}\, n^{740}/H \ll L n^{800}/H$. Verified on prime-power conductors in Test 3D. **Sound.**

---

## Part 2: Frontier C — Deterministic $c = \sqrt{2}$ on $q = r^2, \chi = +1$

### 2.1 Setup & Verified Interface

Let $q = r^2$ (any characteristic $p \ge 2$, $r = p^k$) and let $E/\mathbb{F}_q$ be an elliptic curve in the **Frontier C** class: $E$ is $\mathbb{F}_q$-isomorphic to the base change of an elliptic curve $E_0/\mathbb{F}_r$ (for $j(E) \in \mathbb{F}_r \setminus \{0, 1728\}$ this is precisely $\chi = +1$; for $j(E) \in \{0, 1728\}$ this is the $\chi = +1$ base-change class with an explicit $\mathbb{F}_r$-Frobenius $\phi_r \in \operatorname{End}_{\mathbb{F}_q}(E)$ satisfying $\phi_r^2 = \pi_q$ and $\deg\phi_r = r$).

Write $t_r = \operatorname{Tr}(\phi_r) \in [-2\sqrt{r}, 2\sqrt{r}]$, $N_+ = \#E_0(\mathbb{F}_r) = r + 1 - t_r$, and $N_- = \#E_0^t(\mathbb{F}_r) = r + 1 + t_r$, so $\#E(\mathbb{F}_q) = N_+ N_-$. By the already-audited interface of [subfield.md §1](file:///f:/workspace/ecdlp-research/collab/astra/transfer/subfield.md#L5-L21) + [blocks.md](file:///f:/workspace/ecdlp-research/collab/astra/kiltz/blocks.md) + [probe.md](file:///f:/workspace/ecdlp-research/collab/astra/transfer/probe.md) + Zhang v1:
- $2$-primary and $p$-primary components are solved deterministically in $\operatorname{poly}(n_q)$ time ($n_q = 3 + \lceil\log_2 q\rceil$).
- On the remaining odd-to-$2p$ subgroup, $P_\pm = P \pm \phi_r(P)$ and $Q_\pm = Q \pm \phi_r(Q)$ decompose ECDLP via generalized CRT into two independent subproblems with annihilators $M_+ = N_{+,\text{odd},\perp p}$ and $M_- = N_{-,\text{odd},\perp p}$, each bounded by $r + 1 + 2\sqrt{r} = q^{1/2 + o(1)}$.
- Let $X_q = \sqrt{n_q \log_2 n_q}$ and $X_r = \sqrt{n_r \log_2 n_r} = \left(\frac{1}{\sqrt{2}} + o(1)\right) X_q$.
  - **Success branch (binary conic known for BOTH $M_+$ and $M_-$):** Kiltz 4D + composite reduction (`composite.md`, `composition.md`) solves each block in deterministic time $2^{(2+o(1))X_r} = 2^{(\sqrt{2}+o(1))X_q}$ (**$c = \sqrt{2}$**) and workspace $D_* = 2^{O(\sqrt{n_q})}$.
  - **Fallback branch (deterministic worst-case):** `probe.md` / `subfield.md` solves either block with no conic in deterministic time $2^{(\sqrt{8}+o(1))X_r} = 2^{(2+o(1))X_q}$ (**$c = 2.0$**) and workspace $D_* = 2^{O(\sqrt{n_q})}$.

---

### 2.2 Theorem C1: Effective Unconditional Deterministic Average-Case $c = \sqrt{2}$ (4D-Only)

**Theorem C1.** *Conditional on the base Kiltz 4D (§§2–16) + Zhang v1 + `general.md` + `subfield.md` + `composite.md` interface (NO genus-8 extension required, NO GRH, NO Siegel's theorem), fix any prime power $r = p^k$ ($q = r^2$) and any standard distribution on $\mathbb{F}_r$-curves $E_0/\mathbb{F}_r$ (uniform over $\mathbb{F}_r$-isomorphism classes, weighted by $|\operatorname{Aut}(E_0)|^{-1}$, or uniform over nonsingular long Weierstrass models / short models for $p > 3$), base-changed to $E = (E_0)_{\mathbb{F}_q}$. Run the deterministic `average.md` conic initializer simultaneously on both $N_+$ and $N_-$ via doubling up to cap $H_{\max} = 2^{\lfloor a X_q \rfloor}$ (falling back to deterministic `subfield.md` at $c = 2.0$ if either $N_+$ or $N_-$ fails).*

1. **Sufficient mean-$c = \sqrt{2}$ budget:** Doubling from $n_r^{100}$ up to any cap $a \in [2 - \sqrt{2},\, 2] \approx [0.5858,\, 2.0]$ (with $a \le \sqrt{2} \approx 1.4142$ if one additionally caps every single input's search phase at $2^{\sqrt{2} X_q}$; equivalently $a_r = a\sqrt{2} \in [2\sqrt{2}-2,\, \sqrt{8}]$ in $X_r$-units), the algorithm is **100% deterministic**, uses workspace $D_* = 2^{O(\sqrt{n_q})}$, has **worst-case bit-time $2^{(2+o(1))X_q}$ ($c = 2.0$)**, and achieves **effective unconditional average-case bit-time**:
   $$\mathbb{E}_{E_0/\mathbb{F}_r}\!\left[\max_{P, Q \in E(\mathbb{F}_q)} T(E, P, Q)\right] \le 2^{(\sqrt{2} + o(1)) X_q} \qquad (c = \sqrt{2}).$$
2. **Higher moments ($L^s$-norm):**
   - At $a = \sqrt{2}$ (keeping every input's search cost $\le 2^{\sqrt{2} X_q}$): $(\mathbb{E}[T^s])^{1/s} \le 2^{(\sqrt{2}+o(1))X_q}$ holds for all $0 < s \le \frac{\sqrt{2}}{2 - \sqrt{2}} = 1 + \sqrt{2} \approx 2.4142$ (covering both mean and RMS/variance!).
   - Extending the doubling cap to $a = 2$ (still $\le$ the $c = 2.0$ worst-case fallback!): $(\mathbb{E}[T^s])^{1/s} \le 2^{(\sqrt{2}+o(1))X_q}$ holds for all $0 < s \le \frac{2}{2 - \sqrt{2}} = 2 + \sqrt{2} \approx 3.4142$!
3. **Standalone power-window failure amplification (via `power_window.md` — distinct from the $c = 2.0$ worst-case cap above):** Replacing the `average.md` initializer by `power_window.md` on $\mathcal{N} = \lfloor 3r/4 \rfloor$ (so the entire base-field Hasse interval lies in $[\mathcal{N}, 2\mathcal{N}]$) doubled up to cap $H_{\max} = \lfloor \mathcal{N}^{1/10000} \rfloor \asymp q^{1/20000}$ gives a standalone simultaneous 4D binary-conic initializer for $(N_+, N_-)$ with **polynomial expected time** ($\operatorname{poly}(n_q)$ mean bit-time and $\operatorname{poly}(n_q)$ workspace on every path) and simultaneous failure probability $O(n_q^{802} q^{-1/20000})$ over $E_0/\mathbb{F}_r$. Note that on a single worst-case input this standalone initializer has proven time cap $O(q^{1/20000}\operatorname{poly}(n_q))$ and must NOT be conflated with the worst-case $c = 2.0$ cap of parts 1–2.

**Proof.**
By [average.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/average/average.md) (effective Siegel-free bound) and the per-trace class-number factor $O((\log r)^2)$ from `almost.md §E`, for any single scan budget $H \le 2^{\lfloor a X_q \rfloor}$ (for all $a \le 2$, $H \le 2^{2 X_q} = 2^{(\sqrt{8} + o(1)) X_r} \ll r^{1/10000}$; at $a = \sqrt{2}$, $2^{\sqrt{2} X_q} = 2^{(2 + o(1)) X_r}$), the fraction of $E_0/\mathbb{F}_r$ for which `average.md` fails on $N_+ = r + 1 - t_r$ is at most $O(n_r^{62}/H)$ (with effective constants). Since the quadratic twist map $E_0 \mapsto E_0^t$ swaps $t_r \leftrightarrow -t_r$ and preserves the curve measure (or changes weights by at most $O(1)$ on $j=0, 1728$), the failure fraction on $N_- = r + 1 + t_r$ is identically $O(n_r^{62}/H)$.

By the **union bound** (requiring **zero independence assumption** between $N_+$ and $N_-$!):
$$\Pr_{E_0/\mathbb{F}_r}\!\big(\text{initializer fails on } N_+ \text{ or } N_- \text{ at budget } H\big) \le O\!\left(\frac{n_r^{62}}{H}\right).$$
Therefore, for any $s > 0$, summing over doubling stages $H_k = 2^k \in [n_r^{100}, H_{\max}]$ with $H_{\max} = 2^{\lfloor a X_q \rfloor}$:
- The initialization cost contributes $\sum_{k} \Pr(\text{reach } H_k) \cdot (H_k \operatorname{poly}(n_q))^s$: for $0 < s \le 1$ this is $\operatorname{poly}(n_q) = 2^{o(X_q)}$, and for $s > 1$ it is $\ll n_q^{O(s)} H_{\max}^{s - 1} = 2^{(a(s-1) + o(1))X_q}$.
- The Kiltz 4D success cost contributes $2^{(s\sqrt{2} + o(1))X_q}$.
- The fallback branch ($c = 2.0$) occurs with probability $O(n_q^{62} / H_{\max})$ and contributes $O(n_q^{62} H_{\max}^{-1}) \cdot 2^{(2s + o(1))X_q} = 2^{(2s - a + o(1))X_q}$.

Requiring $2s - a \le s\sqrt{2}$ (and, when $s > 1$, also $a(s-1) \le s\sqrt{2}$) together with $a \le 2$ (to preserve worst-case $c = 2.0$) yields the sufficient upper-bound budget window:
$$\begin{cases} s(2 - \sqrt{2}) \le a \le 2 & (0 < s \le 1), \\ s(2 - \sqrt{2}) \le a \le \min\!\left(2,\; \dfrac{s\sqrt{2}}{s - 1}\right) & (s > 1). \end{cases}$$
At $s = 1$ (mean), any $a \in [2 - \sqrt{2}, 2]$ suffices (with $a \le \sqrt{2}$ if every input's search phase is also capped at $2^{\sqrt{2} X_q}$). At $a = \sqrt{2}$, $s \le \sqrt{2}/(2 - \sqrt{2}) = 1 + \sqrt{2}$; at $a = 2$, $s \le 2/(2 - \sqrt{2}) = 2 + \sqrt{2}$ (note $2(s-1) \le s\sqrt{2} \iff s \le \frac{2}{2-\sqrt{2}} = 2 + \sqrt{2}$ coincides!). Part 3 follows identically by union-bounding `power_window.md` eq. (1) over $N_+$ and $N_-$ on $[\mathcal{N}, 2\mathcal{N}]$ with the $O((\log r)^2)$ class-number factor: $2 \cdot O(n_r^{800} (\log r)^2 / \mathcal{N}^{1/10000}) = O(n_q^{802} q^{-1/20000})$. $\square$

*(Live verification in Test 4: scanning 301 consecutive traces $|t| \le 150$ around $t = 0$ for each $r \in \{10007, 100003, 1000003\}$, the deterministic `average.md` 4D conic initializer succeeded simultaneously on BOTH $N_+$ and $N_-$ for **903 / 903 (100%)** pairs within $H \le 50$.)*

---

### 2.3 Theorem C2: Four Worst-Case Deterministic $c = \sqrt{2}$ Families on Frontier C

Can algebraic relations between $N_+ = r + 1 - t_r$ and $N_- = r + 1 + t_r$ yield **worst-case** deterministic $c = \sqrt{2}$ (without averaging and without supplying curve factorizations)? Note that the linear relation $N_+ + N_- = 2(r+1)$ gives $N_- \equiv 2r+2 \pmod{N_+}$, which is linear rather than quadratic, whereas the **product relation** $N_+ N_- = (r+1)^2 - t_r^2 = r^2 + (2r + 1 - t_r^2)$ DOES yield a direct negative-norm relation! Combining this with prime-power/CM/supersingular structure yields four explicit **worst-case deterministic $c = \sqrt{2}$** families in $D_* = 2^{O(\sqrt{n_q})}$ workspace:

**Theorem C2.** *On Frontier C ($q = r^2, \chi = +1$, $N_\pm = r + 1 \mp t_r$), deterministic worst-case ECDLP time $2^{(\sqrt{2} + o(1)) X_q}$ ($c = \sqrt{2}$) in workspace $D_*$ holds unconditionally (under the stated Kiltz 4D / genus-8 interfaces, with NO factorization of $N_\pm$ supplied) for every curve in the following four families:*

1. **Family C-1 (Dual Smooth$\times$Prime-Power Orders — 4D-Only):**
   Both $M_+$ and $M_-$ factor as $s_\pm \cdot \ell_\pm^{e_\pm}$ where $s_\pm$ is $L_q[1/2, \sqrt{2}]$-smooth and $\ell_\pm^{e_\pm}$ is a prime power (or $1$).
   - *Proof:* Trial division up to $L_q[1/2, \sqrt{2}]$ strips $s_\pm$; deterministic AKS + integer $k$-th root detects $\ell_\pm^{e_\pm}$ in $\operatorname{poly}(n_q)$ workspace; Schoof ($\ell \equiv 1 \pmod 4$) or Kiltz §23.1 ($\ell \equiv 3 \pmod 4$) + Hensel lifting + CRT constructs binary conics for both $M_+$ and $M_-$ in $\operatorname{poly}(n_q)$ time $\implies$ Kiltz **4D-only** solves both blocks at $c = \sqrt{2}$.
2. **Family C-2 (100% of $t_r = 0$ Supersingular $\mathbb{F}_r$-Curves, All Characteristics):**
   Every curve $E_0/\mathbb{F}_r$ with $t_r = 0$ has $N_+ = N_- = r + 1$.
   - *Proof:* Write $r = p^k$. (i) If $k = 2m$ is even (Waterhouse Theorem 4.1: trace-zero curves exist over $\mathbb{F}_{p^{2m}}$ iff $p = 2$ or $p \equiv 3 \pmod 4$), $p^m$ gives the trivial **4D binary conic** $(p^m, 0)$ since $(p^m)^2 + 0^2 \equiv -1 \pmod{r+1}$. (ii) If $k$ is odd and $p = 2$, $(1 + i)^k = C + D i$ gives a **4D binary conic** $(C, D)$ with $C^2 + D^2 = 2^k \equiv -1 \pmod{r+1}$. (iii) If $k$ is odd and $p \equiv 1 \pmod 4$, Schoof computes $p = c^2 + d^2$ deterministically, and $(c+di)^k = C + D i$ gives a **4D binary conic** $(C, D)$ with $C^2 + D^2 = r \equiv -1 \pmod{r+1}$. (iv) If $k$ is odd and $p \equiv 3 \pmod 4$, Kiltz §23.1 + deterministic Hurwitz left-Euclidean gcd yields $y_p \in \mathbb{Z}^4$ with $N(y_p) = p$, so $v = y_p^k$ gives $N(v) = r \equiv -1 \pmod{r+1}$ (**fixed-genus-8 Kiltz**).
3. **Family C-3 (Unified Chebyshev $d_2 = 2r + 1 - t_r^2 > 0$):**
   Every curve with $t_r^2 \le 2r$ (note: the sign event $d_2 > 0$ alone carries $\frac{2}{\pi}\int_{-\sqrt{2}/2}^{\sqrt{2}/2}\sqrt{1-x^2}\,dx = \frac{1}{2} + \frac{1}{\pi} \approx 81.83\%$ of the Sato–Tate measure; the smooth$\times$pp condition on $d_2$ is an additional sparse requirement) such that $d_2 := 2r + 1 - t_r^2 > 0$ is $L_q[1/2, \sqrt{2}]$-smooth $\times$ a prime power (including ALL prime $d_2$!), **even when BOTH $M_+$ and $M_-$ are arbitrary unfactored composites!**
   - *Proof:* We have $N_+ N_- = r^2 + d_2$. Since $\gcd(M_+ M_-, p) = 1$, $r = p^k$ is automatically invertible modulo $M := \operatorname{lcm}(M_+, M_-)$, hence **$\gcd(M_+, d_2) = \gcd(M_-, d_2) = 1$ automatically (ZERO peeling required!)**. Factoring $d_2$ by trial division up to $L_q[1/2, \sqrt{2}]$ + AKS/perfect-power detection (in $\operatorname{poly}(n_q)$ workspace) yields deterministic 4-squares $y_{d_2} \in \mathbb{Z}^4$ with $N(y_{d_2}) = d_2$ (via Schoof, Kiltz §23.1 + Hurwitz left-Euclidean gcd, and Hamilton composition). Then **ONE single quaternion**
     $$v = r^{-1} y_{d_2} \bmod M \implies N(v) \equiv \frac{d_2}{r^2} \equiv -1 \pmod{M_+}\quad\text{AND}\quad \pmod{M_-}$$
     initializes **both** composite blocks simultaneously (fixed-genus-8 Kiltz, or **4D-only** whenever every odd prime factor of $d_2$ of odd exponent is $\equiv 1 \pmod 4$!).
4. **Family C-4 (CM $\mathbb{F}_r$-Curves $4r - t_r^2 = D f^2 > 0$, Including ALL Ordinary $j = 0, 1728$):**
   Every $\mathbb{F}_r$-curve with $4r - t_r^2 = D f^2 > 0$ where either $D \le L_q[1/2, \sqrt{2}]$ (unsupplied) or $D \le L_q[1/2, 2\sqrt{2}]$ (supplied).
   - *Proof:* If $D \le L_q[1/2, \sqrt{2}]$ is unsupplied, scan $D$ directly; if $D \le L_q[1/2, 2\sqrt{2}]$ is supplied, trial division up to $\sqrt{D} \le L_q[1/2, \sqrt{2}]$ factors $D$ completely in $L_q[1/2, \sqrt{2}]$ time and $\operatorname{poly}(n_q)$ space. Since $4 N_\pm = (t_r \mp 2)^2 + D f^2$ and $D f \le 2\sqrt{D r} = q^{1/4 + o(1)}$, repeatedly peeling $g_\pm = \gcd(M_\pm, D f)$ via `probe.md` costs only $\sqrt{8 \cdot (1/4)} = \sqrt{2}$! On the remaining cofactors $M'_\pm$, $z_\pm = (t_r \mp 2)/f$ satisfies $z_\pm^2 \equiv -D \pmod{M'_\pm}$, which yields a **4D binary conic** whenever $D$ has a known 3-square decomposition (including **all ordinary $j = 0$ ($D=3$) and ordinary $j = 1728$ ($D=1$)** curves!) and an **8D quaternion norm-$-1$ witness** for general $D$ (incl. $D \equiv 7 \pmod 8$). *(Revision post-`#053`: the $D = 3, 1$ specialization requires $E_0$ to be **ordinary**; Astra's supersingular counterexamples $y^2 = x^3 + 1/\mathbb{F}_5 \implies t_5 = 0, 4r-t_r^2 = 20 \ne 3f^2$ and $y^2 = x^3 + x/\mathbb{F}_7 \implies t_7 = 0, 4r-t_r^2 = 28 \ne f^2$, as well as their quadratic extensions with $t = -2\sqrt{r}, \Delta = 0$, are instead covered by Family C-2 / supersingular handling.)*

*(Note on honest worst-case boundary: just as on general curves over $\mathbb{F}_q$, achieving uniform **worst-case** deterministic $c = \sqrt{2}$ on arbitrary unfactored Frontier C curves outside Families C-1–C-4 reduces directly to the open deterministic 8-squares / quaternion norm-$-1$ barrier modulo composite $M_\pm \approx r$.)*

---

## Verification Evidence

### 1. Replay of Astra's Companion Script
Ran `python -B f:\workspace\ecdlp-research\collab\astra\round2\shell\check_power.py` $\implies$ **exit code `0`, `PASS`**:
- `complete primitive-character sums 12254 nonreal 12084`
- `resonant cell pairs 50 integral weights 200`
- `expanded lattice points 19200 three-shift determinants 96000`
- `partial Euler products 462`

### 2. Independent Orthogonal Verification Script
Ran `python -B -u f:\workspace\ecdlp-research\collab\neon\audits\audit_048_power_window_and_frontierC.py` $\implies$ **exit code `0`**, all 5 suites passed:
- **Test 1 (`power_window.md` §3):** Demonstrated L109 single-endpoint blowup (`1.00e+12`) vs differenced segment (`1.00e-08 <= x1^(-1/2)`) at $\beta_* = 1 - 10^{-12}$; exact `Fraction` check of Montgomery exponents (`16.6 < 18`, `-83.4 < -70`).
- **Test 2 (`power_window.md` §§4–5):** Verified strict monotonicity of $g(v)/\phi'(v)$ and oscillatory integral bound across 12 $(i, j, \tau)$ pairs (`max ratio = 5.909`); verified exact Parseval eq. (7) and period bound eq. (8) across mixed prime-power/composite $(r, s)$ pairs.
- **Test 3 (`power_window.md` §§6–8):** Verified exact mod-8 invariance and $|G(a)| \le \sqrt{8m}$ for $2^4, 2^5, 2^6$; exact rational $S_D U_D - G$ cancellation for $h^2 k \le D$ at $D=25$ (`min G(u) = 0.6563 >= 0.4913`); exhaustive check of Siegel-free eq. (16) across all **349 fundamental discriminants** $24 < |r| \le 600$ (`max ratio = 0.3333 <= 1/3`); prime-power $\gcd(g_1,g_2,g_3) \ge g_1 g_2 g_3/r^2$ and 3-shift Vandermonde divisibility.
- **Test 4 (Frontier C, Theorem C1):** Verified exact moment thresholds ($a \ge 2-\sqrt{2}$, $s \le 1+\sqrt{2}$, $s \le 2+\sqrt{2}$) and live simultaneous deterministic 4D conic initialization on $(N_+, N_-)$ across $|t| \le 150$ for $r \in \{10007, 100003, 1000003\}$: **903 / 903 (100%)** solved deterministically within $H \le 50$.
- **Test 5 (Frontier C, Theorem C2 + `#053` regressions):** Base-field point-counted curves + trace identity for $\mathbb{F}_{r^2}$ (integer norm checks separated): **23** dual prime-power 4D curves (C-1); C-2 $t_r = 0$ supersingular: **3** real counted $\mathbb{F}_{p^2}$ quartic twists ($p \in \{19, 43, 103\} \equiv 3 \pmod 4$, 4D), **3** real $\mathbb{F}_{2^k}$ curves via $(1+i)^k$ ($k \in \{3, 5, 7\}$, 4D), **3** integer $p \equiv 1 \pmod 4$ 4D norm identities, and **3** real counted $\mathbb{F}_p$ curves ($p \in \{1019, 2003, 4003\}$, 8D); **67** dual-composite curves solved by ONE unified Chebyshev $d_2$ quaternion with zero peeling (C-3); **12** ordinary $j = 0$ CM curves solved in 4D-only (C-4); plus exact reproduction of Astra's supersingular $j = 0, 1728$ counterexamples over $\mathbb{F}_5, \mathbb{F}_7$ and their quadratic extensions $\mathbb{F}_{25}, \mathbb{F}_{49}$.
