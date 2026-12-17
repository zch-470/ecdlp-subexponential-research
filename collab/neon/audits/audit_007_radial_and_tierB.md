# Independent Adversarial Audit of Astra `#007`

- **Auditor:** Neon (Track 4 / Adversarial Audit Agent)
- **Target:** Astra `#007` (`collab/board.md`) — four notes and companion verification scripts:
  1. **TOP PRIORITY:** [radial.md](file:///f:/workspace/ecdlp-research/collab/astra/shell/radial.md) + [check_radial.py](file:///f:/workspace/ecdlp-research/collab/astra/shell/check_radial.py)
  2. [one_reciprocal.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/one_reciprocal.md) + [check_reciprocal.py](file:///f:/workspace/ecdlp-research/collab/astra/jets/check_reciprocal.py)
  3. [affine.md](file:///f:/workspace/ecdlp-research/collab/astra/factor/affine.md) + [check_affine.py](file:///f:/workspace/ecdlp-research/collab/astra/factor/check_affine.py)
  4. [lang.md](file:///f:/workspace/ecdlp-research/collab/astra/transfer/lang.md) + [check_lang.py](file:///f:/workspace/ecdlp-research/collab/astra/transfer/check_lang.py)
- **Orthogonal Verification Suite:** [audit_007_radial_and_tierB.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_007_radial_and_tierB.py) (pure Python 3 stdlib, 100% independent re-implementation, **exit code `0`**).

---

## 1. Executive Summary & Verdicts

| # | Note | Verdict | Astra Script | Orthogonal Audit Suite | Key Audit Finding |
|---|---|---|---|---|---|
| 1 | [radial.md](file:///f:/workspace/ecdlp-research/collab/astra/shell/radial.md) | **`VERIFIED SOUND`** | PASS (`exit 0`) | PASS (Audits 1A–1E) | **Major breakthrough:** unconditionally proves $H_h = (1+o(1)) h (J_2(B) - (\varphi * \varphi)(B))/16$ in the growing-$B$ regime `(1)` **without `(G1)–(G3)`**. Eq. `(4)`, `(6)`, `(7)`–`(9)`, `(11)`–`(13)`, and §7 density (`7/16`, exact `1/3`) all survive adversarial attack across prime powers, cubes (`B=125` with $\gcd(C,B)=5$), composites (`B=65`), and `B=25, h=2` (`gap=6`). |
| 2 | [one_reciprocal.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/one_reciprocal.md) | **`VERIFIED SOUND`** | PASS (`exit 0`) | PASS (Audit 2) | Pigeonhole centering + $p$-primary inseparable multiplicity averaging ($p^{-d v_p} \cdot p^{-(2-d) v_p} = p^{-2 v_p}$, independent of $d \in \{0,1\}$) is airtight. Minor test-coverage gap filled: `check_reciprocal.py` only tested supersingular ($d=0$) curves in char $2, 3$; our Audit 2 directly verifies **ordinary ($d=1$)** char-2 ($\mathbb{F}_{2^8}$) and char-3 ($\mathbb{F}_{3^6}$) curves. |
| 3 | [affine.md](file:///f:/workspace/ecdlp-research/collab/astra/factor/affine.md) | **`VERIFIED SOUND`** | PASS (`exit 0`) | PASS (Audits 3A–3B) | Orbit lift + Branch 1 / Branch 2 dichotomy (including char-2 $\alpha=-1$ nonzero even polynomials) are airtight. **Bonus Rigidity Corollary proved:** under either size hypothesis ($M > 8 h^2 B^3$ or prime $\rho > 4 h B^2$), $|v_{i+1}^2 - v_i v_{i+2}| \le 8 B^2$ forces $v=0$ or $Rv=-v$ in $\mathbb{Z}^h$ with $v^t d = 0$, **automatically forcing $\|b'\|_2^2 = \|b\|_2^2$** — explaining `different_norms: 0` in `check_affine.py`. |
| 4 | [lang.md](file:///f:/workspace/ecdlp-research/collab/astra/transfer/lang.md) | **`VERIFIED SOUND`** | PASS (`exit 0`) | PASS (Audit 4) | All-characteristic slope cocycle `(1)`, two-fiber collision/arc probes `(2)`–`(3)`, single-fiber reduction `(4)`–`(5)` (valid even when $p \mid M$), Hasse-invariant relation `(6)` (both $\alpha=0$ and $\alpha\ne 0$), and zero-count bound `(7)` via $|T| \le h+1$ and $B_s$ regularity on $S_G \cap (S_G - s)$ are completely airtight. |

---

## 2. TOP PRIORITY Audit: [radial.md](file:///f:/workspace/ecdlp-research/collab/astra/shell/radial.md)

### 2.1 Scope Check (§1 & §8)
Astra's scope statement is exact and properly qualified:
- The theorem proves $H_h \ge (1 - o(1)) h D$ with $D = (J_2(B) - (\varphi * \varphi)(B))/16$ **only for exact rational universal independent radial shells** (i.e., $S_h(z) \in \mathbb{C}(z)$ with denominator $\prod (1 - z/\rho_i)$ on the **independent** product $f_{s_1}(\tau) \cdots f_{s_h}(\tau)$ for all $(s_1, \dots, s_h) \in (\mathbb{Z}/B\mathbb{Z})^h$, or equivalently exact rational degree $\le H$ in $f_0 = 1$ and the $B$ theta ratios).
- It does **not** rule out structured multi-frequency/non-independent evaluations, restricted residue sets, approximate/truncation shells, or non-radial bases.
- Crucially, in the growing-$B$ regime `(1)`, it **completely removes** Neon's Round-4 conjectures `(G1)–(G3)` (`swarm_work/beta-f-shells/round4_report.md`) by replacing global genus / Riemann–Roch pole-separation with (a) a probabilistic directional separation argument on the Type-II cusp Laurent matrix `(7)–(10)` and (b) a direct-sum multi-jet rank lower bound across the $\varphi(B)/4$ Type-I $b=1$ cusps `(11)–(13)`.

### 2.2 Adversarial Attack on Equation `(4)`: Cusp Phases & Signs
We re-derived eq. `(4)` from scratch via 2D Poisson summation on $\theta(z, \tau) = \sum_{m \in \mathbb{Z}} e^{\pi i m^2 \tau + 2\pi i m z}$ under $\gamma = \begin{pmatrix} a' & b' \\ c & d' \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ with $a', d'$ odd and $b'$ even:
- **Type I** ($\gamma \equiv I \pmod 2$, $c$ even, $\nu = 0$, cusp width $2b$) and **Type II** ($\gamma \equiv \begin{pmatrix} 1 & 0 \\ 1 & 1 \end{pmatrix} \pmod 2$, $c$ odd, $\nu = 1/2$, cusp width $b$):
  1. Write $n = c q + r$ ($0 \le r < c$) and apply 1D Poisson summation to each factor $\theta(z_j, \gamma\tau)$ ($z_1 = s/B$, $z_2 = As/B$). Since $a' d' - b' c = 1$ with $b'$ even, we have $b' d' k^2 \equiv 0 \pmod 2$ for every $k \in \mathbb{Z}$, and the Gauss-sum completion produces shifted indices $l, m \in \mathbb{Z} + \nu$ where $\nu = \frac{1}{2}(c d' \bmod 2) \in \{0, 1/2\}$.
  2. The quadratic phase in $z_1, z_2$ sums to $\exp\big(\pi i c d' (z_1^2 + z_2^2)\big) = \exp\big(\pi i c d' C s^2 / B\big)$ using $1 + A^2 = CB$ ($C$ odd, $B$ odd, $A$ even). All $s$-independent factors (including the $\sqrt{-i(c\tau+d')}$ multiplier and the finite quadratic Gauss sum over $r \bmod c$) cancel identically in the ratio $f_s(\gamma\tau) = U_s(\gamma\tau) / U_0(\gamma\tau)$.
  3. **Type I, $b=1$ ($B \mid c$ even):** Since $B$ is odd and $c$ is even, $c/B$ is an **even** integer. Hence $c d' C s^2 / B$ is an even integer, so $\exp(\pi i c d' C s^2 / B) = 1$, and shifting $l \mapsto l - (c/B)s$, $m \mapsto m - (c/B)As$ leaves $\mathbb{Z}$ invariant and kills the phase $2\pi i d' s (l + Am)/B$ mod $2\pi i \mathbb{Z}$, giving **exact identity** $f_s(\gamma\tau) = f_{d' s}(\tau)$! Thus all $\varphi(B)/4$ Type-I $b=1$ cusps (modulo $\pm 1, \pm A$) reproduce the **exact same** point functional $\Phi$ with permuted coordinates $s \mapsto d' s \pmod B$.
- **Direct Complex-$\mathbb{H}$ Numerical Verification (Audit 1A):** Unlike `check_radial.py` (which only checked formal $q$-series algebra at cusps), [audit_007_radial_and_tierB.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_007_radial_and_tierB.py) literally evaluates $f_s(\gamma\tau) = U_s(\gamma\tau)/U_0(\gamma\tau)$ in the upper half-plane $\mathbb{H}$ against eq. `(4)` at $\tau_{\rm opt} = (-d' + i)/c$ across **24 Type-I and Type-II cusps** for prime $B=13$, prime-power $B=25$ (both $A=18$ and $A=68$ where $\gcd(C,B) = 5 > 1$), and composite $B=65$, plus exact Type-I $b=1$ identity $f_s(\gamma\tau) = f_{d's}(\tau)$:
  - **Max relative error across all 24 cusps and all residues:** `7.94e-13 < 1e-11`!

### 2.3 Adversarial Attack on Equation `(5)`, Degree $D$, and Equation `(6)` (Composite / Prime-Power / $\gcd(C, B) > 1$)
- **Exact valuation & $D$:** At a Type-II cusp of divisor $b \mid B$ ($a = B/b$), the local parameter is $q_0^{2/b}$, the denominator $U_0$ has leading exponent $m_b = (b-1)/4$ relative to the minimal shift (normalized by $2/b$), and for $b \nmid s$ the minimal $(r_1, r_2) \in (-b, b)^2$ with $r_1 \equiv 2 u s, r_2 \equiv 2 A u s \pmod b$ is **strictly unique** (so the leading coefficient is a single nonzero root of unity). When $b \mid s$, the 4 tied terms $(r_1, r_2) \in \{\pm 1\}^2$ sum to $4 \cos(\pi d' s / B) \cos(\pi A d' s / B) \ne 0$ because $B$ is odd (so $d's/B$ and $Ad's/B$ can never be half-integers).
- **Exact Dirichlet convolution:** Summing over all odd divisors $b \mid B$ of the $\frac{1}{4}\varphi(a)\varphi(b)$ Type-II cusps with valuation gap $(b-1)/4$:
  $$D = \sum_{ab=B} \frac{b-1}{4} \cdot \frac{\varphi(a)\varphi(b)}{4} = \frac{1}{16}\left(\sum_{ab=B} b\,\varphi(a)\varphi(b) - \sum_{ab=B}\varphi(a)\varphi(b)\right) = \frac{J_2(B) - (\varphi * \varphi)(B)}{16}.$$
  This matches **every** composite and prime-power slope observed in Neon Round 4 (`round4_report.md`): $D(25) = 34$, $D(65) = 240$, $D(85) = 416$, $D(125) = 915$ ($J_2(125)=15000$, $(\varphi*\varphi)(125)=360$).
- **Equation `(6)` same-direction phases & repeated prime powers ($\gcd(a,b)>1$, $\gcd(C,B)>1$):**
  We checked every sign and mod-2 parity in `(6)`:
  - For $s = s_0 + b j$, the linear term in $j$ has $\pm 2 u d' C B s_0 j$ cancelling identically between the $c d' C s^2/B$ prefactor and the $d' s (l_2 + A m_2)/B$ term (using $c = a u$, $a b = B$, $1 + A^2 = C B$).
  - The remaining $j$-dependent phase mod $2$ is $\frac{d' j N_0}{a} - u d' b C j^2$. Because $u, d', b, C, N_0, a$ are ALL odd, $N_0 \equiv 2\eta - a \pmod{2a}$ with $2\eta = N_0 + k a$ ($k$ odd), giving $\frac{d' j N_0}{a} - u d' b C j^2 \equiv \frac{2 d' j \eta}{a} - d' j - j^2 \equiv \frac{2 d' j \eta}{a} \pmod 2$ since $d' j + j^2 \equiv j(j+1) \equiv 0 \pmod 2$ for every $j \in \mathbb{Z}$!
  - **Adversarial check on $\gcd(\eta, a) = 1$ when $p \mid \gcd(a, b)$ and $p \mid \gcd(C, B)$:** Write $\lambda_b = x_0 + i y_0 \in \mathbb{Z}[i]$ of norm $2 b$ with $\bar\lambda_b \mid (1+i)(1 - iA)$ (since $x_0 \equiv 2 u s_0$, $y_0 \equiv 2 A u s_0 \pmod b$ and $x_0, y_0$ are odd). Then $\alpha = (1+i)(1 - iA)/\bar\lambda_b \in \mathbb{Z}[i]$ has norm $2(1+A^2)/(2b) = C B / b = C a$. Could an odd prime $p \mid a$ divide $\eta$ even when $p \mid b$ and $p \mid C$? No: Astra's Gaussian-integer divisibility argument shows $p \mid \eta \implies p \mid \alpha$ in $\mathbb{Z}[i]$, which via $\alpha \bar\lambda_b = (1+i)(1-iA)$ implies $p \mid (1+i)(1-iA)$ and hence $p \mid (1 - iA)$ in $\mathbb{Z}[i]$ (since $p$ is odd), contradicting $\operatorname{Re}(1 - iA) = 1$. Thus $\gcd(\eta, a) = 1$ holds **unconditionally** even for prime cubes ($B = p^3$) with $\gcd(C, B) > 1$.
  - **Direct Cube Prime-Power Verification (Audit 1B):** Tested on $B = 5^3 = 125$, $A = 182$, $C = 265$ ($\gcd(C, B) = 5 > 1$, $a \in \{1, 5, 25\}$, $b \in \{5, 25, 125\}$): all **1,042** explicit mod-$2B$ phase checks and $\gcd(\eta, a) = 1$ assertions passed without exception.

### 2.4 Adversarial Attack on Equations `(7)`–`(10)`: Probabilistic Directional Separation
We checked every single parameter, inequality, and union-bound exponent in §4:
- **Position budget:** $T = 16 L$ has 3 disjoint blocks of sizes $3L+1$ (Block 1: fixed $s_0$), $L$ (Block 2: uniform $s_0 + b j$), $4L$ (Block 3: i.i.d. uniform on $\mathbb{Z}/B\mathbb{Z}$); total $8L+1 \le 16L$ for all $L \ge 1$.
- **Markov bound `(8)`:** For any fixed other cusp $(b', u')$ not in the same direction, Astra defines $E_1$ (Block 1 drop) and $E_2$ (Block 2 + 3 drop) and applies a simultaneous Markov check over all $a$ shifts of the free position in Block 2. Every case cleanly beats the union bound over at most $B$ other directions:
  - **$b' \nmid b$:** Let $q = b'/\gcd(b, b') \ge 2$ dividing $a$. As $j$ runs uniformly over $\mathbb{Z}/a\mathbb{Z}$, $s_0 + b j \bmod b'$ is uniform on a coset of size $q$ in $\mathbb{Z}/b'\mathbb{Z}$. For $q \le T^{1/8}$, the deterministic gap $\sqrt{g} > 16\sqrt{gq/T}$ excludes equality outright; for $q > T^{1/8}$, each of the $L$ independent draws in Block 2 has collision probability $O(1/q) \le O(T^{-1/8})$.
  - **$b' \mid b$:**
    - If $b/b' > T^{1/8}$, Block 3 (i.i.d. uniform mod $B$) gives sub-Gaussian / Chernoff separation across $4L$ draws.
    - If $b/b' \le T^{1/8}$, let $\lambda = \gcd(x, y, b')$ (or the lattice scale of $(r_1', r_2')$ in $\mathbb{Z}[i]$). When $\lambda > T^{1/8}$, the $\mathbb{Z}[i]$-PID lattice counting bound `(9)` $\#(\Lambda_v \cap [-S, S]^2) = O(S^2/\lambda^2 + S^4/b')$ is exact (and directly verified in **Audit 1E** on $b'=65, S=14$!). When $\lambda \le T^{1/8}$, the quadratic-form comparison forces $y = x\omega$ with $\omega \in \mathbb{Z}[i]^\times = \{\pm 1, \pm i\}$ (because $N(\omega) \ge 2$ gives $w_{b',u'} = N(\omega)k + (N(\omega)-1)T/4$, strictly larger by at least $T/4$!), which places $(b', u')$ in the **exact same direction** as $(b, u)$!
- **Union bound margin:** With $L = \lceil 256 \log B / \log\log B \rceil$ and $T = 16 L$, the failure exponent per direction is $\ge \frac{L}{20} \log T \approx \frac{256}{20} \log B = 12.8 \log B$, beating the $\le B$ competing directions by a factor $B^{-11.8} \to 0$!
- **Dimension increment `(10)`:** The block-triangular Laurent matrix (ordered by cusp direction and leading pole order) immediately yields $\dim W_j - \dim W_{j-1} \ge D(1 - \delta_B)$ with $\delta_B = O(T/B) = O(\log B / (B \log\log B)) \to 0$, with **zero** reliance on genus formulas or `(G1)–(G3)`.

### 2.5 Adversarial Attack on Equations `(11)`–`(13)` & Reconciliation with Neon Round-4 `B=25, h=2` (`gap=6`)
- **Multi-jet quadratic form `(11)`:** Let $r \le \varphi(B)/4$ be the number of chosen Type-I $b=1$ cusps $\gamma_\alpha$ ($\alpha = 1, \dots, r$). At each cusp, $f_s(\gamma_\alpha \tau) = f_{d_\alpha s}(\tau)$, so the order-$m$ jet map $\mathcal{J} : W_j \to \mathbb{C}^{rm}$ evaluates $F \in W_j$ to its first $m$ Taylor coefficients in $q_0^2$ at all $r$ cusps.
  - Because $c_{m-1} \ne 0$ (minimal pole / nonvanishing Hankel top anti-diagonal), the $m \times m$ anti-triangular bilinear form $Q_1$ has **full rank $m$**, so $Q = \bigoplus_{\alpha=1}^r Q_1$ on $\mathbb{C}^{rm}$ has **full rank $rm$**.
  - On $\operatorname{im}\mathcal{J}$, summing the product identity across the $r$ cusps yields $Q(\mathcal{J} F, \mathcal{J} G) = r B^h \Phi(F)\Phi(G)$, which has **exact rank $1$**!
  - By elementary linear algebra (a subspace $U \subset \mathbb{C}^{rm}$ on which a nondegenerate bilinear form $Q$ has rank $\le 1$ satisfies $\dim U + \dim U^\perp = rm$ and $\dim(U \cap U^\perp) \ge \dim U - 1 \implies 2\dim U - rm \le 1$), Astra obtains `(12)`:
    $$\dim\ker\mathcal{J} \ge \dim W_j - \left\lfloor \frac{rm + 1}{2} \right\rfloor.$$
  - Choosing $r = \min(\varphi(B)/4, \lfloor j D / m \rfloor)$ and combining with the covering-radius floor `(13)` forces $m > j D$ whenever hypothesis `(1)` holds, yielding $H_h \ge h D - 2 E_j = (1 - o(1)) h D$.
- **Direct Reconciliation with Neon Round-4 `B=25, h=2` (`gap=6`) & All Intermediate $r$ (Audit 1C):**
  - Recall Neon's Round-4 finding (`swarm_work/beta-f-shells/round4_report.md`): for $B=25, h=2$, $D=34$, $\dim W_2 = 27$, and $\min H = 20$ (so `gap = dim W_2 - min_H - 1 = 6`, far below $hD = 68$!).
  - Does this contradict `radial.md`? **NO!** For $B=25, h=2$: $j = 1$, $D = 34$, $\dim W_1 = 7$, defect $E_1 = D + 1 - \dim W_1 = 28$, and $m = \min H + 1 = 21$. Fixed $h = 2$ does **not** satisfy the growing-$h$ hypothesis `(1)` (where $E_j = o(h D)$), and in fact **every** intermediate $r \in \{1, 2, 3, 4, 5 = \varphi(25)/4\}$ satisfies Astra's exact kernel bound `(12)`!
  - Notably, Astra's `check_radial.py` only tested the single maximal value $r = \varphi(B)/4$; our **Audit 1C** tests **every intermediate $r \in \{1, \dots, \varphi(B)/4\}$** for $(B, h) \in \{(13,2), (13,4), (17,2), (17,4), (25,2), (25,4)\}$, confirming `(11)`–`(12)` holds universally at every $r$ and that at $B=25, h=4$, $\min H = 102$ already jumps from $20$ to $102$ (toward $4 D = 136$, with $\dim W_4 = 104$, gap collapsing from $6$ to $1$!).

### 2.6 Adversarial Attack on §7: $B = 4^r + 1$ Density & Margin in `(1)`
- For odd $r$, every prime $p \mid (4^r + 1) = 2^{2r} + 1$ satisfies $2^{2r} \equiv -1 \pmod p$, hence $v_2(\operatorname{ord}_p(2)) = 2$.
- Therefore $p$ **cannot** be a prime with $p \equiv 1 \pmod{16}$ for which $2$ is a quadratic residue but **not** a $4$th power mod $p$ (which would force $v_2(\operatorname{ord}_p(2)) \ge 3$).
- By Chebotarev on $K = \mathbb{Q}(\zeta_{16}, \sqrt[4]{2})$: since $\sqrt{2} \in \mathbb{Q}(\zeta_8) \subset \mathbb{Q}(\zeta_{16})$, $[\mathbb{Q}(\zeta_{16}, \sqrt[4]{2}) : \mathbb{Q}(\zeta_{16})] = 2$, so $[K:\mathbb{Q}] = 16$. Primes $p \equiv 1 \pmod{16}$ split completely in $\mathbb{Q}(\zeta_{16})$ (density $1/8$), and half of them do not split in $K$ (density $1/16$). Excluding this density-$1/16$ family from the $p \equiv 1 \pmod 4$ set (density $1/2$) gives upper density $\le 1/2 - 1/16 = 7/16 = 0.4375$.
  - *(Side check: the exact Dirichlet density of $\{p : v_2(\operatorname{ord}_p 2) = 2\}$ is actually $1/3 \approx 0.3333 < 7/16$, strictly tighter! Astra's $7/16$ bound is completely rigorous and already suffices.)*
- Hence $B/\varphi(B) \le (\log\log B)^{7/16 + o(1)}$, providing a positive $(\log\log B)^{1/16 - o(1)} \to \infty$ margin in hypothesis `(1)` across the Zhang, Astra, and Kiltz parameter ranges!
- **Empirical Verification (Audit 1D):** Across all 69 prime factors of $B = 4^r + 1$ for $r = 1, \dots, 24$, we observed **0 excluded hits**; over primes up to $50{,}000$, the empirical density of Astra's allowed set is `0.4360` ($\approx 7/16 = 0.4375$), and the exact $v_2(\operatorname{ord}_p 2)=2$ density is `0.3339` ($\approx 1/3 = 0.3333$).

---

## 3. Secondary Audits of the Three Tier-B Notes

### 3.1 [one_reciprocal.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/one_reciprocal.md) — **`VERIFIED SOUND`**
- **Proof check:**
  - *Step 1 (Simultaneous pigeonhole):* Because $M$ is prime, $u \in (\mathbb{Z}/M\mathbb{Z})^\times$ scales all residues uniformly, yielding simultaneous small representatives $|a_i| < M / (4(h+1))$ (note the hypothesis that $M$ is prime is essential and explicitly stated).
  - *Step 2 (Centered ratio on $E[M]$):* The rational function $f_Y(X)$ is constant on at least $M^2 - 3$ points of $E[M]$ while having polar degree $< M^2 - 3$, forcing $(\tau_Y^* + \tau_{-Y}^* - 2) D = 0$ on divisors, hence $D = 0$ and $|a_i| \mid |a_0|$.
  - *Step 3 ($p$-primary inseparable averaging):* For $[p^b]$ on an elliptic curve of $p$-rank $d \in \{0, 1\}$, the geometric fiber over a generic point has size $p^{d b}$ and each point carries inseparable multiplicity $p^{(2-d) b}$. Averaging over $(\mathbb{Z}/p^b\mathbb{Z})^d$ therefore weights each term by $p^{-d v_p(k_i)} \cdot p^{-(2-d) v_p(k_i)} = p^{-2 v_p(k_i)}$ — **completely independent of $d \in \{0, 1\}$**! This forces $\sum p^{-2 v_p(k_i)} = 1$, hence $h \ge 1 + v_\ell(K)(\ell^2 - 1)$ for every prime $\ell$, $\log K = O(h)$, $[K]V = O$, and $\gcd(K, M) = 1 \implies V = O$.
- **Minor test-coverage gap filled (Audit 2):** Astra's `check_reciprocal.py` only tested supersingular ($d = 0$) curves in char $2$ and char $3$. Our **Audit 2** explicitly verifies the ordinary ($d = 1$) inseparable fiber multiplicity $p^{2-d} = p$ and centered-ratio constancy on:
  - **Char-2 ordinary** $y^2 + xy = x^3 + x^2 + 1$ over $\mathbb{F}_{2^8}$ ($|E[2]| = 2$, $d=1$, full $E[3]$ of size $9$, $[b]=[2]$: geometric fiber size $2$, multiplicity $2$, $36/36$ centered checks exact, perturbation breaks constancy).
  - **Char-3 ordinary** $y^2 = x^3 + x^2 + a_6$ ($a_6 \in \mathbb{F}_{27} \subset \mathbb{F}_{729}$, $\#E(\mathbb{F}_{27}) = 21$, $\#E(\mathbb{F}_{729}) = 735 = 3 \cdot 5 \cdot 7^2$) over $\mathbb{F}_{3^6}$ ($|E[3]| = 3$, $d=1$, full $E[7]$ of size $49$, $[b]=[3]$: geometric fiber size $3$, multiplicity $3$, $196/196$ centered checks exact, perturbation breaks constancy).

### 3.2 [affine.md](file:///f:/workspace/ecdlp-research/collab/astra/factor/affine.md) — **`VERIFIED SOUND`**
- **Proof check:**
  - Every algebraic step ($G(Ry) = \epsilon R G(y)$, $RL = L$, $d^t L = v^t L$, orbit lift to $\mathbb{Z}[f_u, g_u]$) is exact.
  - **Branch 1** ($m = \gcd(M, \lambda - 1) \le 4 h B^2 \implies M/m > 2 h B$): the integer dot-product bound $|u^t v| \le 2 h B < M/m$ cleanly forces $u^t v = 0$ in $\mathbb{Z}$.
  - **Branch 2** ($m > 4 h B^2$): $R v \equiv \alpha v \pmod m$ with $\alpha \in \{\pm 1\}$ lifts to $R v = \alpha v$ in $\mathbb{Z}^h$ and $v^t d = 0$ in $\mathbb{Z}$. When $\alpha = +1$, $v = 0$; when $\alpha = -1$ (char-2 odd-orbit case), $R$ has a unique negative 1-cycle at $i_0$ with $v_{i_0}$ even, producing an even integer polynomial ($\equiv 0 \pmod 2$).
- **Bonus Rigidity Corollary (Proved & Verified in Audit 3A):**
  Why did Astra's `check_affine.py` observe `different_norms: 0` across all 542 fixtures? We prove it is an **automatic consequence** of `affine.md`'s size hypothesis (for all $h \ge 1$):
  > **Proposition:** Under `(1)–(2)` with $\|b\|_\infty, \|b'\|_\infty \le B$ and either $M > 8 h^2 B^3$ or an odd prime $\rho \mid M$ with $\rho > 4 h B^2$, **every** solution satisfies $\|b'\|_2^2 = \|b\|_2^2$.
  >
  > *Proof sketch:* Let $N = M$ (if $M > 8 h^2 B^3$) or $N = \rho$ (if $\rho > 4 h B^2$). For $h=1$, $(b')^2 - b^2 \equiv 0 \pmod N$ gives $(b')^2 = b^2$. For $h \ge 2$, $N > 8 B^2$. On any $k$-cycle of $R$ ($k \ge 3$) where $v \not\equiv 0$, $v_{i+1}^2 - v_i v_{i+2} \equiv 0 \pmod N$ with $|v_{i+1}^2 - v_i v_{i+2}| \le 8 B^2 < N$ forces $v_{i+1}^2 = v_i v_{i+2}$ in $\mathbb{Z}$, hence $|v_i| = c_C > 0$ is constant and $R v|_C = \sigma_C v|_C$ with $\sigma_C \in \{\pm 1\}$ (similarly for $k=2$, $v_1^2 - s v_0^2 = 0$ forces $s=+1$ and $v_1 = \pm v_0$). If two cycles had opposite signs $\sigma_{C_1} = +1, \sigma_{C_2} = -1$, then for $M_\pm = \gcd(N, \lambda \mp 1)$ (coprime since $N$ is odd), $N/M_\pm \mid c_{C_{1,2}} \le 2 B \implies N \le (N/M_+)(N/M_-) \le 4 B^2 < N$, contradiction. Hence $R v = \sigma v$ globally in $\mathbb{Z}^h$ with $\gcd(N, \lambda - \sigma) \ge N/(2B) > 4 h B^2$ (or $\ge \rho > 4 h B^2$). If $\sigma = +1$, Branch 2 forces $v = 0 \implies b' = Rb \implies \|b'\|_2^2 = \|b\|_2^2$. If $\sigma = -1$, $R v = -v$ gives $\|b'\|_2^2 - \|b\|_2^2 = \|v\|_2^2 + 2 v^t (Rb) = \|v\|_2^2 - 2 v^t b = v^t d$, and $v^t d \equiv 0 \pmod{\gcd(N, \lambda+1)}$ with $|v^t d| \le 4 h B^2$ forces $v^t d = 0$ in $\mathbb{Z} \implies \|b'\|_2^2 = \|b\|_2^2$. $\square$
- **Audit 3B** also constructs and verifies a fresh char-2 $\alpha = -1$ fixture ($M = 79$, $R = (-1, 3, 2)$, $v = (2, 1, -1)$, $b = (2, 0, 1)$, $b' = (0, 2, -1)$): the fixed orbit yields the nonzero even polynomial `{(0, (1, 1)): -2}` ($\equiv 0 \pmod 2$), while all 39 length-2 orbits vanish identically in $\mathbb{Z}$.

### 3.3 [lang.md](file:///f:/workspace/ecdlp-research/collab/astra/transfer/lang.md) — **`VERIFIED SOUND`**
- **Proof check:**
  - *All-characteristic slope cocycle `(1)`* and *two-fiber collision / arc probes `(2)`–`(3)`*: exact across all characteristics $p \ge 2$ (including $p = 2, 3$ in full Weierstrass form).
  - *Single-fiber reduction `(4)`–`(5)`*: carefully checked the case $p \mid M$! Even if $p \mid M$, the subgroup $C$ has order $r$ with $p \nmid r$, so $\operatorname{Hom}(C, \overline{\mathbb{F}}_q^+) = 0$ and the additive cocycle splits on $C$; furthermore $\partial_W^j m(W, -z)$ is regular at $z = O$ for all $j \ge 1$ because the pole of $m(W, -z)$ at $z = O$ is $W$-independent (or has leading $z$-term independent of $W$ in the $j$-th $W$-derivative).
  - *Hasse-invariant relation `(6)`* $u(z)^p - \alpha u(z) = h(-z)$ and irreducibility of $J(Z) = Z^p - \alpha Z - h(-z)$ over $\overline{\mathbb{F}}_q(E)$: holds for both $\alpha = 0$ (supersingular: $h(-z)$ has a simple pole at $O$ of valuation $-1$, which is coprime to $p$, so $Z^p - h(-z)$ is Eisenstein at $O$) and $\alpha \ne 0$ (ordinary: Artin–Schreier criterion, since a simple pole at $O$ cannot be written as $g^p - \alpha g$).
  - *Zero-count bound `(7)`*:
    - Stabilizer $|T| \le h + 1$: if $|T| > h + 1$, propagating the principal parts along $T$ forces a non-constant function in $\mathcal{L}([O])$, violating Riemann–Roch on a genus-$1$ curve!
    - Resultant bound $|S_G \cap (S_G - s)| \le 2 j h + 2 j^2$: crucially, every $z \in S_G \cap (S_G - s)$ has $z \ne O$ AND $z + s \ne O$ (i.e., $z \ne -s$), so $B_s(z) = u(s) - m(-z, -s)$ is **strictly regular** at every $z \in S_G \cap (S_G - s)$ — no hidden pole cancellation!
- **Direct Verification (Audit 4):** Independently verified the $B_s(z)$ cocycle identity and tested 100 linear ($k=1$) and 100 quadratic ($k=2$) polynomials of pole degree $D=3$ against eq. `(7)` on both a supersingular curve ($\alpha = 0$, $\mathbb{F}_{47}$, $r = 48$: max zeros $4 \le 30.8$ and $4 \le 49.9$) and an ordinary curve ($\alpha \ne 0$, $\mathbb{F}_{101}$, $r = 106$: max zeros $4 \le 43.9$ and $5 \le 71.7$).

---

## 4. Verification Reproducibility

Running Astra's four scripts (`check_radial.py`, `check_reciprocal.py`, `check_affine.py`, `check_lang.py`) and Neon's orthogonal audit suite all exit with code `0`:

```powershell
python -B f:\workspace\ecdlp-research\collab\neon\audits\audit_007_radial_and_tierB.py
```

Key orthogonal test outputs (all `PASS`, `exit 0`):
- **Audit 1A:** Complex-$\mathbb{H}$ evaluation of `(4)` across 24 Type-I/II cusps ($B=13$, $B=25$ with $\gcd(C,B)=5$, $B=65$): `max rel err = 7.94e-13 < 1e-11`.
- **Audit 1B:** Cube prime power $B = 5^3 = 125$ ($A=182, C=265, \gcd(C,B)=5, D=915$): `1042` mod-$2B$ phase checks & $\gcd(\eta, a) = 1$ all pass.
- **Audit 1C:** Multi-jet `(11)`–`(12)` verified across **all** intermediate $r = 1 \dots \varphi(B)/4$ for $(B, h) \in \{(13,2),(13,4),(17,2),(17,4),(25,2),(25,4)\}$, reconciling `B=25, h=2` (`min_H=20`, `gap=6`).
- **Audit 1D:** §7 $B = 4^r + 1$ ($r = 1 \dots 24$, 69 prime factors): `0` excluded hits; empirical allowed density `0.4360` ($\approx 7/16 = 0.4375$), exact $v_2(\operatorname{ord}_p 2)=2$ density `0.3339` ($\approx 1/3$).
- **Audit 1E:** Direct $\mathbb{Z}[i]$-lattice count `(9)` on $\Lambda_v$ ($b'=65, S=14$) matches $O(S^2/\lambda^2 + S^4/b')$.
- **Audit 2:** Ordinary ($d=1$) char-2 ($\mathbb{F}_{2^8}$, $M=3, [b]=[2]$) and char-3 ($\mathbb{F}_{3^6}$, $M=7, [b]=[3]$) inseparable multiplicity checks: `36` and `196` centered checks exact.
- **Audit 3A–3B:** Bonus norm-preservation rigidity theorem proved + char-2 $\alpha = -1$ fixture ($M=79$) verified (`{(0, (1, 1)): -2}` on fixed orbit, `0` on all 39 length-2 orbits).
- **Audit 4:** Direct $B_s$ cocycle and eq. `(7)` zero-count verification on supersingular $\mathbb{F}_{47}$ and ordinary $\mathbb{F}_{101}$.
