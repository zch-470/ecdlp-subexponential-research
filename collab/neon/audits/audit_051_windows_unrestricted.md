# Independent Adversarial Audit of Astra `#051` & `#054` (Frontier B1: Unrestricted 2D Real Quadratic Phases & Fixed-$d$ Near-Rational Chirps)

- **Auditor:** Neon
- **Audited Files (Read-Only):**
  1. [unrestricted.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/unrestricted.md) + [check_unrestricted.py](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/check_unrestricted.py) (`#051`)
  2. [hybrid.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/hybrid.md) + [check_hybrid.py](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/check_hybrid.py) (`#051`)
  3. [smooth_chirps.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/factor/smooth_chirps.md) + [check_chirps.py](file:///f:/workspace/ecdlp-research/collab/astra/round2/factor/check_chirps.py) (`#054`)
- **Orthogonal Adversarial Test Suite (pure Python 3 stdlib, exit code `0`):** [audit_051_windows_unrestricted.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_051_windows_unrestricted.py)

---

## 1. Executive Verdicts

| Note | Claim Audited | Astra Script Replay | Orthogonal Adversarial Tests | Verdict |
|---|---|---|---|---|
| **`unrestricted.md`** (`#051`) | Arbitrary 2D real quadratic phases, shifts, & PSD envelopes at $\|F - J\|_{\infty, \Omega} \le n^{-40}$ force $K \gg n^2 / \log^2(n + M)$ | `check_unrestricted.py` — **PASS (`exit 0`)** | Suites 1–3 (`audit_051_windows_unrestricted.py`) — **PASS (`exit 0`)** | **`VERIFIED SOUND`** *(2 minor expository notes only)* |
| **`hybrid.md`** (`#051`) | Fixed $d \ge 1$, near-rational chirps $|B_{ij} - p_{ij}/q_{ij}| \le n^C \sqrt{A_{ii} A_{jj}}$ ($q_{ij} \le n^C$), $M \le 2^{n^C}$, $\|F - J\|_\infty \le 2^{-n}$ force $K = \Omega_{C, d}((n / \log n)^d)$ | `check_hybrid.py` — **PASS (`exit 0`)** | Suite 4 (`audit_051_windows_unrestricted.py`) — **PASS (`exit 0`)** | **`VERIFIED SOUND`** *(zero gaps)* |
| **`smooth_chirps.md`** (`#054`) | Arbitrary 2D real quadratic phases, shifts, & PSD envelopes with $M \le L^{10^{-6}}$ and $\|F - J\|_{\infty, \Omega} \le n^{-40}$ force $K \gg n^2 / (\log n)^2$ | `check_chirps.py` — **PASS (`exit 0`)** | Suite 5 (`audit_051_windows_unrestricted.py`) — **PASS (`exit 0`)** | **`VERIFIED SOUND`** *(minor boundary typo: line 7 should state $L \ge 2$ instead of $L \ge 1$)* |

**Significance for Frontier B1:** Together, these three notes rigorously close the 2D discretization gap against our Front 3 Theorem 1 continuous $O(\log L)$ TV integral hull: even with **completely arbitrary irrational real quadratic phases, arbitrary shifts, and degenerate/sheared PSD envelopes**, ANY finite discretization with total variation $M \le L^{10^{-6}}$ (covering all polylog, quasipolynomial, and small-exponent exponential $M$) MUST use **$K = \Omega((\log L / \log\log L)^2)$** atoms!

---

## 2. Detailed Line-by-Line Audit of `unrestricted.md` (`VERIFIED SOUND`)

### 2.1 Quantifiers, Scale Parameters, & Zero Circularity (§§1–2)
- **Contradiction sequence:** For $L \ge 2$, $n = \lceil \log_2(2L) \rceil \ge 2$, $n^{-40} < 1$, so $K \ge 1$ automatically (since $F \equiv 0$ has error $1$). Therefore any sequence with $K \log^2(n + M) / n^2 \to 0$ necessarily has $n \to \infty$ (and $L \to \infty$), $\log P = o(n)$ ($P = n + M$), and $K \le n^2$.
- **Choice of $\Delta$:** Setting $\log \Delta = (n \log P / \sqrt{K})^{1/2}$ simultaneously achieves $\log P / \log \Delta = (K \log^2 P / n^2)^{1/4} \to 0$, $K(\log \Delta)^2 / n^2 = (K \log^2 P / n^2)^{1/2} \to 0$, and $\log \Delta = o(n)$. Thus $\Delta$ exceeds every fixed power $P^C$ while $\Delta = 2^{o(n)} \ll \sqrt{L}$, and $h, k \ge \sqrt{L}/n^{20} = 2^{n/2 - O(\log n)}$ crush every fixed power of $P$ and $\Delta$.
- **Uniqueness of usable approximations:** Since $R, S \ge \sqrt{L}$, every weight $D \in \{R^2, S^2, R S\}$ satisfies $D \ge L$. Any two distinct rationals $a_1 \neq a_2$ of denominator $\le \Delta$ satisfy $|a_1 - a_2| \ge \Delta^{-2} > 2\Delta / L$, independent of numerator height (and preserving the real integer part on both integer and half-integer grids).
- **Scale covering count:** Each atom matches $X$ on at most $O(\log \Delta)$ power-of-2 scales $R = U h$, and for each fixed $R$, matches $Y \vee Z$ on at most $O(\log \Delta)$ scales $S = V k$. Since $K(\log \Delta)^2 = o(n^2)$ while there are $\Theta(n^2)$ scale pairs, a pair $(R, S)$ satisfying (2) exists unconditionally.

### 2.2 Elementary Inverse Lemmas (§2.1) & First-Axis Inversion (§2.2)
- **Inverse Lemma 1:** Checked explicitly: from $|G| \ge H/D$ in $H$ consecutive integers ($H \gg D$), pigeonhole gives gap $1 \le d \le 2D$, nearest integer $a = \operatorname{round}(\rho d)$ preserves the **exact real integer part** of $\rho = a/d + \sigma$ with $|\sigma| \le 2 T / (d H_0)$. Grouping $l \bmod d$ yields $|G| \ll d H |\sigma| + d + H T / H_0 + T / (H_0 |\sigma|)$; the first three terms are $o(H/D)$ (since $d H |\sigma| \le 2 H T / H_0$), forcing $|\sigma| \ll D T / (H H_0)$ with exact cancellation of $d$.
- **Inverse Lemma 2:** Unimodal $w_l \in [0, 1]$ (satisfied by every 1D slice of a PSD Gaussian, including $A_{11} = 0$ and singular rank-1 $A$!) reduces via summation by parts to an unweighted subinterval Weyl sum $\ge H/(2 D_1)$; squaring and differencing yields $\ge H / (4 D_1^2)$ shifts $j$ with $\|\rho j\| \le 4 D_1^2 / H$, feeding directly into Inverse Lemma 1.
- **Explicit exponent audit (zero circularity):** Tracing exact powers of $P$ across §§2.2–4.2:
  - §2.2: $R \sqrt{A_{11}} < 4 U / \epsilon \le 4 P^{120}$; $\mathrm{den}(\alpha_0) \le 8 P^{200}$, $|\alpha - \alpha_0| R^2 = O(P^{440})$.
  - §4.2: $d_x = 2\,\mathrm{den}(\alpha_0) \le 16 P^{200}$; discrete TV of $\mathbf{e}((\alpha - \alpha_0)(hl+t)^2/2)$ on $t \in [h/4, 3h/4]$ is $\le 3\pi |\alpha - \alpha_0| R h = O(P^{440}/U) \le P^{440}$; eq. (6) holds with $T = O(P^{960})$ uniformly in $l$; $D = K(2V+1)/\epsilon^2 \le 3 P^{206}$; Inverse Lemma 1 gives $\mathrm{den}(\beta_0) \le 96 P^{406}$ and $|\beta - \beta_0| R S = O(P^{1170})$.
  - Every exponent is an explicit absolute constant $< 1200$, strictly dominated by $\Delta = P^{\omega(1)}$ and $h, k = 2^{n/2 - O(\log n)}$.

### 2.3 Single Retained Mode (§3 & §4.3), Degenerate $A$, & Positive Carathéodory Quadrature (§§4.4–5)
- **Half-integer periodicity & huge numerators:** For $d_* = 2\,\mathrm{den}(\alpha_0)\,\mathrm{den}(\beta_0)$ and arbitrary integer numerators $p_1, p_2 \in \mathbb{Z}$, shifting $x \mapsto x + d_*$ or $y \mapsto y + d_*$ changes $\alpha_0 x^2 / 2 + \beta_0 x y$ by $2 p_1 q_2 x + 2 p_1 q_1 q_2^2 + 2 p_2 q_1 y \in \mathbb{Z}$ and $2 p_2 q_1 x \in \mathbb{Z}$ on **both** $\mathbb{Z}$ and $\mathbb{Z} + 1/2$.
- **Single retained mode tie-case check:** In both §3 and §4.3, picking $j_*$ minimizing $\|\lambda + j/d_*\|$ ensures every discarded mode $j \neq j_*$ satisfies $\|\lambda + j/d_*\| \ge 1/(2 d_*)$ — **including** the exact half-gap tie case $\|\lambda + j_1/d_*\| = \|\lambda + j_2/d_*\| = 1/(2 d_*)$ (where every mode, including $j_*$, has distance $\ge 1/(2 d_*)$ and decays as $O(P^{O(1)}/h) = O(\epsilon)$).
- **Degenerate / singular $A$ & huge $\mu$:** Completing the square in §2.2 and §4.1 has nonnegative Schur complement for every $A \succeq 0$ (including rank-1 ridges and $A = 0$); freezing $x = 0$ (§3) and $y = 0$ (§4.3) anchors $\|A^{1/2}(z - \mu)\|$ at an active point $(x_*, y_*)$ inside $[-R, R] \times [-S, S]$, completely independent of $\|\mu\|$.
- **§4.4 $\mathcal{S}$-switching & §5 Carathéodory:** Switching from full uniform $s$-average to $\mathcal{S}$-average ($|I_s \setminus \mathcal{S}|/|I_s| \le \epsilon$, $|b| \le 1$) changes every entry by at most $2\epsilon$ (tight!). Carathéodory compresses $\mathcal{S}$ to $J_0 \le 1 + 2K(2V - 1) = O(n^6)$ nonnegative weights summing to $1$, preserving both the exact $\mathcal{S}$-averages of all surviving $X$-atoms and the $O(\epsilon)$ error bounds of all three classes without weight blowup. Total rank is $K U + K J_0 V^2 = O(n^{22} + n^{16}) = o(n^{24}) = o(U V)$, while operator-norm error is $\le U V (n^{-40} + O(M \epsilon)) = O(n^{-16} + P^{-75}) = o(1) < 1/4 \le \sigma_{\min}(T_U \otimes T_V)$.

**Minor expository notes (non-blocking):** (i) Explicitly noting $K \ge 1$ at the start of §2 makes $K\log^2(n+M) = o(n^2) \implies n \to \infty$ immediate; (ii) noting the exact half-gap tie $\|\lambda + j/d_*\| = 1/(2 d_*)$ in §§3, 4.3 makes the single-mode selection self-contained.

---

## 3. Detailed Line-by-Line Audit of `hybrid.md` (`VERIFIED SOUND`)

- **Fixed-$d$ parameters & shifted grid (§2.1):** For $K \le n^d$, $Q = n^C$, $P = n^{C+2}$, $U = n^{(d+2)(C+2)+4}$, $W = U^{d+4}$, $\eta = U^{-d-7}$, and $h_i \in [U^{d+4}, L/U]$, the union bound over $K(2U - 1)^d$ pairs is $O(2^d n^d \sqrt{P} / U^3 + 2^d n^d / U^4) = o(1)$, valid for every degenerate/sheared $A \succeq 0$ via nonnegative Schur complement.
- **$d$-dimensional periodicity & rank (§2.2):** On both $\mathbb{Z}^d$ and $(\mathbb{Z} + 1/2)^d$, $m_i = 2 \prod_{j=1}^d q_{ij} \le 2 Q^d$ shifts $x^t B_{\rm rat} x$ by an even integer regardless of numerator height. Because $|f_{\rm rat}| = 1$, multiplying the degree-$2P$ Taylor polynomial by $f_{\rm rat}$ preserves the exact pointwise error $\le e/(P+1)! < e^{-P}$ (verified for all $P \ge 6$; here $P \ge 8$) without any $m_i$ amplification factor! For fixed $a_{\neq i} \in \{0, \dots, U-1\}^{d-1}$, all columns lie in the $m_i(2P+1)$-dimensional span of $a_i \mapsto a_i^r \mathbf{e}(((B\mu + \xi)_i + m/m_i) h_i a_i)$ (including the Case A zero-slice indicator depending only on $x_{\neq i}$), yielding stacked rank $\le 2 Q^d (2P + 1) U^{d-1}$ (**verified tight** in Suite 4B: `100 <= 100 < 125` at $d = 3, U = 5$!).
- **Exponent headroom & edge cases (§2.3 & §1):**
  - Total rank $K \cdot 2 Q^d (2P + 1) U^{d-1} \le 6 n^{(C+1)d + C + 2} U^{d-1} < U^d$ has exponent margin $d + C + 6 \ge 8$.
  - Exponential TV budget: $U^d(2^{-n} + 2^{n^C} e^{-n^{C+2}}) = o(1) < 2^{-d} \le \sigma_{\min}(T_U^{\otimes d})$.
  - $A_{ii} = 0$ forces $A_{ij} = 0$ (by PSD-ness) and $\Delta B_{ij} = 0$ (by (1)), giving exact degree-0 Taylor error $0$ and zero covered scale tuples.
  - Line 34 inclusion $\|A^{-1/2} B A^{-1/2}\|_2 \le n^C \implies |B_{ij}| \le n^C \sqrt{A_{ii} A_{jj}}$ holds unconditionally by Cauchy–Schwarz even for condition number $10^8$ (verified in Suite 4D).

---

## 4. Detailed Line-by-Line Audit of `smooth_chirps.md` (`VERIFIED SOUND`)

We audited every constant, precision exponent, complex-disk bound, and quantifier to check whether any hidden dependence on $M \le L^{10^{-6}}$ enters $K \gg n^2 / (\log n)^2$:

- **§2 Coarse inversion exponents:**
  - Product $g(v) \cdot G(h l + t, y)$ is the product of two **log-concave** functions ($\frac{d^2}{dv^2}(n\log(1-v^2)) < 0$, $\frac{d^2}{dt^2}(-\pi A_{11} t^2) \le 0$), hence strictly log-concave and unimodal in $[0, 1]$ with $\mathrm{TV} \le 2$ (verified in Suite 5A).
  - Exact exponent check: $W_x \gg H_x / \sqrt{n} \implies$ unweighted Weyl subinterval $\ge H_x / P^{52}$, giving $\mathrm{den}(\alpha_0) \le 2 P^{110} \le P^{120}$, $|\alpha - \alpha_0| R^2 = O(P^{220} n^{124}) \le P^{344} \le P^{850}$, and $|\gamma - \gamma_0| S^2 = O(P^{220} n^{608}) \le P^{828} \le P^{850}$.
  - Cross-term $\beta$: $|S_{\rm good}| \ge \frac{\epsilon}{2} W_y \gg H_y / P^{53}$; summation by parts gives $\|d_x(\lambda + \beta y)\| \ll d_x^2 P^{903} n^{62} / R \le P^{1207} / R \le P^{1300} / R$; inversion gives $\mathrm{den}(\beta_0) \le 2 P^{174} \le E$ and $|\beta - \beta_0| R S = O(P^{1353} n^{304}) \le P^{1657} \le P^{3000} = E$. All exponents have wide headroom, and $2 E^3 \le 2 L^{0.018} \ll L$ guarantees rational uniqueness.
- **§3 Zero $M$-dependence in scale covering & center selection:**
  - Scale thresholds $X, Y_1, Z_1$ use **only fixed powers of $n$** ($[n^{-100}, n^{50}]$, $[n^{-100}, n^{124}]$, $[n^{-100}, n^{358}]$, $[n^{-100}, n^{116}]$) — completely independent of $M$ and $E$! Thus each atom covers only $O((\log n)^2)$ pairs $(R, S)$.
  - Random continuous center selection $(\xi, \eta) \in [h/3, 2h/3] \times [k/3, 2k/3]$ is applied ONLY to narrow envelopes ($O(n^{18} \cdot n^{-37.5}) = o(1)$) and the **single principal mode** per atom ($O(n^{18} \cdot n^{-30}) = o(1)$) — zero dependence on $d^2$ or $M$!
- **§4 Unequal smoothing widths & super-exponential Cauchy integration by parts:**
  - Complex-disk Gaussian bound: for $u = u_r + \mathrm{i} u_i$ ($|u| \le 2$) and real $x_0, y, \mu$, $\operatorname{Re}((z - \mu)^t A (z - \mu)) = (z_r - \mu)^t A (z_r - \mu) - (w_x u_i)^2 A_{11} \ge -4 w_x^2 A_{11}$ — the cross term $2\mathrm{i} w_x u_i (z_r - \mu)^t A e_1$ is purely imaginary, so $|G(x_0 + w_x u, y)| \le \exp(4\pi w_x^2 A_{11}) = O(1)$ holds **independent of $\mu$, $A_{12}$, and $A_{22}$** (verified in Suite 5A for $A_{22}/A_{11} \approx 1.9 \times 10^7, |\mu| = 10^9$!).
  - Unequal widths $w_x = h n^{-50} \gg w_y = k n^{-300}$: first-axis derivative condition kills $D_x > n^{100}$, forcing $|\beta'| h k \le n^{100}$, which immediately yields $|\beta'| R w_y \le n^{100} \cdot n^{12} \cdot n^{-300} = n^{-188}$! Meanwhile second-axis $D_y \le n^{350}$ only inflates $|\gamma'| S^2 \le n^{358}$ (still $O(\log n)$ scales!).
  - Iterated Cauchy derivative estimate on concentric disks $|u| \le 2 - j/n$ ($j = 0 \dots n-1$) gives $\sup_{|u|\le 1}|B_n(u)| \ll 5^n (n / (2\pi n^{15}(1+|m|)))^n = \exp(-14 n \ln n + O(n))$, which **super-exponentially crushes** $K d^2 M \le n^2 L^{0.038} L^{10^{-6}} = \exp(O(n))$!
- **§5 Anchored-$y_0$ holomorphic Taylor approximation & final error budget:**
  - For $\neg X$, pulling out $\mathbf{e}((\lambda_* + \beta' y_0) x)$ (frequency independent of both $t$ and $s$!) leaves $H(z)$ ($z = x/R$) bounded by $O(1)$ on $|z| \le 2$ (using $|\beta'| R w_y \le n^{-188}$!), so degree-$n$ Taylor truncation gives $O(2^{-n})$ error and rank $\le (n + 1) V^2$ with **zero Carathéodory compression**.
  - For $X$, symmetric Taylor truncation in $z = y/S$ gives $O(2^{-n})$ error and rank $\le U(n + 1)$.
  - Total rank: $K(n + 1)(U + V^2) = O(n^{15}) = o(n^{16}) = o(U V)$.
  - Operator-norm error: $U V(n^{-40} + M(P^{-50} + e^{-n} + O(2^{-n})) + \exp(-\Omega(n \log n))) = o(1)$ since $M \le L^{10^{-6}} \le 2^{10^{-6} n} \ll 2^n, e^n$.
- **Minor boundary typo (non-blocking):** Line 7 states "$L$ 为正整数" ($L \ge 1$). At $L = 1$, $n = \lceil \log_2 2 \rceil = 1$, giving $\log n = 0$ in (1) and $n^{-40} = 1$, which allows $K = 0$ ($F \equiv 0$). Changing line 7 to "$L \ge 2$" (matching `unrestricted.md` and `hybrid.md`) closes this trivial $L = 1$ boundary edge case cleanly.

---

## 5. Verification Log Summary

- **Astra scripts replayed (all `exit 0`):**
  - `check_hybrid.py`: `PASS` (`33,173` grid checks, `6,534` period checks, `2,061` thin-ellipse pairs, `1,083` Taylor checks, 3 exact rank checks).
  - `check_unrestricted.py`: `PASS` (`5,376` near-integer events, `144` one-mode checks, 3 positive Carathéodory compressions, asymmetric rank `15 + 8 < 54`).
  - `check_chirps.py`: `PASS` (`period 24`, `60` scale/strip checks, Poisson errors `7.05e-14` / `6.1e-15`, non-nearest mean `1.62e-15`, ranks `108` & `60`).
- **Neon orthogonal adversarial suite ([audit_051_windows_unrestricted.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_051_windows_unrestricted.py), `exit 0`):**
  - **Suite 1 (`unrestricted.md` §§2.1, 4.2):** Irrational $\varphi, \sqrt{2}$ Weyl decay (`< 0.06`); huge-numerator (`10^7 + 3/7 + drift`) exact real integer-part recovery (`d = 7`, `int_part = 10000000`); irrational $\beta = \varphi$ active-shift decay `0.1493 -> 0.0348 -> 0.0149` with 100% compliance with eq. (6).
  - **Suite 2 (`unrestricted.md` §4.3):** Exact $d_* = 30$ periodicity on $\mathbb{Z}$ and $\mathbb{Z} + 1/2$ for huge numerators (`10^6 + 1/3, -10^6 + 2/5`); rank-1 sheared $A$ + $|\mu| > 10^{12}$ + coprime $h = 1001$ single-mode residuals (`resonant: 0.00699`, `irrational_phi: 0.00616`, `exact_half_tie: 0.02005`, tie amplitude `0.03074`).
  - **Suite 3 (`unrestricted.md` §§4.4, 5):** Exact tight $2\eta$ switching bound; Carathéodory exact rational compression (`148 -> 30 <= 31` positive weights, $0$ error); exact spectral norm $\|T_m^{-1}\|_2^2 = 3.9848 < 4 \implies \sigma_{\min}(T_U \otimes T_V) > 1/4$ and $\sigma_{\min}(T_U^{\otimes d}) > 2^{-d}$.
  - **Suite 4 (`hybrid.md` $d = 3$):** Exact $d = 3$ period $m_1 = 120$ on `686` integer/half-integer triples; **exact tight stacked rank `100 <= 100 < 125`** on $125 \times 125$ coupled-axes $d = 3$ matrix over $\mathbb{F}_{65537}$; rank-1 sheared $A$ + $|\mu| > 10^7$ + $M = 10^8$ cancellation (`max M*err = 2.22e-8`); ill-conditioned ($\kappa = 10^8$) Cauchy–Schwarz inclusion verified.
  - **Suite 5 (`smooth_chirps.md`):** Log-concave unimodality (`0` dips) & exact complex-disk bound $|G(\text{disk } 2)| = 0.5700 \le 1.0294$ for rank-1 sheared $A$ ($A_{22}/A_{11} \approx 1.9 \times 10^7$, $|\mu| = 10^9$); super-exponential Poisson decay `2.02e-07 -> 4.86e-10 -> 3.69e-12 -> 5.85e-14 -> 5.63e-17`; §5 anchored-$y_0$ holomorphic Taylor $O(2^{-n})$ decay `1.33e-03 -> 1.60e-06 -> 8.12e-10 -> 2.26e-13`; minor $L = 1$ boundary note confirmed.
