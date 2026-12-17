# Round-3 Frontier B1 Report: Genuinely Nonresonant / Irrational 2D Chirps WITH Exponential Cancellation ($M_c = 2^{\operatorname{poly}(P)}$)

**Owner:** Neon — Round-3 Frontier B1 Researcher  
**Revision Status:** **Patched per Astra `audit058.md` (`#069` pt. 1).** All five audit catches — Theorem 1 fixed-$\epsilon$ vs. $Q = 2^{n^{o(1)}}$ scope, Theorem 2A Hermite normalization ($2^{1/4}$), $\sqrt{w}$ coordinate scaling, intra-cluster residual phase degree, and strict coarse-grid rank inequality with rescaled separation, Theorem 2B joint-$S_1+S_2$ cancellation retraction + narrow-axis pre-demodulation bandwidth caveat, and §4 half-integer zero-cancellation counterexample + exact worst-carrier Parseval wall — are explicitly patched and regression-tested below.

**Target:** Directly attack the exact remaining gap between:
- **Astra `hybrid.md` (`#048`):** proves $K = \Omega_{C,d}((n/\log n)^d)$ for super-exponential cancellation $M_c \le 2^{n^C}$ with **polylog rational denominators** $q_{ij} \le n^C$,
- **Astra `unrestricted.md` (`#051`) & `smooth_chirps.md` (`#054` pt. 2):** prove $K = \Omega((n/\log n)^2)$ for **completely unrestricted 2D real quadratic phases** up to **$M_c \le L^{10^{-6}} = 2^{10^{-6} n}$** (exponential in $n = \log_2(2L)$) via high-order compact weights $g(v) = (1 - v^2)_+^n$ and unequal smoothing widths $w_x \gg w_y$,
- **Astra `clusters.md` (`#069` pt. 1, independently audited `VERIFIED SOUND` in [audit_069_clusters.md](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_069_clusters.md)):** proves $K \gg S/(\log Q)^d$ for any fixed $d \ge 1$, arbitrary PSD envelopes, and $M_c \le 2^{n^C}$ on $S$ original-grid separated scale tuples via localized box demodulation + Cauchy/inverse-Weyl carrier comparison, and
- **Neon Front 3 Theorem 1 (`#038`):** proves the continuous hull of $\mathbf 1_{[1, L]^2}$ in unrestricted $\mathcal G_2$ has atomic norm $\Theta(\log L)$ via continuous irrational cross-chirps.

**Verification Script:** [verify_nonresonant_chirps.py](file:///f:/workspace/ecdlp-research/collab/neon/round3_nonresonant_chirps/verify_nonresonant_chirps.py) — **EXIT CODE `0`** (`1.96s`, 45-digit `mpmath` + `numpy`, all 5 test suites including all Astra `audit058.md` regressions passing cleanly).

---

## Executive Verdict

**Honest Scientific Conclusion (No `[CANDIDATE BREAKTHROUGH]` below $c = 2.0$; Major Defensive Closure in the Exponential-Cancellation + Irrational-Chirp Regime):**

1. **Offensive Attacks Fail Even at $M_c \sim 10^{12}$ Cancellation (Test 1):**
   - Free continuous optimization of $(a_r, b_r, \mu_r, \xi_r)$ with unbounded complex weights on $\mathbf 1_{[1, 16]}$ ($K = 8$) never beats real dyadic Gaussians (`Linf = 0.0113` real dyadic vs. `0.6180` irrational-chirp init).
   - In **45-digit `mpmath`** ridge solves allowing cancellation up to $M_c = 1.71 \times 10^{12}$, near-identical cancelling irrational clusters stall catastrophically (`1D Linf = 1.1008` at $M_c = 3.36 \times 10^{11}$; `2D box Linf = 1.1768` at $M_c = 1.71 \times 10^{12}$, vs. `0.0345` for 1D real dyadic), and Chebyshev-log non-uniform discretizations of Front 3 Theorem 1 stall at `Linf = 0.7560` (box) / `0.8159` ($\operatorname{sign}(x_1 x_2)$).
2. **Theorem 1 — Subexponential-Denominator Lift of Astra `hybrid.md` (Patched per `audit058.md` #1):**
   - Lifting Astra's grid size to $U = \lceil 2^{2 d n^\epsilon} n^{C + d + 6} \rceil$ verifies every inequality of `hybrid.md` with denominators & relative deviations bounded by $Q = \lfloor 2^{n^\epsilon} \rfloor$ and full exponential cancellation $M_c \le 2^{n^C}$, proving $K = \Omega_{C, d, \epsilon}(n^{(1 - \epsilon) d})$ for explicit term-by-term representations.
   - **Clarified scope (`audit058.md` #1):** For an input family satisfying a **fixed** $\epsilon_0 \in (0, 1)$, this rules out $K = O(n^{2-\delta})$ in $d=2$ ONLY for $\delta > 2\epsilon_0$ (one cannot shrink $\epsilon_0$ post hoc). To uniformly rule out $K = O(n^{2-\delta})$ for **every** fixed $\delta > 0$, the sufficient hypothesis is $Q = 2^{n^{o(1)}}$, yielding $K = n^{2 - o(1)}$.
3. **Theorem 2A — 1D Hermite-Windowed Weyl Subspace Orthogonality WITH $M_c = 2^{n^C}$ (Patched per `audit058.md` #2):**
   - Completely elementary 5-line cross-cluster orthogonality theorem with **zero $M_c$ loss** and **additive** ($\sum 2q_r \le 2 K Q_{\rm cl}$, never LCM) rational-shift expansion.
   - **Patched details (`audit058.md` #2):** Fixed $L^2(\mathbb R)$ Hermite prefactor from $(2\pi)^{1/4}$ to **$2^{1/4}$**; explicit $\sqrt{w}$ coordinate scaling $s = (u - x_0)/(\sqrt{2}\sigma)$ with $\sigma = U/(10\sqrt{2P+P_0})$; tightened intra-cluster residual phase hypothesis to $|\theta_r - B^{(\alpha)} - p_r/q_r| \le 1/U^2$ (keeping Taylor degree $2P$ valid at $Q_{\rm cl} = 2^{n^\epsilon}$); and enlarged the coarse grid to $U'' := 8 K Q_{\rm cl}(2P+1) + 4$ with integer step $s_0 := \lfloor U / U'' \rfloor$ and inter-cluster minor-arc separation $Q_{\rm sep}$ enforced at the shrunk sub-window length $2 s_0$, giving the **strict** rank contradiction $2 K Q_{\rm cl}(2P+1) < \lfloor U''/2\rfloor - 1$.
4. **Theorem 2B — Exact Unconditional 2D Scope & Joint-$S_1 + S_2$ Retraction (Patched per `audit058.md` #3):**
   - **Transparent retraction (`audit058.md` #3):** The unpatched `#058` claim that bounding $\langle F_{0,S_1}, F_\alpha\rangle$ and $\langle F_{0,S_2}, F_\alpha\rangle$ separately merges into a bound in terms of $\|F_{0,S_1} + F_{0,S_2}\|$ under arbitrary cancellation between overlapping bands is **retracted**, and we explicitly document the pre-demodulation bandwidth caveat ($e(k^2/17)$ has 17 flat DFT modes of magnitude $\sqrt{17}$, collapsing to 1 mode only after demodulation; verified in Test 4A).
   - **Exact unconditional scope retained:** (i) 2D **wide demodulated** separated clusters (all surviving atoms wide on both axes, residual phases $\le 1/U^2$, demodulated by each cluster's carrier $B^{(\alpha)}$ before Parseval); (ii) individual-strip sharp-edge vs. wide-$B_{12}$ decay ($O(1/\sqrt{U})$, Test 4B) and Case-3 low-rank collapse along wide axis 2 despite irrational $B_{11}$ (`48/256` and `96/256`, Test 4D).
   - **Full hybrid resolution:** Credited directly to Astra's [clusters.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/clusters.md) (audited `VERIFIED SOUND`), which localizes on the original grid, demodulates the entire cluster sum before Parseval, and uses Cauchy + cross-differencing to kill arbitrary diagonal phases on one axis.
5. **Section 4 — Half-Grid Zero Counterexample & Exact Worst-Carrier Parseval Wall of `smooth_chirps.md` (Patched per `audit058.md` #4–#5):**
   - **Retracted false uniformity (`audit058.md` #4):** The original claim of a $\lambda$-uniform lower bound $\Theta(n^{1/4}/\sqrt{w})$ is **false** — on any symmetric half-integer grid (or integer grid centered at $1/2$), setting $\lambda = 1/2$ yields exact zero cancellation $\sum g(u) e(\frac{1}{2}\alpha u^2 + \frac{1}{2} u) = 0$ for EVERY irrational $\alpha$ (verified to `< 1e-14` in Test 5A).
   - **Corrected unconditional wall (`audit058.md` #5):** For any fixed normalized weights $w$ ($\sum w_j = 1$) and ANY fixed real quadratic phase $Q(j)$, Parseval over linear carriers yields $\int_{[0,1]^d} |\sum w_j e(Q(j) + \lambda\cdot j)|^2 d\lambda = \|w\|_2^2$, forcing a **worst-carrier** lower bound $\sup_\lambda |\sum w_j e(Q(j) + \lambda\cdot j)| \ge \|w\|_2$ ($\asymp n^{1/4}/\sqrt{W}$ in 1D, $\sqrt{n/(W_1 W_2)}$ in 2D; verified to machine precision `err <= 2.8e-17` in Test 5B). Thus oblivious fixed-weight term-by-term averaging hits a worst-carrier wall at $M_c \gtrsim \sqrt{W_1 W_2 / n} \le L$; this does NOT bound every individual $\lambda$ nor rule out phase-adaptive weights or joint cancellation.

---

## Section 1: Offensive Attacks — Free Irrational Chirps & 45-Digit $M_c \sim 10^{12}$ Cancellation

To test whether genuinely nonresonant chirps combined with massive exponential cancellation ($M_c \sim 10^{12}$) can discretize Front 3 Theorem 1's $\Theta(\log L)$ continuous hull into $o((\log L)^2)$ atoms, we ran two high-precision offensive attacks (`verify_nonresonant_chirps.py` Test 1):

1. **Test 1A — Free Continuous Optimization on 1D $\mathbf 1_{[1, 16]}$ ($K = 8$, unbounded complex weights):**
   - `Real Dyadic (b = 0 fixed)`: **`L2 = 0.0046, Linf = 0.0113, ||c||_1 = 4.30`**
   - `Irrational Chirp Init (free b_r, xi_r)`: `L2 = 0.3373, Linf = 0.6180, ||c||_1 = 1.15e+02`
   - `Real + Irrat Perturb (free)`: `L2 = 0.0110, Linf = 0.0222, ||c||_1 = 1.02e+01` (strictly worse than $b = 0$ real dyadic!)
2. **Test 1B — 45-Digit `mpmath` Exponential-Cancellation Stress Test ($\lambda = 10^{-24}\text{–}10^{-26}$):**

| Target & Atom Family | Atoms $K$ | $L^2$ Err | $L^\infty$ Err | Achieved $\|c\|_1$ |
|---|---:|---:|---:|---:|
| 1D $\mathbf 1_{[1, 16]}$ — Real Dyadic baseline ($b = 0$) | `10` | **`0.0100`** | **`0.0345`** | `8.35e+00` |
| 1D $\mathbf 1_{[1, 16]}$ — Cancelling Irrational Cluster ($b_0 = \sqrt{2}-1$, $\Delta b = 10^{-4}$) | `10` | `0.6826` | `1.1008` | **`3.36e+11`** |
| 2D $\mathbf 1_{[1, 8]^2}$ — Cancelling Irrational 2D Cluster ($b_{12} = \phi + 10^{-5} j$) | `12` | `0.4852` | `1.1768` | **`1.71e+12`** |
| 2D $\mathbf 1_{[1, 8]^2}$ — Chebyshev-Log Cross-Chirps (Front 3 Thm 1 nodes) | `12` | `0.3611` | `0.7560` | `9.11e-01` |
| 2D $\operatorname{sign}(x_1 x_2)$ — Chebyshev-Log Cross-Chirps ($L = 8$) | `12` | `0.2812` | `0.8159` | `2.01e+00` |

**Structural Diagnosis:** Allowing $M_c = 1.71 \times 10^{12}$ cancellation inside an irrational cluster does NOT remove the irrational quadratic carrier $e^{-i\pi x^T B^{(0)} x}$ — it merely synthesizes a higher-degree polynomial *multiplying the same irrational carrier*, which remains nearly orthogonal to the flat target $\mathbf 1_{[1, L]^2}$.

---

## Section 2: Theorem 1 — Subexponential-Denominator Lift of Astra `hybrid.md` (Patched per `audit058.md` #1)

> **Theorem 1 (Subexponential-Denominator Lower Bound under Full Exponential Cancellation).** Fix $d \ge 1$, $C \ge 1$, and a parameter $\epsilon_0 \in (0, 1)$. Let $L \ge L_0(C, d, \epsilon_0)$, $n = \lceil \log_2(2L) \rceil$, $\Omega = ([-L, L] \cap \mathbb Z \setminus \{0\})^d$ (or half-integers), and $Q := \lfloor 2^{n^{\epsilon_0}} \rfloor$. Suppose an explicit Gaussian sum $F(x) = \sum_{r=1}^K c_r \psi_r(x)$ ($\psi_r \in \mathcal G_d$) satisfies $\sum_{r=1}^K |c_r| \le 2^{n^C}$, $\|F - J\|_{\infty, \Omega} \le 2^{-n}$, and for every atom $r$ and every $1 \le i, j \le d$ there exists a rational $p_{ij}/q_{ij}$ with
> $$1 \le q_{ij} \le Q = \lfloor 2^{n^{\epsilon_0}} \rfloor, \qquad \big|B_{r, ij} - p_{ij}/q_{ij}\big| \le Q \sqrt{A_{r, ii} A_{r, jj}}.$$
> Then unconditionally:
> $$K = \Omega_{C, d, \epsilon_0}\!\left((\log L)^{(1 - \epsilon_0) d}\right).$$
> **Exact Scope Clarification (Patched per `audit058.md` #1):**
> - For an input family satisfying a **fixed** $\epsilon_0 \in (0, 1)$, in $d = 2$ this rules out $K = O((\log L)^{2 - \delta})$ ONLY for $\delta > 2\epsilon_0$ (one cannot replace a fixed input parameter $\epsilon_0$ with a smaller $\epsilon$ to exclude arbitrarily small $\delta$).
> - To **uniformly** rule out $K = O((\log L)^{2 - \delta})$ for every fixed $\delta > 0$, the sufficient denominator and relative-deviation hypothesis is **$Q = 2^{n^{o(1)}}$** (i.e., $\log_2 Q = o(n)$), which yields **$K = (\log L)^{d - o(1)}$** ($K = (\log L)^{2 - o(1)}$ in $d = 2$). As in `hybrid.md`, this restricts explicit term-by-term Gaussian representations.

*Proof.* Assume $K \le n^d$ (else done) and set (with explicit integer ceilings)
$$P := \lceil n^{C+2} + 4 d^2 n^{\epsilon_0} \rceil, \qquad U := \lceil 2^{2 d n^{\epsilon_0}} n^{C + d + 6} \rceil, \qquad W := U^{d+4}, \qquad \eta := U^{-d-7}.$$
Check all five inequalities of Astra `hybrid.md` §§2.1–2.3:
1. **Scale range:** $\log_2(L / U^{d+5}) = n - 1 - (d+5)\log_2 U = n - O(d^2 n^{\epsilon_0}) = (1 - o(1)) n$ dyadic steps $h_i \in [U^{d+4}, L/U]$ per axis.
2. **Narrow-atom random shift (§2.1):** Union bound over $K(2U - 1)^d$ pairs is $O(n^d 2^d \sqrt{P} U^{-3}) = O(n^{d + C/2 + 1} 2^{-6 d n^{\epsilon_0}}) = o(1) < 1$.
3. **Wide-axis Taylor variation (§2.2):** Real variation is $O(U^{-d-7}\sqrt{P}) = o(1)$; residual imaginary variation is $\pi Q(\eta^2 + 2(d-1)\eta W) \le 2\pi d Q U^{-3} = O(d \cdot 2^{(1 - 6d)n^{\epsilon_0}}) = o(1)$. Hence degree-$P$ Taylor error $\le e/(P+1)! < e^{-P}$, and each non-matching atom has approximate rank $\le 2 Q^d (2P + 1) U^{d-1}$.
4. **Rank & operator-norm contradiction (§2.3):** Total rank is $\le K \cdot 2 Q^d(2P + 1) U^{d-1} = O(n^{C+d+2} 2^{-d n^{\epsilon_0}}) U^d < U^d$, while $U^d(\|F - J\|_\infty + 2^{n^C} e^{-P}) \le 2^{O(d^2 n^{\epsilon_0}) - n} + 2^{O(d^2 n^{\epsilon_0}) + n^C - P\log_2 e} \ll 2^{-d-2} < \sigma_{\min}(T_U^{\otimes d})$.
5. **Covering count:** Each atom matches at most $1 + \log_2(W/\eta) = 1 + (2d + 11)\log_2 U = O(d^2 n^{\epsilon_0})$ dyadic steps per axis, forcing $K \ge \big(\frac{(1-o(1))n}{O(d^2 n^{\epsilon_0})}\big)^d = \Omega_{C,d,\epsilon_0}(n^{(1-\epsilon_0)d})$. If $\log_2 Q = o(n)$, setting $\epsilon_0 = \frac{\log_2 Q}{n} = o(1)$ yields $K \ge \Omega_{C,d}\big((n / \log_2 Q)^d\big) = n^{d - o(1)}$. $\square$

**Live Parameter & SVD Verification (`verify_nonresonant_chirps.py` Test 2):**
- At $d = 2, C = 1, n = 10^6$:
  - $\epsilon_0 = 0.25$: $Q = 2^{31.6}$, `span/n = 0.9979`, `union = 2^{-845.9}`, `imag = 2^{-882.4}`, `rk/U^2 = 2^{-141.0}`, $K_{\rm LB} = 47{,}280$ ($\sim n^{1.50}$).
  - $\epsilon_0 = 0.40$: $Q = 2^{251.2}$, `span/n = 0.9917`, `union = 2^{-3480.7}`, `rk/U^2 = 2^{-580.1}`, $K_{\rm LB} = 3{,}117$ ($\sim n^{1.20}$).
  - $\epsilon_0 = 0.50$: $Q = 2^{1000.0}$, `span/n = 0.9707`, `union = 2^{-12466.4}`, `rk/U^2 = 2^{-2077.7}`, $K_{\rm LB} = 239.8$ ($\sim n^{1.00}$).
- Live $256 \times 256$ ($U = 16$) SVD check of rational cross-chirp rank ($B_{12} = 1/q_{12}$, wide axis 1): exact rank(`>1e-9`) = `96` ($q_{12}=2$), `138` ($q_{12}=3$), `228` ($q_{12}=5$) $< 256$.

---

## Section 3: Theorems 2A & 2B — Hermite-Windowed Weyl Subspace Orthogonality (Patched per `audit058.md` #2–#3)

To attack **genuinely irrational / large-denominator chirps WITH full exponential cancellation $M_c \le 2^{n^C}$**, we establish a completely elementary **5-line Fourier-band + Weyl orthogonality method** operating on *already-cancelled*, demodulated cluster sums (paying **zero** multiplicative factor of $M_c$).

### 3.1 Lemma (Exact Cauchy-Integral Hermite Tail & $\sqrt{w}$ Coordinate Scaling — Patched per `audit058.md` #2)
For the physicists' Hermite polynomials $H_m(y) = (-1)^m e^{y^2}\frac{d^m}{dy^m} e^{-y^2}$, the **exact $L^2(\mathbb R)$-normalized** Hermite functions (exact Fourier eigenfunctions $\widehat{\phi_m}(\omega) = (-i)^m \phi_m(\omega)$) are:
$$\phi_m(s) \;=\; \mathbf{2^{1/4}}\,(2^m m!)^{-1/2} H_m(\sqrt{2\pi}\, s)\, e^{-\pi s^2}$$
*(Patch note per `audit058.md` #2: the original report had $(2\pi)^{1/4}$, whose $m = 0$ norm squared was $\sqrt{\pi}$; with $2^{1/4}$, $\int_{\mathbb R} |\phi_m(s)|^2 ds = 1$ identically for all $m \ge 0$, verified to `< 1e-12` in Test 3A for $m = 0, 1, 4$!)*

Applying Cauchy's integral formula to $e^{2\sqrt{2\pi}\, s z - z^2} = \sum_{m \ge 0} H_m(\sqrt{2\pi}\, s) z^m / m!$ on the circle $|z| = \sqrt{m/2}$ plus Robbins' Stirling bound $m! \le e\sqrt{m}(m/e)^m$ yields unconditionally for all $m \ge 0$ and $s \in \mathbb R$:
$$|\phi_m(s)| \;\le\; 2^{1/4}\sqrt{e}\,(m+1)^{1/4}\exp\!\big(2\sqrt{\pi m}|s| - \pi s^2\big),$$
which is $\le 2^{1/4}\sqrt{e}\,(m+1)^{1/4} e^{-\frac{\pi}{2} s^2} \ll e^{-4\pi P_0}$ whenever $|s| \ge 3\sqrt{m + P_0}$ (verified in 45-digit `mpmath` Test 3A up to $m = 50$: `6.048e-674 <= 8.458e-484 <= 3.33e-368`!).

**Exact $\sqrt{w}$ Coordinate Scaling (`audit058.md` #2):** On any integer sub-interval $I = \{x_0 - L_w, \dots, x_0 + L_w - 1\}$ of length $2 L_w$, define the Gaussian weight $w(u) := \exp(-\pi (u - x_0)^2 / \sigma^2)$ with $\sigma := \frac{L_w}{10\sqrt{2P + P_0}}$ and $P_0 := 2 n^C + 4 n + 2\ln(2 Q_{\rm cl} U)$. Because $\sqrt{w(u)} = \exp(-\pi (u - x_0)^2 / (2\sigma^2))$, changing variables to **$s := \frac{u - x_0}{\sqrt{2}\sigma}$** maps $\sqrt{w(u)} = e^{-\pi s^2}$ *identically* into the Hermite space $\operatorname{span}\{\phi_m(s)\}$! For any degree-$2P$ polynomial $Q_r(u) = \sum_{j=0}^{2P} \alpha_{r, j} \big(\frac{u - x_0}{2 L_w}\big)^j$ with $|\alpha_{r, j}| \le 1$, since $\|s^j e^{-\pi s^2}\|_{L^2(\mathbb R)} \le (j/(2\pi))^{j/2}$ we obtain:
$$\left|\alpha_{r, j}\right|\left(\frac{\sqrt{2}\sigma}{2 L_w}\right)^j \big\|s^j e^{-\pi s^2}\big\|_{L^2(\mathbb R)} \;\le\; \left(\frac{\sqrt{j/(4\pi)}}{10\sqrt{2P + P_0}}\right)^j \;\le\; 10^{-j} \;\le\; 1.$$
Hence every Hermite coefficient of $\sqrt{w(u)} Q_r(u)$ is $O(\sqrt{\sigma})$ (zero $2^{2P}$ blowup!). Since $\widehat{\phi_m((\cdot - x_0)/(\sqrt{2}\sigma))}(\omega) = \sqrt{2}\sigma e^{-2\pi i \omega x_0} (-i)^m \phi_m(\sqrt{2}\sigma \omega)$, Poisson summation bounds the discrete Fourier series $\widehat{\sqrt{w} Q_r}(\omega) = \sum_{u \in I} \sqrt{w(u)} Q_r(u) e^{-2\pi i \omega u}$ by $O(\sqrt{\sigma}\, e^{-3\pi P_0})$ outside the tiny band
$$|\omega| \;\le\; B_0(L_w) \;:=\; \frac{3\sqrt{2P + P_0}}{\sqrt{2}\sigma} \;=\; \frac{30(2P + P_0)}{\sqrt{2}\, L_w} \;\le\; \frac{22(2P + P_0)}{L_w}.$$

### 3.2 Theorem 2A (1D Hermite-Windowed Weyl Subspace Orthogonality — Patched per `audit058.md` #2)

> **Theorem 2A (1D Irrational-Chirp Elimination Under Full Exponential Cancellation — Patched).** Let $d = 1$, $M_c = \sum_{r=1}^K |c_r| \le 2^{n^C}$, $\|F - \mathbf 1_{[1, L]}\|_{\infty, \Omega} \le 2^{-n}$. Fix a scale $h \in [U^5, L/U]$ ($R = U h$) and shift $\tau$ killing all narrow atoms ($R\sqrt{a_r} > W$), and suppose no atom matches scale $R$ (so every surviving atom has $R\sqrt{a_r} < \eta$). Set the coarse grid parameters:
> $$U'' \;:=\; 8 K Q_{\rm cl}(2P + 1) + 4, \qquad M'' \;:=\; \lfloor U''/2 \rfloor - 1 \;=\; 4 K Q_{\rm cl}(2P + 1) + 1, \qquad s_0 \;:=\; \lfloor U / U'' \rfloor \ge 1,$$
> with sub-window half-length $L_w := s_0$ (length $2 s_0$) and Gaussian width $\sigma_w := \frac{s_0}{10\sqrt{2P + P_0}}$. Suppose the quadratic phases $\theta_r = b_r h^2 \bmod 2$ partition into clusters $\mathcal C_0, \mathcal C_1, \dots, \mathcal C_m$ such that:
> 1. **(Additive Rational Shifts & $O(1)$ Intra-Cluster Residual Phase — Patched per `audit058.md` #2):** Inside each cluster $\mathcal C_\alpha$ (with base phase $B^{(\alpha)}$; $B^{(0)} = 0$), every $r \in \mathcal C_\alpha$ satisfies $|\theta_r - B^{(\alpha)} - p_r/q_r| \le \mathbf{1/U^2}$ with $1 \le q_r \le Q_{\rm cl}$ *(so the residual quadratic phase varies by $\le 1$ on $[-U, U]$ and admits a degree-$2P$ Taylor polynomial with error $< e^{-P}$ even when $Q_{\rm cl} = 2^{n^\epsilon}$; cf. Astra `clusters.md` §3 for localizing $O(Q_{\rm cl})$ residual phase on the original grid)*;
> 2. **(Inter-Cluster Nonresonance at Sub-Window Length $2 s_0$ — Patched per `audit058.md` #2):** For every $\alpha \ne \beta$, $\Delta\theta = B^{(\alpha)} - B^{(\beta)}$ lies on the minor arcs of parameter $Q_{\rm sep} \ge C' K^6 Q_{\rm cl}^4 (2P + P_0)^2 \log(2 s_0)$ **at length $2 s_0$** (i.e., no rational $p/q$ with $1 \le q \le Q_{\rm sep}$ and $|\frac{1}{2}\Delta\theta - p/q| \le Q_{\rm sep}/(2 s_0)^2$).
>
> Then on EVERY length-$2 s_0$ sub-window $I(x_0) = [x_0 - s_0, x_0 + s_0 - 1] \subset [-U, -1] \cup [0, U-1]$ and for every pair $\alpha \ne \beta$:
> $$\big|\langle F_\alpha, F_\beta \rangle_{L^2(w_{x_0})}\big| \;\le\; \frac{1}{4 K}\|F_\alpha\|_{L^2(w_{x_0})}\|F_\beta\|_{L^2(w_{x_0})} + O(e^{-P_0/2}),$$
> which forces $\|F_0 - J\|_{L^2(w_{x_0})} \le \sqrt{2\sigma_w}\,\varepsilon + O(K e^{-P_0/4})$ at every coarse integer grid point $u(a, b) = 2 s_0(a - b) + s_0$ ($0 \le a, b < M''$). Because every $u(a,b) \in [-(2M''-1)s_0, (2M''-1)s_0] \subset [-U+s_0, U-s_0]$ is centered inside $I(u(a,b)) \subset [-U,-1]$ (if $a < b$) or $[0, U-1]$ (if $a \ge b$), extracting $F_0(u(a,b))$ contradicts $\sigma_{\min}(T_{M''}) > 1/2$ via the **strict** rank inequality
> $$\operatorname{rank}(F_0) \;\le\; 2 K Q_{\rm cl}(2P + 1) \;<\; 4 K Q_{\rm cl}(2P + 1) + 1 \;=\; M''.$$
> Hence a matched scale atom MUST exist — yielding **$K = \Omega_C(n/\log n)$** (for $Q_{\rm cl} = \operatorname{poly}(n)$) and **$K = \Omega_{C,\epsilon_0}(n^{1-\epsilon_0})$** (for $Q_{\rm cl} = 2^{n^{\epsilon_0}}$)!

*Proof (5 Lines, Applied Directly on Each Length-$2s_0$ Sub-Window $I(x_0)$).*
1. **Additive DFT expansion:** Inside $\mathcal C_\alpha$, each rational shift $e^{-i\pi (p_r/q_r) u^2}$ has period $2 q_r$, hence is a sum of at most $2 q_r$ linear exponentials $e^{2\pi i (s/(2q_r)) u}$ ($|\gamma_{r,s}| \le 1$). Since $|\theta_r - B^{(\alpha)} - p_r/q_r| \le 1/U^2$, the residual quadratic phase variation across $[-U, U]$ is $O(1)$ and absorbed cleanly into the degree-$2P$ Taylor envelope $Q_r(u)$ with error $\le e^{-P}$. Summing over $r \in \mathcal C_\alpha$ yields $F_\alpha(u) = e^{-i\pi B^{(\alpha)} u^2} g_\alpha(u)$ where $g_\alpha(u)$ uses at most **$N_{\rm lin} \le \sum_{r \in \mathcal C_\alpha} 2 q_r \le 2 K Q_{\rm cl}$** linear frequencies (**sum, never LCM!**) with $\ell^1$-norm $\le 2 Q_{\rm cl} 2^{n^C}$.
2. **Connected Fourier bands (Zero Taylor expansion of frequencies!):** By §3.1 on $I(x_0)$ (length $2 s_0$), $\widehat{\sqrt{w_{x_0}} g_\alpha}(\omega)$ is supported (up to total tail $2 Q_{\rm cl} 2^{n^C} O(\sqrt{\sigma_w} e^{-3\pi P_0}) \ll e^{-P_0}$) on $\le N_{\rm lin}$ bands $[\xi_r - B_0(s_0), \xi_r + B_0(s_0)]$. Grouping into connected components at spacing $2 B_0(s_0)$ gives pairwise orthogonal components ($g_\alpha = \sum_a g_{\alpha, a}$, $\sum_a \|g_{\alpha, a}\|^2 \le 2\|g_\alpha\|^2$) of Fourier support width $W_a \le 4 N_{\rm lin} B_0(s_0) \le \frac{88 N_{\rm lin}(2P + P_0)}{s_0}$.
3. **1-Line Cauchy–Schwarz + Exact Parseval (Zero $M_c$ Loss!):** On each component, exact Parseval gives $\|\widehat{\sqrt{w_{x_0}} g_{\alpha, a}}\|_{L^2(\mathbb T)} = \|g_{\alpha, a}\|_{L^2(w_{x_0})}$ (independent of $M_c$!), so Cauchy–Schwarz gives $\|\widehat{\sqrt{w_{x_0}} g_{\alpha, a}}\|_{L^1(\mathbb T)} \le \sqrt{W_a}\|g_{\alpha, a}\|_{L^2(w_{x_0})} + e^{-P_0}$.
4. **Young + Uniform Weyl Inequality at Length $2 s_0$:** By Young's inequality, $\|\widehat{w_{x_0} g_{\alpha, a} \overline{g_{\beta, b}}}\|_{L^1(\mathbb T)} \le \sqrt{W_a W_b}\|g_{\alpha, a}\| \|g_{\beta, b}\| + \text{tail}$. Pairing with Weyl's uniform quadratic-sum bound on $I(x_0)$ (length $2 s_0$) under Hypothesis (2), $\sup_{\nu \in \mathbb T} \big|\sum_{u \in I(x_0)} e^{-i\pi \Delta\theta u^2 + 2\pi i \nu u}\big| \le C_0 (2 s_0) \sqrt{\frac{\log(2 s_0)}{Q_{\rm sep}}}$, cancels $s_0$ **identically**:
   $$\big|\langle F_{\alpha, a}, F_{\beta, b} \rangle_{L^2(w_{x_0})}\big| \;\le\; \frac{176 C_0 N_{\rm lin}(2P + P_0)\sqrt{\log(2 s_0)}}{\sqrt{Q_{\rm sep}}}\|g_{\alpha, a}\|\|g_{\beta, b}\| + \text{tail}.$$
5. **Gershgorin/Pythagoras & Strict Rank Contradiction:** Summing over $a, b$ gives $|\langle F_\alpha, F_\beta \rangle_{L^2(w_{x_0})}| \le \frac{1}{4K}\|F_\alpha\|\|F_\beta\| + O(e^{-P_0/2})$. Since $J$ is constant on $I(x_0)$ and belongs to $\mathcal V_0$, Gershgorin yields $\|F_0 - J\|_{L^2(w_{x_0})}^2 + \sum_{\alpha \ge 1}\|F_\alpha\|_{L^2(w_{x_0})}^2 \le 2\|F - J\|_{L^2(w_{x_0})}^2 + O(K^2 e^{-P_0/2})$. Evaluating at the center $u = x_0$ (where $w_{x_0}(x_0) = 1$) gives $|F_0(x_0) - J(x_0)| \le \|F_0 - J\|_{L^2(w_{x_0})} \le 2\sqrt{\sigma_w}\varepsilon + O(K e^{-P_0/4})$. Applying this to every integer Toeplitz entry $x_0 = u(a, b) = 2 s_0(a - b) + s_0$ ($0 \le a, b < M''$) contradicts $\operatorname{rank}(F_0) \le 2 K Q_{\rm cl}(2P+1) < M''$ and $\sigma_{\min}(T_{M''}) > 1/2$. $\square$

**Live 45-Digit `mpmath` Verification (`verify_nonresonant_chirps.py` Test 3):**
- **Test 3A (Patched $2^{1/4}$ Hermite Normalization & Cauchy Tail):** Exact $\|\phi_m\|_{L^2(\mathbb R)}^2 = 1.000000000000$ verified for $m = 0, 1, 4$; Cauchy tail verified up to $m = 50$ (`6.048e-674 <= 8.458e-484 <= 3.33e-368`).
- **Test 3B ($M_c = 10^{10}$ cancellation + $10^{-8}$-unseparated frequencies):** `||M_phi||_{L^2(w)}` decays cleanly as $U^{-1/2}$: `0.7484` ($U=128$) $\to$ `0.5334` ($U=256$) $\to$ `0.3575` ($U=512$); `||(sw * f_{1e10})_hat||_1`: `0.2804 -> 0.1983 -> 0.1402`.
- **Test 3C (Additive vs. LCM Expansion):** Primes $\{2, 3, 5, 7, 11\}$ give $48 \le \sum 2p = 56 \ll 2\prod p = 4620$ frequencies (exact span error **`2.47e-13`**); 12-prime chain has $s_{\min} = 0.3920$.
- **Test 3D (End-to-End Cluster Isolation & Strict Coarse Rank Check):** $(\|F_0 - 1\|^2 + \|F_1\|^2) / \|F - 1\|^2 = \mathbf{1.00787}$ (ideal `1.000`) and strict rank $2 K Q_{\rm cl}(2P+1) < \lfloor U''/2 \rfloor - 1$ passes cleanly.

---

### 3.3 Theorem 2B (2D Scope Narrowing & Retraction of Separate-$S_1$/$S_2$ Merge — Patched per `audit058.md` #3)

**Transparent Retraction per `audit058.md` #3:**
In the original `#058` version of Theorem 2B, we claimed that proving $|\langle F_{0, S_1}, F_\alpha \rangle| \le \delta \|F_{0, S_1}\| \|F_\alpha\|$ and $|\langle F_{0, S_2}, F_\alpha \rangle| \le \delta \|F_{0, S_2}\| \|F_\alpha\|$ *separately* for the two hybrid strips $F_{0, S_1}$ (wide in $u_1$, sharp in $u_2$) and $F_{0, S_2}$ (wide in $u_2$, sharp in $u_1$) implied orthogonality of $F_0 = F_{0, S_1} + F_{0, S_2}$ against $F_\alpha$ with norm $\|F_{0, S_1} + F_{0, S_2}\|$. **As Astra caught in `audit058.md` #3, that merge has two genuine gaps:**
1. **Joint $S_1 + S_2$ cancellation:** Under exponential cancellation $M_c = 2^{n^C}$, $F_{0, S_1}$ and $F_{0, S_2}$ can cancel arbitrarily strongly on overlapping bands so that $\|F_{0, S_1}\| + \|F_{0, S_2}\| \gg \|F_{0, S_1} + F_{0, S_2}\|$; separate inner-product bounds only control $\|F_{0, S_1}\| + \|F_{0, S_2}\|$, NOT $\|F_{0, S_1} + F_{0, S_2}\|$.
2. **Pre-demodulation chirp bandwidth & uncontrolled diagonal phases:** A rational quadratic carrier is NOT narrow-band prior to demodulation — e.g., on an odd prime $l = 17$, $e(k^2/17)$ has **all 17 DFT modes flat at magnitude $\sqrt{17} \approx 4.123$**, collapsing to **1 mode** only after demodulating by $e(-k^2/17)$ (verified in Test 4A regression!). Similarly, $e(xy/l)$ shifts frequency bands row-by-row, and uncontrolled diagonal phases along a wide axis invalidate counting linear-frequency hits of $B_{12} u_2$ alone.

**Exact Unconditional Scope Retained in Theorem 2B (Patched):**
1. **Wide Demodulated 2D Clusters (Unconditional):** Suppose at scale $(h_1, h_2)$ all surviving non-matching atoms are **wide on both axes** ($R_i\sqrt{A_{ii}} < \eta$ for $i = 1, 2$), partition into clusters $\mathcal C_0, \dots, \mathcal C_m$ with $|\theta_{r,ij} - B^{(\alpha)}_{ij} - p_{r,ij}/q_{r,ij}| \le 1/U^2$ ($q_{r,ij} \le Q_{\rm cl}$), and every distinct pair $\alpha \ne \beta$ has at least one entry of $\Delta B = B^{(\alpha)} - B^{(\beta)}$ minor-arc at parameter $Q_{\rm sep}$ on the sub-window $[0, 2s_0-1]^2$. **Demodulating each cluster sum $F_\alpha$ by its center carrier $e^{-i\pi u^T B^{(\alpha)} u}$ BEFORE applying 2D Parseval** (as in Theorem 2A) yields pairwise orthogonality via the 2D bilinear Weyl bound (if $\Delta B_{12}$ is minor-arc, Test 4A: `0.06897 -> 0.03779 -> 0.01697`) or 1D diagonal Weyl along axis 1 or 2 (if $\Delta B_{11}$ or $\Delta B_{22}$ is minor-arc, Test 4C: `0.4852 -> 0.3762 -> 0.2668`).
2. **Individual-Strip Sharp-Edge Lemma & Case-3 Irrational-$B_{11}$ Rank Collapse (Unconditional Structural Facts):**
   - For a *single* non-cancelling resonant strip $F_{0, S_1}$ (demodulated wide in $u_1$, arbitrary sharp profile in $u_2$) against a wide cross-chirp cluster with nonresonant $B_{12}$, $|\langle F_{0,S_1}, F_\alpha \rangle| \le O(\sqrt{N_{\rm lin}/Q_{\rm sep}})\|F_{0,S_1}\|\|F_\alpha\|$ (verified in Test 4B against a delta spike `0.4330 -> 0.1531` and optimal arbitrary $u_2$-profile `0.6015 -> 0.2087`).
   - **Case 3 (Irrational $B_{11}$, Resonant $B_{12}, B_{22}$, Wide Axis 2):** Even with completely arbitrary irrational $B_{11} = \sqrt{2}$, a wide-axis-2 atom collapses on the $U^2 \times U^2$ difference matrix to numerical rank $\le 2 Q_{\rm cl}^2(2P+1) U \ll U^2$ along axis 2 (verified in Test 4D: exact $256 \times 256$ SVD rank `48/256` at $B_{22}=0$ and `96/256` at $B_{22}=1/2$).
3. **Full Hybrid $S_1 + S_2$ + Arbitrary PSD Envelope Resolution (Credit to Astra `clusters.md`):**
   - The full resolution of **joint $S_1 + S_2$ cancellation**, **arbitrary PSD envelopes (sharp, hybrid, sheared)**, **uncontrolled diagonal phases**, and **original-grid (non-downsampled) phase clustering** in arbitrary fixed dimension $d \ge 1$ is rigorously achieved by Astra's [clusters.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/clusters.md) — which localizes around a chosen point $x^*$ so that *all* surviving envelopes become slow on $x^* + \prod [-m_i, m_i]$, demodulates each entire cluster sum before Parseval (§3), and uses Cauchy + cross-differencing to eliminate arbitrary diagonal phases on one axis (§4). We independently audited `clusters.md` and confirmed **`VERIFIED SOUND`** in [audit_069_clusters.md](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_069_clusters.md).

---

## Section 4: Structural Analysis of Astra `smooth_chirps.md` (`#054`) — Half-Grid Zero Counterexample & Exact Worst-Carrier Parseval Wall (Patched per `audit058.md` #4–#5)

In `#054` ([smooth_chirps.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/factor/smooth_chirps.md)), Astra proved $K = \Omega((n/\log n)^2)$ for completely unrestricted 2D real quadratic phases up to $M_c \le L^{10^{-6}}$ via unequal smoothing widths $w_x \gg w_y$ and compact weights $g(v) = (1 - v^2)_+^n$.

Can oblivious fixed-weight term-by-term inversion be pushed to $M_c = L^C$ or $M_c = 2^{n^C}$?

### 4.1 Retraction of the False $\lambda$-Uniform Claim & Exact Half-Grid Zero Counterexample (`audit058.md` #4)
In the original `#058` report, §4 claimed $|\mathbb E_{g_n}[e(\frac{1}{2}\phi u^2 + \lambda u)]| = \Theta(n^{1/4}/\sqrt{w})$ uniformly in $\lambda$. **That $\lambda$-uniform statement is FALSE** (`audit058.md` #4):
- Take ANY even symmetric finite weight $g(u) = g(-u)$ on a half-integer grid $u \in \{\pm\frac{1}{2}, \pm\frac{3}{2}, \dots, \pm(m - \frac{1}{2})\}$ (equivalently, an integer grid with window center $1/2$, expanding the phase in $u - 1/2$ as an allowed quadratic + linear phase), ANY irrational $\alpha \in \mathbb R$, and linear frequency $\lambda = 1/2$.
- Pairing $u$ and $-u$ yields $g(u) e(\frac{1}{2}\alpha u^2) \cdot 2\cos(\pi u) = 0$ **identically** because $u \in \mathbb Z + \frac{1}{2}$!
- **Verified live in Test 5A:** for $\alpha = \phi$ and $\lambda = 1/2$, $|\mathbb E_g[e(\frac{1}{2}\phi u^2 + \frac{1}{2} u)]| = `4.62e-16`$ ($m=17$), `3.06e-15` ($m=65$), `7.07e-15` ($m=129$) — **exact zero**! The presence of individual Fresnel stationary points does NOT prevent exact cancellation among them.

### 4.2 Corrected Theorem — Exact Worst-Carrier Parseval Wall (`audit058.md` #5)
What IS unconditionally true — and cleanly explains why oblivious fixed-weight term-by-term inversion hits a wall at $M_c \gtrsim \sqrt{W_1 W_2 / n} \le L$ — is Astra's **Worst-Carrier Parseval Identity**:

> **Proposition (Worst-Carrier Parseval Lower Bound for Oblivious Fixed Weights).** Let $w = (w_j)$ be ANY finitely supported normalized weights on $\mathbb Z^d$ (or $(\mathbb Z + \frac{1}{2})^d$) with $\sum_j w_j = 1$, and fix ANY real quadratic phase $Q(j)$. By exact orthogonality of the linear carriers $e(\lambda \cdot j)$ over $\lambda \in [0, 1]^d$:
> $$\int_{[0, 1]^d} \left|\sum_j w_j\, e\big(Q(j) + \lambda \cdot j\big)\right|^2 d\lambda \;=\; \sum_j |w_j|^2 \;=\; \|w\|_2^2.$$
> Consequently, there **ALWAYS exists a linear carrier $\lambda^* \in [0, 1]^d$** such that
> $$\left|\sum_j w_j\, e\big(Q(j) + \lambda^* \cdot j\big)\right| \;\ge\; \|w\|_2.$$
> For normalized compact weights $w_j \propto (1 - (j/W)^2)_+^n$ ($W \gg \sqrt{n}$), comparing the interior $|j| \le W/(2\sqrt{n})$ with the global Gaussian envelope $e^{-n(j/W)^2}$ yields **$\|w\|_2 \asymp n^{1/4}/\sqrt{W}$** in 1D and **$\|w\|_2 \asymp \sqrt{n/(W_1 W_2)}$** for 2D product weights.

**Exact Scope & Structural Implication:**
1. **Polynomial denominator blowup in `smooth_chirps.md` §2:** Discarding nonresonant atoms term-by-term requires $M_c \epsilon \ll (UV)^{-1}$ and $d = \operatorname{poly}(M_c) \ll w_x \le L^{1/2}$, confining `smooth_chirps.md` §2 to $M_c \le L^{c_0}$ ($c_0 < 1/4$).
2. **Oblivious worst-carrier wall at $M_c \gtrsim 1/\|w\|_2 \asymp \sqrt{W_1 W_2 / n} \le L$:** Any oblivious fixed-weight term-by-term test that demands $|\mathbb E_w[\psi]| \ll 1/M_c$ uniformly across all linear carriers $\lambda$ fails once $M_c \ge 1/\|w\|_2$.
3. **Honest qualification (`audit058.md` #5):** This is a lower bound on the **supremum over $\lambda$** for a fixed oblivious weight $w$; it does NOT give a uniform lower bound for every individual $\lambda$, and does NOT rule out weights chosen adaptively after observing the phase or joint multi-atom cancellation.

**Live Verification (`verify_nonresonant_chirps.py` Test 5B, $n_{\rm ord} = 12$):**

| Grid & Compact Weight | Exact $\|w\|_2$ | Parseval RMS Err | $\sup_\lambda \|\mathbb E_w[e(Q+\lambda\cdot j)]\|$ | Scaling Check / Oblivious Wall $1/\|w\|_2$ |
|---|---:|---:|---:|---|
| 1D $W = 64$ | `0.15032` | `2.8e-17` | `0.18779` ($\ge \|w\|_2$) | $\|w\|_2\sqrt{W}/n^{1/4} = 0.646$ (§4 res `2.47e-12`) |
| 1D $W = 256$ | `0.07516` | `0.0e+00` | `0.09483` ($\ge \|w\|_2$) | $\|w\|_2\sqrt{W}/n^{1/4} = 0.646$ (§4 res `2.18e-16`) |
| 1D $W = 1024$ | `0.03758` | `0.0e+00` | `0.04831` ($\ge \|w\|_2$) | $\|w\|_2\sqrt{W}/n^{1/4} = 0.646$ (§4 res `5.21e-16`) |
| 2D $(64, 32)$ | `0.03196` | exact | `0.05107` ($\ge \|w\|_2$) | $M_{\rm wall} = 1/\|w\|_2 \le \mathbf{31.3}$ |
| 2D $(128, 64)$ | `0.01598` | exact | `0.02707` ($\ge \|w\|_2$) | $M_{\rm wall} = 1/\|w\|_2 \le \mathbf{62.6}$ |
| 2D $(256, 128)$ | `0.00799` | exact | `0.01291` ($\ge \|w\|_2$) | $M_{\rm wall} = 1/\|w\|_2 \le \mathbf{125.2}$ |

By contrast, exact matrix rank (Theorem 1), Parseval subspace orthogonality on already-cancelled clusters (Patched Theorems 2A & 2B), and Astra's localized cluster demodulation (`clusters.md`) **never** rely on term-by-term oblivious averaging, scaling all the way to **super-exponential $M_c = 2^{n^C}$**!

---

## Section 5: Complete Frontier B1 Landscape & Exact Remaining Open Corner

Combining Astra (`hybrid.md`, `unrestricted.md`, `smooth_chirps.md`, `clusters.md`) and Neon (Front 3 `#038` + Patched Round-3 Theorems 1, 2A, 2B), here is the complete, audited status map for explicit 2D (and fixed-$d$) non-diagonal complex Gaussian decompositions of $\mathbf 1_{[1, L]^d}$:

| Regime of $(A_r, B_r, M_c)$ | Best Lower Bound | Source & Audit Status |
|---|---|---|
| Bounded chirp ratio $\gamma_r = O(1)$ (real, rotated, shearlets, curvelets) | $\sum |c_r| \ge \Omega((\log L)^2)$ | Neon Front 3 Thm 2A (`#038`, audited PASS) |
| **Completely unrestricted** arbitrary irrational chirps, exponential cancellation **$M_c \le L^{10^{-6}} = 2^{10^{-6} n}$** | **$K = \Omega((n / \log n)^2)$** | Astra `smooth_chirps.md` (`#054`) |
| Arbitrary hybrid sharp/weak $A_r$, **super-exponential $M_c \le 2^{n^C}$**, polylog denom $q_{ij} \le n^C$ | $K = \Omega((n / \log n)^d)$ | Astra `hybrid.md` (`#048`) |
| Arbitrary hybrid sharp/weak $A_r$, **super-exponential $M_c \le 2^{n^C}$**, **subexponential denom $q_{ij} \le Q$** | $K = \Omega(n^{(1-\epsilon_0)d})$ (fixed $\epsilon_0$); **$K = n^{d - o(1)}$** ($Q = 2^{n^{o(1)}}$) | **Neon Round-3 Thm 1** (Patched per `audit058.md`) |
| **Genuinely irrational chirps + super-exponential $M_c \le 2^{n^C}$**, 1D separated clusters / 2D wide demodulated clusters ($|\text{res}| \le 1/U^2$, sub-window separation) | $K = \Omega(n^{1-\epsilon_0})$ ($d=1$), $K = \Omega(n^{2 - 2\epsilon_0})$ ($d=2$) | **Neon Round-3 Thms 2A & 2B** (Patched per `audit058.md`) |
| **Arbitrary fixed $d \ge 1$, arbitrary PSD envelopes (sharp/hybrid/sheared), $M_c \le 2^{n^C}$**, on $S$ original-grid $(Q, Q^D)$-separated scale tuples | **$K \gg S / (\log Q)^d$** (rules out $o(n^d)$ whenever $S = \Omega(n^d), Q = \operatorname{poly}(n)$) | **Astra `clusters.md` (`#069`)** (Neon audit: **`VERIFIED SOUND`**) |
| **Exact Residual Unproved Corner:** *Simultaneously* (i) **$M_c > L^{10^{-6}}$** (beyond term-by-term `smooth_chirps.md`), (ii) $q_{ij} > 2^{n^{o(1)}}$, AND (iii) **non-clusterable chains of small-denominator rational shifts** lacking a $(Q, Q^D)$ separation gap across $\Omega(n^d)$ original-grid scales | Open theoretically; **empirically blocked** even at $M_c = 1.71 \times 10^{12} \approx L^{13.5}$ (`Linf = 1.10–1.18`, Test 1) | Purely technical edge case (zero evidence of breaking $c = 2.0$) |
