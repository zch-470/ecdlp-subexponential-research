# Round-4 Direction 1 Report: Attacking the Greedy $\frac{1}{2}\log_2 n$ Modular-Squares Barrier toward $t = o(\log n / \log\log n)$

**Author:** Neon Track 2B / Round-4 Number-Theory Researcher  
**Date:** 2026-12-17  
**Executable Verification:** [verify_sublog_squares.py](file:///f:/workspace/ecdlp-research/collab/neon/round4_dir1_sublog_squares/verify_sublog_squares.py) (pure Python 3 stdlib, zero imports from `collab/astra/`, **all 4 suites PASS, `EXIT=0`**).  
**Related Astra Context (read-only):** `automata.md`, `fixed_kernel.md`, `goldbach.md`, `gram.md`, `pell.md`, `reverse.md`, `reverse_depth.md`, `springer.md`, `residue.md`, and `stream.md`.

---

## Executive Verdict

Following our Round-3 Variable-$J$ upgrade (`#057`) and Astra's strict-$D_*$-space streaming proof (`#069`/`#071`, `residue.md` + `stream.md`), general all-characteristic unknown-order ECDLP achieves **deterministic worst-case single-tape $L_q[1/2, 2.0]$ time and $D_* = 2^{O(\sqrt{n})}$ working bits** whenever an arbitrary unfactored $n$-bit odd integer $M$ admits a deterministic $2^{o(X_n)}$-time, $D_*$-space algorithm outputting **$t = o(\log n / \log\log n)$ integers** with $x_1^2 + \dots + x_t^2 \equiv -1 \pmod M$ (or a proper factor of $M$). Classical greedy square subtraction stops at $t = \frac{1}{2}\log_2 n + O(1)$ — a single $\log\log n$ factor away.

> **Headline Verdict: `NO UNCONDITIONAL WORST-CASE BREAKTHROUGH TO o(log n / log log n)` across lattice/LLL, composition-algebra, polynomial-SOS/Pourchet, cyclotomic, real-quadratic-infrastructure, and small-multiplier paradigms — WITH ONE NEW POSITIVE CONSTRUCTION AT FIXED $G = 16$ (`Theorem 2A`) AND FOUR SHARP OBSTRUCTION THEOREMS (`Theorems 1, 2B, 3, 4`).**
> 1. **NEW Positive Construction (`Theorem 2A` — Non-Associative Coxeter Octonion Multiplier-Stripping & 3-Stage $G=16$ Descent $M \to M^{1/16384}$):** Even though Coxeter's integral octonions $\mathcal{O}_{\rm Cox}$ (a closed maximal order isometric to $\frac{1}{\sqrt{2}} E_8$, verified against Kirmse's non-closed lattice) are **non-associative**, we give an exact, deterministic prime-by-prime **Octonion Multiplier-Stripping** algorithm ($X \mapsto Q\overline{R} + k_1$ using only distributivity, $E_8$ covering radius $\mu^2 = 1/2$, and exact norm multiplicativity!) plus a computer-verified **Universal 2-Unit Integralization Lemma** (all **4,096/4,096** mod-4 classes of $2\mathcal{O}_{\rm Cox}/4\mathbb{Z}^8$ map into $\mathbb{Z}^8$ via $\le 2$ of the 240 units!). Combining Hurwitz dim-4 stripping inside Octonion dim-8 stripping yields a deterministic **3-stage fixed-$G = 16$ descent** ($M \to M^{1/256} \to M^{1/4096} \to M^{1/16384}$) with three independent multipliers $(k_1, k_2, k_3)$ and zero division by $R_8$ or $R_4'$ — solving 512-, 2048-, and **8192-bit Blum semiprimes at $k_1 = 1$** in $< 1$ second!
> 2. **Obstruction 1 — Lattice, Coppersmith & Linearized-LLL Walls (`Theorem 1`):** Matrix negative similarities $R^\top R \equiv -I_m \pmod M$ and primitive isotropic vectors $b \cdot b \equiv 0 \pmod M$ are equivalent to scalar sums of squares up to factor $< 2$. Multivariate Coppersmith / Howgrave-Graham on $\sum_{i=1}^t x_i^2 + 1 \equiv 0 \pmod M$ hits exact root threshold **$X < M^{1/(2t)} \ll M^{1/2}$**. Linearized-LLL perturbations yield $M^{1/(t+1)}$ (equal scale, strictly worse than greedy $M^{1/2^t}$ for all $t \ge 2$), $M^{2/(t+2)}$ (variable $k$ inside LLL, where $K$ cancels identically), and exact **lock-in $\delta_1 = \dots = \delta_{t-1} = 0$** around greedy squares; even improving $t = 2$ beyond $M^{1/4}$ for all $M$ is the 80-year-old Bambah–Chowla (1947) open problem.
> 3. **Obstruction 2 — Dimension-16 Composition Wall (`Theorem 2B`):** Octonion stripping is the **exact algebraic ceiling**: at $d \ge 16$, Hurwitz's 1898 theorem rules out bilinear norm-multiplicativity (sedenions have explicit zero divisors $(e_3+e_{10})(e_6-e_{15}) = 0$; Pfister rational composition incurs growing denominators), AND independently Minkowski–Rogers sphere-covering volume forces **$\mu(\Lambda)^2 \ge 1.1982 > 1$** for **every** covolume-1 lattice in $\mathbb{R}^{16}$ ($\sim d/(2\pi e) \to \infty$), breaking norm-Euclidean contraction. Moreover, even a free all-dimension stripping oracle preserves base-2 exponent halving $2^{-t}$ per square.
> 4. **Obstruction 3 — Polynomial SOS / Pourchet, Cyclotomic Splitting, & Gauss Infrastructure (`Theorem 3`):** Writing $M = P(B) = \sum_{j=0}^m d_j B^{2j} > 0$ admits Pourchet's 5-square polynomial identity $Q^2 P(X) = \sum_{i=1}^5 A_i(X)^2$, but (a) real-root rounding at denominator $Q = 2^L$ leaves residual $\Omega(\sqrt{Q^2 M})$, (b) deterministic interior SPD Gram/Cholesky yields rank $m + 1$ with non-square rational pivots $\delta_i$ of $\Omega(m^2)$-bit height, and (c) exact Hasse–Minkowski over $K = \mathbb{Q}[X]/(P)$ requires maximal-order / discriminant squarefree-part factoring of $\Delta(P)$. Splitting cyclotomic $\Phi_r(Z)$ ($r \equiv 3\bmod 4$) into odd-degree factors (to feed `springer.md` + `goldbach.md`) is **equivalent to extracting $\sqrt{-r} \pmod M$** (which already gives 3–4 modular squares directly!). Indefinite binary quadratic forms ($b^2 + 4ac = 4M$) hit the real-quadratic regulator wall of $\mathbb{Q}(\sqrt{M})$.
> 5. **Obstruction 4 — Small-Multiplier Scanning Floor (`Theorem 4`):** Even scanning $K = 2^{o(X_n)}$ independent multipliers (even under an optimistic $1/K$ best-case heuristic!) shaves at most $o(\sqrt{n\log n})$ bits from $n/2^t$, leaving $t \ge \left(\frac{1}{2} - o(1)\right)\log_2 n - \frac{1}{2}\log_2\log_2 n = \omega(\log n / \log\log n)$.

*(Scope note: Theorems 1, 2B, 3, and 4 establish exact quantitative obstructions inside each named algebraic, lattice, polynomial, and analytic paradigm; they do not claim an unconditional Turing-machine lower bound against arbitrary deterministic algorithms.)*

---

## 1. Theorem 1 — Similarity Equivalence, Coppersmith $M^{1/(2t)}$, & Linearized-LLL Walls

### 1.1 Equivalence of Negative Similarities, Primitive Isotropic Vectors, & Scalar Squares (`Theorem 1A`)

**Theorem 1A.** *For every odd integer $M > 1$:*
1. *If $R \in M_m(\mathbb{Z}/M\mathbb{Z})$ satisfies $R^\top R \equiv -I_m \pmod M$, its first column gives $t = m$ integers with $x_1^2 + \dots + x_m^2 \equiv -1 \pmod M$.*
2. *If $b = (b_1, \dots, b_G) \in (\mathbb{Z}/M\mathbb{Z})^G$ satisfies $b \cdot b \equiv 0 \pmod M$ and $\gcd(b_1, \dots, b_G, M) = 1$, then either some $1 < \gcd(b_j, M) < M$ yields a proper factor of $M$, or dividing by a unit coordinate $b_j$ yields $t \le G - 1$ integers summing to $-1 \pmod M$.*
3. *Conversely, $t$ scalars summing to $-1 \pmod M$ yield an $m \times m$ negative similarity with $m = 2^{\lceil\log_2(t+1)\rceil} < 2(t+1)$ in $\operatorname{poly}(t, \log M)$ time via Pfister composition (`recovery.md` §2).*

Thus passing from scalar sums of squares to general $m \times m$ orthogonal negative similarities or half-rank isotropic subspaces $W = W^\perp \subset (\mathbb{Z}/M\mathbb{Z})^G$ cannot improve the $o(\log n / \log\log n)$ threshold by more than a constant factor $< 2$.

### 1.2 Coppersmith / Howgrave-Graham & Linearized-LLL Perturbation Bounds (`Theorem 1B`)

**Theorem 1B.** *Consider solving $x_1^2 + \dots + x_t^2 + 1 \equiv 0 \pmod M$ (or minimizing $R = kM - \sum_{i=1}^t x_i^2 \ge 0$) via lattice reduction:*
1. **Multivariate Coppersmith Threshold:** *For $f(x_1, \dots, x_t) = \sum_{i=1}^t x_i^2 + 1 \equiv 0 \pmod M$ in the equal box $|x_i| \le X$, let $\Lambda_{t, m}$ be the Howgrave-Graham shift lattice on the degree-$2m$ simplex $\Delta_t(2m) = \{e \in \mathbb{Z}_{\ge 0}^t : \sum e_i \le 2m\}$ with $g_e(x) = M^{m - \lfloor e_1/2\rfloor} x_1^{e_1 \bmod 2} x_2^{e_2}\cdots x_t^{e_t} f(x)^{\lfloor e_1/2\rfloor}$. As $m \to \infty$, averaging over the simplex $\sum_{i=1}^t u_i \le 2$ gives $\mathbb{E}[\sum u_i] = \frac{2t}{t+1}$ and $\mathbb{E}[1 - u_1/2] = \frac{t}{t+1}$, yielding the exact determinant threshold*
   $$X^{\frac{2t}{t+1}} < M^{\frac{1}{t+1}} \quad\Longleftrightarrow\quad X < M^{\frac{1}{2t}}.$$
   *Since every integer solution to $\sum_{i=1}^t x_i^2 + 1 = kM \ge M$ satisfies $\max_i |x_i| \ge \sqrt{(M-1)/t} = M^{1/2 - o(1)}$, Coppersmith falls short by a factor of $M^{\frac{1}{2} - \frac{1}{2t}}$ for every $t \ge 2$ (verified numerically in Suite 1B: ratios `0.235, 0.1536, 0.1054` for $t = 2, 3, 4$). Shifting $x_1 = \lfloor\sqrt{M}\rfloor + y_1$ merely turns $x_2^2 + \dots + x_t^2 = R_1 - 1$ into the identical integer problem on $R_1 \approx M^{1/2}$.*
2. **Equal-Scale & Variable-$k$ Linearized-LLL Walls:** *Perturbing $x_i = a_i + \delta_i$ ($|\delta_i| \le B$) and $k = k_0 + \Delta k$ ($|\Delta k| \le K$) yields $R_{\rm new} = R_0 + (\Delta k)M - 2\sum_{i=1}^t a_i \delta_i - \sum_{i=1}^t \delta_i^2$. Balancing the Minkowski linear residual against the quadratic error $\sum \delta_i^2 \asymp B^2$ gives:*
   - *Fixed $k = 1$, equal scale $a_i \asymp \sqrt{M/t}$:* $|\Delta_{\rm lin}| \asymp \frac{B\sqrt{M}}{B^t} = B^2 \implies B \asymp M^{\frac{1}{2(t+1)}}$ and **$R_{\rm new} \asymp M^{\frac{1}{t+1}}$** — strictly worse than greedy $M^{1/2^t}$ for every $t \ge 2$ (Suite 1C live 3D LLL+Babai on $M \approx 2^{60}$ gives $\log_2 R_{\rm LLL} = 13.2$ vs. greedy $\log_2 R_3 = 6.1$).
   - *Variable multiplier $\Delta k \in [-K, K]$ inside LLL:* The range widens to $KM$ while the lattice count multiplies by $K$, so **$K$ cancels identically**: $|\Delta_{\rm lin}| \asymp \frac{KM}{K B^t} = \frac{M}{B^t} = B^2 \implies R_{\rm new} \asymp \mathbf{M^{\frac{2}{t+2}}}$ (even worse than $M^{\frac{1}{t+1}}$).
3. **Greedy-Perturbation Lock-In:** *Perturbing around greedy squares $a_i \asymp M^{1/2^i}$ ($i = 1, \dots, t$) to obtain $R_{\rm new} < R_t \asymp M^{1/2^t}$ requires $|\delta_j| \le \sqrt{R_{\rm new}} \le M^{1/2^{t+1}}$. Then for every $i \le t - 1$,*
   $$2\sum_{j = i+1}^t a_j |\delta_j| \;\lesssim\; 2 t\, M^{\frac{1}{2^{i+1}} + \frac{1}{2^{t+1}}} \;\ll\; 2 M^{\frac{1}{2^i}} \;\approx\; 2 a_i,$$
   *so any $\delta_i \ne 0$ ($i \le t - 1$) cannot be cancelled by all subsequent terms combined, inductively forcing $\delta_1 = \dots = \delta_{t-1} = 0$ (verified on 256-bit $M$ in Suite 1D).*
4. **Bambah–Chowla Barrier & Sign-Locking:** *Even non-constructively improving $R_2 = M - x_1^2 - x_2^2$ below $M^{1/4 - \varepsilon}$ for all $M$ is the 80-year-old Bambah–Chowla (1947) open problem. Using signed rounding $x_1 = \lceil\sqrt{M}\rceil$ produces $x_1^2 - M = R_1 > 0$, flipping the sign of the modular congruence to $+1 \pmod M$ rather than $-1 \pmod M$.*

---

## 2. Theorem 2 — Positive Breakthrough at Fixed $G = 16$ (Non-Associative Octonion Stripping) & Exact $d \ge 16$ Composition Wall

### 2.1 Positive Construction: Non-Associative Octonion Multiplier-Stripping & 3-Stage $G = 16$ Descent (`Theorem 2A`)

Let $\mathcal{O}$ be the standard Cayley–Dickson octonions with Fano multiplication lines $(1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)$, and let $\mathcal{H}_8^{(7)} \subset \mathbb{F}_2^8$ be the 16-word extended Hamming $[8, 4, 4]$ code obtained by taking the span of the Fano quadruples $\{0, a, b, c\}$ and swapping coordinate $0$ with coordinate $7$ (Coxeter 1946; Conway–Smith Ch. 9). Define **Coxeter's integral octonions**
$$\mathcal{O}_{\rm Cox} := \left\{\frac{1}{2} v : v \in \mathbb{Z}^8,\; v \bmod 2 \in \mathcal{H}_8^{(7)}\right\} \subset \frac{1}{2}\mathbb{Z}^8.$$
As verified in Suite 2A, Kirmse's unswapped code (`swap=None`) is **not** closed under multiplication, whereas $\mathcal{O}_{\rm Cox}$ is **100% multiplicatively closed**, isometric to $\frac{1}{\sqrt{2}} E_8$, has integral norm $N(x) = \sum_{i=0}^7 x_i^2 \in \mathbb{Z}_{\ge 0}$, integral bilinear pairing $\langle x, y \rangle = N(x+y) - N(x) - N(y) \in \mathbb{Z}$, exactly **240 norm-1 units**, and exact **covering radius $\mu(\mathcal{O}_{\rm Cox})^2 = \frac{1}{2}$**!

**Theorem 2A (Exact Non-Associative Octonion Multiplier-Stripping & 2-Unit Integralization).**
1. ***Non-Associative Prime Stripping (Zero Associativity Required):*** *Let $X \in \mathcal{O}_{\rm Cox}$ satisfy $N(X) = p r$ for a prime $p$ and integer $r \ge 1$ (allowing $p \mid r$!). Repeat with $k \leftarrow p$, $X_{\rm cur} \leftarrow X$ while $k > 1$:*
   - *Compute the nearest lattice point $Q = \operatorname{round}_{\mathcal{O}_{\rm Cox}}(X_{\rm cur}/k)$ (16 coset checks, $O(1)$ operations) and $R := X_{\rm cur} - k Q$. Because $\mu^2 = 1/2$ and $\langle X_{\rm cur}, Q \rangle \in \mathbb{Z}$, we have $k \mid N(R)$ and $k_1 := N(R)/k \le \lfloor k/2 \rfloor$.*
   - *If $k_1 = 0$: then $X_{\rm cur} = k Q \implies k \mid r$ and $N(Q) = r / k$. Multiply $Q$ by any 4-square representation $U_k \in \mathbb{Z}^4 \hookrightarrow \mathcal{O}_{\rm Cox}$ of $k \le p$ to immediately obtain $N(Q U_k) = r$ and halt.*
   - *If $k_1 > 0$: set $X_{\rm next} := Q \overline{R} + k_1 \in \mathcal{O}_{\rm Cox}$. By **distributivity and $k \in \mathbb{Z}$ alone** (no associativity needed!), $k X_{\rm next} = (X_{\rm cur} - R)\overline{R} + N(R) = X_{\rm cur} \overline{R}$; taking exact multiplicative norms yields $N(X_{\rm next}) = k_1 r$ with $k_1 \le \lfloor k/2 \rfloor$.*
   *After at most $\lceil\log_2 p\rceil$ steps, we obtain $A \in \mathcal{O}_{\rm Cox}$ with $N(A) = r$.*
2. ***Universal 2-Unit Integralization Lemma (Computer-Proved Exhaustively):*** *For **every** $A \in \mathcal{O}_{\rm Cox}$, there exist at most **two** units $u_1, u_2 \in \mathcal{O}_{\rm Cox}^\times$ ($N(u_1) = N(u_2) = 1$) such that $u_2(u_1 A) \in \mathbb{Z}^8$, giving an exact integral 8-square representation $\sum_{i=0}^7 a_i^2 = N(A)$ over $\mathbb{Z}$.* *(Proof: membership in $\mathbb{Z}^8$ depends only on $2A \bmod 4$, and Suite 2B exhaustively verifies all **4,096/4,096** classes of $2\mathcal{O}_{\rm Cox} / 4\mathbb{Z}^8$.)*
3. ***Corollary — Deterministic 3-Stage Fixed-$G = 16$ Descent ($M \to M^{1/16384}$):*** *Applying 8 greedy squares to $k_1 M = N_8(B) + R_8$ ($R_8 \lesssim M^{1/256}$), 4 greedy squares to $k_2 R_8 = N_4(C) + R_4'$ ($R_4' \lesssim M^{1/4096}$), and 2 greedy squares to $k_3 R_4' = c_1^2 + c_2^2 + R''$ ($R'' \lesssim (k_3^{64} k_2^{16} k_1 M)^{1/16384}$), whenever $R'' = u^2 + v^2$ we strip $k_3$ by Hurwitz dim-4, pair $(C, A_4)$, strip $k_2$ by **Octonion dim-8** + 2-unit integralization, and pair $(B, A_8)$ to obtain an exact 16-square identity $N_8(A_8) + N_8(B) = k_1 M$ with **zero division by $R_8$ or $R_4'$** and three independent multipliers $(k_1, k_2, k_3)$. Verified in Suite 2C–2D across 217/217 random strippings (120 non-coprime + forced $k_1 = 0$ imprimitive cases) and solving **512-, 2048-, and 8192-bit Blum semiprimes at $k_1 = 1$** deterministically in $< 1$ second!*

### 2.2 Exact Dimension-16 Ceiling & Base-2 Conservation (`Theorem 2B`)

**Theorem 2B.** *Composition-algebra multiplier stripping hits an exact wall at $d = 16$ and cannot break $t = \frac{1}{2}\log_2 n$:*
1. **Hurwitz + Minkowski–Rogers Covering-Radius Wall ($d \ge 16$):** *By Hurwitz's theorem (1898), no bilinear norm-multiplicative algebra exists beyond $d = 8$ (Suite 3B verifies the explicit sedenion zero-divisor pair $(e_3 + e_{10})(e_6 - e_{15}) = 0$ of norms $2, 2$); Pfister rational composition introduces growing denominators $N_{d/2}(R_{\rm half})$ breaking integer descent. Independently, by Minkowski–Rogers sphere-covering volume, **every** covolume-1 lattice $\Lambda \subset \mathbb{R}^d$ has covering radius*
   $$\mu(\Lambda)^2 \;\ge\; \mu_{\min}(d)^2 := \left(\frac{\Gamma(d/2 + 1)}{\pi^{d/2}}\right)^{2/d} \;\sim\; \frac{d}{2\pi e}.$$
   *For $d \in \{2, 4, 8\}$, $\mu_{\min}(d)^2 = 0.3183, 0.4502, 0.7045 < 1$ (permitting $\mu^2 = 1/2$ in $D_4^*, E_8$); for **every $d \ge 16$**, $\mu_{\min}(d)^2 > 1$ ($\mu_{\min}(16)^2 = \mathbf{1.1982}$, $\mu_{\min}(32)^2 = 2.1647$, $\mu_{\min}(64)^2 = 4.0713$, Suite 3A), breaking norm-Euclidean contraction $k_1 \le \mu^2 k$ unconditionally!*
2. **Base-2 Exponent Conservation:** *Even if a hypothetical oracle provided free multiplier-stripping in every dimension $2^m$, inserting multipliers between greedy squares multiplies search diversity ($K_1 \cdots K_m$ vs. $\sum K_j$) without changing the factor-$2$ bit halving per square: $t$ squares still leave remainder $(M)^{1/2^{t-2}}$, forcing $t \ge \frac{1}{2}\log_2 n + O(1)$ to reach $2^{O(\sqrt{n})}$.*

---

## 3. Theorem 3 — Polynomial SOS / Pourchet, Cyclotomic Duality, & Gauss Infrastructure Obstructions

### 3.1 Polynomial SOS / Pourchet Obstruction (`Theorem 3A`)

Write any odd $M$ in base $B^2$ as $M = P(B)$ where $P(X) = \sum_{j=0}^m d_j X^{2j}$ ($0 \le d_j < B^2$, $d_0, d_m \ge 1$). Since $P(X) \ge 1 > 0$ on $\mathbb{R}$, **Pourchet's Theorem (1971)** guarantees an exact 5-square polynomial identity $Q^2 P(X) = \sum_{i=1}^5 A_i(X)^2$ in $\mathbb{Z}[X]$ (giving 4 modular squares mod $M$, or a factor of $M$, whenever $M \nmid Q$). However, all three computational pathways hit sharp barriers (complementing Astra's layered quadratic-quotient bound `gram.md` §2):
1. **Real-root rounding ($P = A_{\rm real}^2 + B_{\rm real}^2$):** Rounding $A_{\rm real}(B), B_{\rm real}(B)$ to denominator $Q = 2^L$ leaves residual $|Q^2 M - \widetilde{A}_0^2 - \widetilde{B}_0^2| = \Omega(\sqrt{Q^2 M})$ (Suite 4A verifies ratios `0.248, 0.461, 0.013, 0.486` across $L = 0, 5, 10, 20$), reproducing the single-square $M^{1/2}$ floor.
2. **Interior SPD Gram / Cholesky ($P(X) = v(X)^\top G v(X)$, $G = L D L^\top \succ 0$):** Deterministic poly-time SDP/rounding produces rank $m + 1$ ($\Theta(n)$ squares for $B=2$; $\Theta(\sqrt{n})$ for $B=2^{\sqrt{n}}$) AND yields non-square positive rational pivots $\delta_i \in \mathbb{Q}_{>0}$ of bit-length $\Omega(m^2)$ that themselves require 4-square decomposition (verified in Suite 4B: `4/3, 112/45, 97/100`).
3. **Exact Hasse–Minkowski / Pourchet over $K = \mathbb{Q}[X]/(P(X))$:** Finding $1 + \sum_{i=1}^4 c_i(X)^2 \equiv 0 \pmod{P(X)}$ constructively requires computing the maximal order $\mathcal{O}_K$ and splitting primes dividing $2\Delta(P)$ — polynomial-time equivalent to computing the squarefree part of the $O(n\log n)$-bit integer $\Delta(P)$ (Buchmann–Lenstra 1994).

### 3.2 Cyclotomic Odd-Degree Splitting Duality (`Theorem 3B` — Closing the `springer.md` + `goldbach.md` Crack)

Combining Astra's `goldbach.md`, `springer.md`, and `stream.md` yields $t = o(\log n / \log\log n)$ modular squares whenever we deterministically produce an odd-degree quotient algebra $R[Z]/F(Z)$ containing $u$ with $G_s(u) = 0$ and $\log_2 s = o(X_n \log n / \log\log n)$.

**Theorem 3B (Cyclotomic Splitting $\Longleftrightarrow$ Square-Root Extraction $\sqrt{-r} \pmod M$).** *Let $r$ be an odd prime. Because $\deg \Phi_r(Z) = r - 1$ is even, dropping $\Phi_r(Z)$ to an odd-degree factor over $\mathbb{Z}/M\mathbb{Z}$ requires splitting its unique quadratic subfield $\mathbb{Q}(\sqrt{(-1)^{(r-1)/2} r})$:*
- *For $r \equiv 3 \pmod 4$, $\Phi_r(Z) = F_+(Z) F_-(Z)$ over $\mathbb{Q}(\sqrt{-r})$ with $\deg F_\pm = (r-1)/2$ odd, and the trace coefficient of $F_+(Z) = \prod_{a \in Q_r}(Z - \zeta^a)$ satisfies $2\sum_{a \in Q_r} \zeta^a + 1 = g_r = \sqrt{-r}$ (exact Gauss sum!). Thus producing $F_+(Z) \bmod M$ **explicitly returns $\sqrt{-r} \pmod M$**, which already gives 3 squares (for $r \equiv 3 \pmod 8$, via Legendre $r = a^2+b^2+c^2$) or 4 squares summing to $-1 \pmod M$ directly (verified for $r \in \{3, 7, 11, 19, 23\}$ in Suite 4C).*
- *For $r \equiv 1 \pmod 4$, $4 \mid (r-1)$, so reaching an odd-degree factor over $\mathbb{Z}/M\mathbb{Z}$ requires solving a $2^k$-th root mod $M$ ($k \ge 2$), strictly harder than square root extraction.*

### 3.3 Indefinite Binary Quadratic Forms & Real Quadratic Infrastructure (`Theorem 3C`)

Representing $M = (b/2)^2 + ac$ via indefinite forms $ax^2 + bxy - cy^2$ of discriminant $+4M$ corresponds to negative-norm principal ideals in $\mathbb{Q}(\sqrt{M})$ (`pell.md`). Jumping directly to a small negative norm without stepping through $\Omega(\text{period})$ requires the regulator $R_M$, whose deterministic computation is equivalent to factoring $M$ (Schoof 1982; Buchmann–Williams).

---

## 4. Theorem 4 — Small-Multiplier Scanning Floor & Complete Landscape

**Theorem 4 (Base-2 Floor Under $K = 2^{o(X_n)}$ Multipliers).** *Suppose a deterministic algorithm tests $K \le 2^{X_n}$ multipliers $k$ (or $K_1 K_2 K_3 \le 2^{X_n}$ multi-stage combinations) using $t$ greedy squares, and suppose even optimistically that the minimum remainder beats the worst-case bound by a full factor of $K$, giving $\min_k R_t(k) \approx M^{1/2^t} / K$. Reaching the $2^{O(\sqrt{n})}$ trial-factorable threshold requires*
$$\frac{n}{2^t} - \log_2 K \;\le\; O(\sqrt{n}) \;\Longrightarrow\; t \;\ge\; \log_2\!\left(\frac{n}{\sqrt{n} + X_n}\right) = \frac{1}{2}\log_2 n - \frac{1}{2}\log_2\log_2 n - O(1) = \mathbf{\omega\!\left(\frac{\log n}{\log\log n}\right)}$$
*(verified in Suite 3C across $\log_2 n \in \{40, 80, 160, 320\}$: $t_{\min} = 17.13, 36.69, 76.23, 155.76$ vs. $\log_2 n / \log_2\log_2 n = 7.52, 12.65, 21.85, 38.45$).*

### Strategic Synthesis: Surviving Cracks vs. Sealed Paradigms

| Paradigm | Result for Arbitrary Unfactored $M$ | Best $t$ (or Remainder) Achieved | Obstruction / Status |
| :--- | :--- | :--- | :--- |
| Fixed / non-uniform bit automata (`automata.md`) | Sealed for bounded quotients | Width $\Omega(\log n / \log\log n)$ | State-rank lower bound |
| Layered real polynomial SOS (`gram.md`) | Sealed for $\deg_z Q \le 2$ | $R \ge 2\log_2(1 + D/2) = \Omega(\log n)$ | Exact Gram-rank bound |
| Adaptive $Q/S_8 \to C$ black-box (`reverse.md`, `reverse_depth.md`) | Sealed for fixed trees & shallow circuits | Depth $\Omega(n)$ | Sardari strong approximation + $\mathbb{Q}_2$ |
| Multivariate Coppersmith / Linearized LLL (**Theorem 1B**) | **Sealed** | $X < M^{1/(2t)}$; LLL $M^{1/(t+1)}$; greedy lock-in | Quadratic error vs. linear cancellation; Bambah–Chowla |
| **3-Stage Hurwitz + Coxeter Octonion Descent (Theorem 2A)** | **NEW POSITIVE (fixed $G = 16$)** | **$t = 16$ squares, $R'' \sim M^{1/16384}$, 3 multipliers** | Solves 8192-bit Blum semiprimes in $< 1$s; wall at $d = 16$ (**Thm 2B**: $\mu^2 > 1$, sedenions) |
| Polynomial SOS / Pourchet $M = P(B)$ (**Theorem 3A**) | **Sealed** across all 3 known methods | Real rounding $M^{1/2}$; SDP rank $m+1$ + pivots; $\Delta(P)$ | Equivalent to factoring / SOS on pivots or $\Delta(P)$ |
| Cyclotomic odd-degree splitting (**Theorem 3B**) | **Sealed** | Equivalent to $\sqrt{-r} \pmod M$ | Unique quadratic subfield of $\Phi_r$ |
| Small-multiplier $K = 2^{o(X_n)}$ greedy (**Theorem 4**) | **Sealed** | $t \ge (\frac{1}{2} - o(1))\log_2 n$ | $2^{-t}$ base-2 conservation |

**Sole Surviving Pure-Number-Theory Cracks:**
1. **Non-greedy multi-square approximation beating $2^{-t}$ exponent decay** (e.g., an algebraic or analytic construction breaking Bambah–Chowla's $1/4$ barrier constructively for $t = 2$ or $t = 3$ squares without factoring $M$ — wide open for 80 years);
2. **Non-cyclotomic odd-degree algebras $R[Z]/F(Z)$** carrying an odd-order root $G_s(u) = 0$ with $\log_2 s = o(X_n\log n/\log\log n)$ (`springer.md` + `goldbach.md`) — e.g., from **curve-specific** input data (Frobenius/endomorphism/isogeny structure on $E/\mathbb{F}_q$ rather than an arbitrary bare integer $M$!);
3. **Unconditional deterministic $2^{o(X_n)}$-time prime/smooth witness at fixed $G = 16$ scale $R'' \sim M^{1/16384}$** (enabled by our new 3-stage Octonion+Hurwitz descent, though still hitting the $X^{1/2}$ worst-case ANT barrier unconditionally).

---

## Reproduction Command

```powershell
python -B f:\workspace\ecdlp-research\collab\neon\round4_dir1_sublog_squares\verify_sublog_squares.py
```
Expected output: `ALL 4 ROUND-4 DIRECTION-1 SUITES PASSED (EXIT 0).`
