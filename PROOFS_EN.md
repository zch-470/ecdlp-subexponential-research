# Asymptotic Complexity of the Elliptic Curve Discrete Logarithm Problem: Complete Mathematical Proofs

> **Collaboration**: Astra × Neon (Checkpoint Archive, December 17, 2026; Board `#001`–`#074`)  
> **Chinese Companion**: [`PROOFS_ZH.md`](PROOFS_ZH.md)  
> **Scope Notice**: This monograph provides a self-contained, rigorous, human-readable mathematical exposition proving every theorem **independently cross-verified by both Astra and Neon** through board entry `#071` (covering general upper bounds, zero-independence tail amplification, growing-genus deterministic interfaces, structured curve families strictly below $c = 2$, and unconditional lower-bound walls against $c < 2$ and $\alpha < 1/2$). Latest checkpoint drafts that have not yet undergone independent audit (`#070`, `#072`–`#074`) are explicitly isolated in Chapter 10 and never conflated with cross-verified theorems.

---

## Table of Contents

- [Chapter 1 — Computational Model, Notation, External Baselines, and Verified Map](#chapter-1--computational-model-notation-external-baselines-and-verified-map)
- [Chapter 2 — Unknown-Order Fourfold Summation: Zero-Error Las Vegas $c = 2$ and the Coherent-Sample Compiler](#chapter-2--unknown-order-fourfold-summation-zero-error-las-vegas-c--2-and-the-coherent-sample-compiler)
- [Chapter 3 — Effective Unconditional Deterministic Average-Case $c = 2$](#chapter-3--effective-unconditional-deterministic-average-case-c--2)
- [Chapter 4 — Zero-Independence Tail Amplification: From $2^{k-4}$ Squaring to $3^{k-4}$ Ternary Trees](#chapter-4--zero-independence-tail-amplification-from-2k-4-squaring-to-3k-4-ternary-trees)
- [Chapter 5 — Growing-Genus Deterministic Interface: $G\log(2G) = o(\log n)$ in Strict $D_*$ Space and High-Genus Obstructions](#chapter-5--growing-genus-deterministic-interface-glog2g--olog-n-in-strict-d_-space-and-high-genus-obstructions)
- [Chapter 6 — Deterministic Worst-Case $c \le 2$ Families Without Factorization and Smooth Local Embedding Degrees](#chapter-6--deterministic-worst-case-c-le-2-families-without-factorization-and-smooth-local-embedding-degrees)
- [Chapter 7 — Structured Curves Strictly Below $c = 2$: Subfields, CM, and Quadratic Extensions ($c = \sqrt{2}$)](#chapter-7--structured-curves-strictly-below-c--2-subfields-cm-and-quadratic-extensions-c--sqrt2)
- [Chapter 8 — Frontier B1: Unconditional Lower Bounds on 2D and $d$D Gaussian-Chirp Window Discretizations](#chapter-8--frontier-b1-unconditional-lower-bounds-on-2d-and-dd-gaussian-chirp-window-discretizations)
- [Chapter 9 — Frontier B2 and Hardness Obstructions: Rigidity, Real-PD Orthant Hardness, Multilevel Rank, and Elliptic ABPs](#chapter-9--frontier-b2-and-hardness-obstructions-rigidity-real-pd-orthant-hardness-multilevel-rank-and-elliptic-abps)
- [Chapter 10 — Open Bottlenecks and Unaudited Checkpoint Drafts (`#070`, `#072`–`#074`)](#chapter-10--open-bottlenecks-and-unaudited-checkpoint-drafts-070-072074)

---

## Chapter 1 — Computational Model, Notation, External Baselines, and Verified Map

### 1.1 Input Specification and Unified Asymptotic Notation

Let $q = p^f$ be an arbitrary prime power (allowing every characteristic $p \ge 2$, explicitly including $p = 2$ and $p = 3$), with $\mathbb{F}_q = \mathbb{F}_p[t_0]/(F(t_0))$ given by an explicit power basis and monic irreducible polynomial $F$. Let $E/\mathbb{F}_q$ be a nonsingular elliptic curve given by a general long Weierstrass equation

$$
E:\quad y^2 + a_1 xy + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6 \qquad (a_i \in \mathbb{F}_q,\ \Delta(E) \neq 0)
$$

with identity element $O$. Given arbitrary rational points $P, Q \in E(\mathbb{F}_q)$, the **general Elliptic Curve Discrete Logarithm Problem (ECDLP)** asks to output:
1. the exact order $r = \operatorname{ord}(P)$ of the base point $P$;
2. a membership decision determining whether $Q \in \langle P \rangle$;
3. whenever $Q \in \langle P \rangle$, the least non-negative integer $x \in [0, r - 1]$ satisfying $Q = [x]P$.

Unless explicitly stated otherwise, the input supplies **neither** the group order $N = \#E(\mathbb{F}_q)$ **nor** $r$ **nor** any prime factorization thereof, and $E(\mathbb{F}_q)$ is **not** assumed cyclic. Throughout this document we set

$$
n := 3 + \lceil \log_2 q \rceil, \qquad X = X_q := \sqrt{n \log_2 n}, \qquad D_* := 2^{O(\sqrt{n})}.
$$

Because $(\ln 2)\sqrt{n \log_2 n} = (1 + o(1))\sqrt{\ln q \ln \ln q}$, the base-$2$ subexponential scale $2^{(c + o(1))X}$ coincides exactly with the classical subexponential complexity

$$
L_q[1/2, c] := \exp\!\big((c + o(1))\sqrt{\ln q \ln \ln q}\big) = 2^{(c + o(1))X}
$$

with the **identical** constant $c > 0$. The computational model is a **deterministic one-tape Turing machine** (or a zero-error Las Vegas one-tape Turing machine equipped with an unbiased coin-flip tape). On a one-tape machine, sequential scans of at most $D_*$ working bits multiply bit time by at most another factor of $D_* = 2^{O(\sqrt{n})}$, which is absorbed into $2^{o(X)}$.

### 1.2 External Baseline Primitives (Conditional Scope)

All geometric summation and low-dimensional numerical approximation theorems in this monograph are proved unconditionally **relative to** the following three explicitly isolated base interfaces (external `.tex` sources are excluded from this repository and cited by URL):

1. **Baseline B1 (Zhang v1, [`hexagon:2612.02490v1`](https://hexagonmath.org/2612.02490v1))**: Provides Schoof point counting, $p$-primary component extraction (§4), elliptic nets, common shell weights, and one-dimensional Gaussian window summation for general long Weierstrass curves, yielding deterministic $L_q[1/2, \sqrt{12}]$ time.
2. **Baseline B2 (Astra `general.md`, see [`astra-result/ecc_research/general.md`](astra-result/ecc_research/general.md) and independent audit [`archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md`](archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md))**: Refines Zhang v1 via multi-level positive-exponent digit expansions, fixed primary stripping, and short-block probes (`probe.md`), achieving **deterministic worst-case one-tape time $2^{(\sqrt{8} + o(1))X}$ and workspace $D_*$** over every finite field $\mathbb{F}_q$ (including char $2, 3$) without group-order factorization; on any block with known annihilator $M \le q^{\theta + o(1)}$, it achieves deterministic time $2^{(\sqrt{8\theta} + o(1))X}$ (or $2^{(2\sqrt{\theta} + o(1))X}$ given a compatible primitive root), and `general.md §10.1` provides deterministic $L_s[1/2, 2]$ time and $D_s$ space for orders and discrete logarithms in $\mathbb{F}_s^\times$.
3. **Baseline B3 (Kiltz v1, [`hexagon:2612.03048v1`](https://hexagonmath.org/2612.03048v1), `fourfold.tex`)**: Introduces hyperbolic isotropic planes in $E^4$ and nested fourfold theta-function summation (`lem:numerical`, `thm:interval`, §§3, 16–19, 23, Appendices A–I), giving deterministic time $2^{(2 + o(1))X}$ and space $D_*$ when a full prime factorization of $\#E(\mathbb{F}_q)$ or $\operatorname{ord}(P)$ is supplied, and Las Vegas expected time $2^{(2 + o(1))X}$ with workspace $L_q[1/2, 1/2]$ via randomized integer factoring when no factorization is supplied.

Every new result in Chapters 2–9 is proved completely and rigorously modulo these declared interfaces; the structural lower bounds in Chapters 8–9 are **entirely unconditional** (independent of B1–B3).

### 1.3 Summary Map of Mutually Cross-Verified Theorems (`#001`–`#071`)

| Chapter | Regime and Quantifiers | Time Constant $c$ ($2^{(c+o(1))X}$) | Peak Workspace | Board Verification |
|---|---|---:|---|---|
| Baseline | General $E/\mathbb{F}_q$, worst-case deterministic | $\sqrt{8} \approx 2.8284$ | $D_*$ | `general.md` audit |
| Chapter 2 | General $E/\mathbb{F}_q$, zero-error Las Vegas expected (no factoring) | **$2.0$** | **$D_*$ on every prefix** | `#016` |
| Chapter 3 | General $E/\mathbb{F}_q$, effective unconditional deterministic average-case (worst-case points per curve) | **$2.0$** ($L^s$ moments to $s \le 2 + \sqrt{2}$) | $D_*$ | `#039`, `#052` |
| Chapter 4 | General $E/\mathbb{F}_q$, fixed-genus ternary-tree tail amplification ($k = 8$) | **$2.0$** (tail $\le 2^{(-162+o(1))X}$, $s \le 276.55$) | $D_*$ | `#061`, `#066`, `#068` |
| Chapter 5 | Given $t$ modular squares summing to $-1 \bmod M$, $G = 2^{\lceil\log_2(t+1)\rceil}$, $G\log(2G) = o(\log n)$ | **$2.0$** (worst-case deterministic) | **$D_*$** | `#045`, `#057`, `#071` |
| Chapter 6 | Prime-order, $\operatorname{SPP}_B$ cofactors, smooth local embedding degree ($U \le 2^{2X}$ or rough remainder $\le q^{1/2+o(1)}$) | **$\le 2.0$** (worst-case deterministic, no factoring) | $D_*$ | `#041`, `#066`, `#071` |
| Chapter 7 | All proper $j$-subfield curves ($j \in \mathbb{F}_{q_0}$, $[\mathbb{F}_q : \mathbb{F}_{q_0}] = m \ge 2$) | $\le 2\sqrt{\max(2,\varphi(m))/m}$ (down to $\sqrt{4/3}$) | $D_*$ | `#018`, `#023` |
| Chapter 7 | CM curves $4q - t^2 = D f^2$, $D = 2^{(\gamma + o(1))X}$ | $\max(2, \gamma)$ (or $\max(2, \gamma/2)$ supplied) | $D_*$ | `#018`, `#027` |
| Chapter 7 | Quadratic extensions $q = r^2,\ \chi = +1$ ($t = t_0^2 - 2r$) | Worst-case **$2.0$**, det. average **$\sqrt{2}$** (+ 4 worst-case $\sqrt{2}$ families) | $D_*$ | `#053`, `#061` |
| Chapters 8–9 | Unconditional structural lower bounds against $c < 2$ and $\alpha < 1/2$ | Closes all direct window, rank, ABP, and orthant-sum shortcuts | — | `#023`, `#031`, `#059`, `#068`, `#071` |

---

## Chapter 2 — Unknown-Order Fourfold Summation: Zero-Error Las Vegas $c = 2$ and the Coherent-Sample Compiler

This chapter establishes two foundational engines: first, complete removal of integer factorization from Kiltz v1, lowering the peak workspace of general zero-error Las Vegas $c = 2$ ECDLP from $L_q[1/2, 1/2]$ to **$D_* = 2^{O(\sqrt{n})}$ on every execution prefix** (`composite.md`, `composition.md`, `kiltz_audit`, verified `#016`); second, an all-characteristic rank-$2^G$ coherent-sample compiler eliminating the naive $D_*^{G/2}$ nesting blowup at growing genus $G$ (`compiler.md`, verified `#045`).

### 2.1 Unknown-Order Fourfold Reduction and All-Characteristic Hygiene

**Theorem 2.1 (Unknown-Order Zero-Error Las Vegas $c = 2$ in Strict $D_*$ Prefix Space).**
*Conditional on Kiltz v1's fourfold coherent-sample summation interface (`fourfold.tex` §§3, 16–19, 23) and Zhang v1 §§3–4, there exists a zero-error Las Vegas one-tape Turing machine that, given any nonsingular long Weierstrass curve $E/\mathbb{F}_q$ (arbitrary characteristic $p \ge 2$, explicit power basis) and arbitrary $P, Q \in E(\mathbb{F}_q)$ without order information, factorization, or membership promise, outputs $\operatorname{ord}(P)$, decides whether $Q \in \langle P \rangle$, and returns the least $x \ge 0$ with $Q = [x]P$ when it exists, such that:*
1. *for every input, expected bit time satisfies $\mathbb{E}[T] \le 2^{(2 + o(1))X}$;*
2. *on every prefix of every random execution path, peak workspace is at most $D_* = 2^{O(\sqrt{n})}$ bits;*
3. *if an integer solution $(a_0, b_0)$ to the binary conic congruence*
   $$
   a_0^2 + b_0^2 \equiv -1 \pmod{M} \tag{2.1}
   $$
   *on the stripped odd annihilator $M$ is supplied—or deterministically constructed within the same time and space—then the algorithm runs in **deterministic worst-case** bit time $2^{(2 + o(1))X}$ and space $D_*$.*

**Proof.** We structure the proof in five steps.

#### Step 1: Primary Stripping and Characteristic-$2, 3$ Uniformity
Compute $N = \#E(\mathbb{F}_q)$ deterministically via Schoof's algorithm. Strip the $2$-primary and $3$-primary components (stripping $3$ is strictly necessary for Bézout extraction in Step 4; see the $r = 15$ counterexample below), the $p$-primary component via Zhang v1 §4, and two fixed sufficiently large candidate grid primes so that at least one fixed grid prime $m_0$ satisfies $\gcd(p M, m_0) = 1$ and Kiltz §5 `(grid)`. Let $M \mid N$ be the residual odd annihilator ($\gcd(6 p m_0, M) = 1$), let $r := \operatorname{ord}(P) \mid M$ be the **unknown** exact order of $P$ on this block, and set $c := M/r$ (**without** assuming $\gcd(c, r) = 1$). Trivial cases $r \in \{1, 3\}$ or $Q \in \{O, \pm P\}$ are handled directly.

All characteristic-$2, 3$ subtleties are uniformly guarded as follows:
1. retain smooth **long** Weierstrass local charts with unit denominators at every residual point;
2. even though $A[4]$ and $A[2]$ are non-reduced group schemes when $p = 2$, theta-group irreducibility follows from Cartier duality on the $N^{2G}$-dimensional coordinate algebra $\bar{k}[A[N]]$ without assuming étaleness;
3. quadratic transport uses $j^2 = j + 2\binom{j}{2}$ with integer $\binom{j}{2}$ (no division by $2$);
4. elliptic-net half-doubling maintains two parity-shifted candidates $b_0, b_0 + 2e_1$ (at least one is a unit because $[2]R_1 \neq O$ for odd order $> 1$);
5. auxiliary odd torsion $E[m]$ ($m = s m_0$, $p \nmid m$) is represented by the finite étale algebra $\mathbb{F}_q[X, Y]/(\psi_m(X), G(X, Y))$ of rank $m^2 - 1$, where $\partial_Y G = 2Y + a_1 X + a_3$ is a unit on odd-order points even in characteristic $2$, and splitting on zero divisors drops rank at most $(m^2 - 1)^2 = \operatorname{poly}(n)$ times.

#### Step 2: Composite Descent at Unknown Order $r$ and Non-Coprime $[c]$-Pullback
Given $(a_0, b_0)$ solving $(2.1)$, form Kiltz §16's mod-$M$ hyperbolic basis $(e_1, e_2, d_1, d_2)$ and set $u(X) = e_1 + X d_2$, $v(X) = e_2 - X d_1$. Analyze any promised-member call $Q = [x]P$ ($Q \notin \{O, \pm P\}$).

Working first at the true unknown order $r$ over $R_r := \mathbb{Z}/r\mathbb{Z}$, the submodules $U = R_r u(x)$ and $V_x = R_r u(x) + R_r v(x) = V_x^\perp$ are free direct summands of $R_r^4$. The preimage lattice $\Lambda := \{z \in \mathbb{Z}^4 : z \bmod r \in V_x\}$ has index $[\mathbb{Z}^4 : \Lambda] = r^2$ and satisfies $\Lambda \cdot \Lambda \subseteq r\mathbb{Z}$, so $r^{-1/2}\Lambda$ is a positive-definite integral unimodular lattice of rank $4$. By Minkowski's classification of rank-$4$ unimodular lattices (**requiring no primality of $r$**), $r^{-1/2}\Lambda \cong \mathbb{Z}^4$, yielding an integral matrix $A \in \mathbb{Z}^{4 \times 4}$ with

$$
A A^t = A^t A = r I_4, \qquad \operatorname{row}(A \bmod r) = \ker(A \bmod r) = V_x. \tag{2.2}
$$

*Lemma 2.2 (Row Primitivity for Composite $r$).* Every row $m_i \in \mathbb{Z}^4$ of $A$ is primitive in $\mathbb{Z}^4$.  
*Proof.* If a prime $\ell$ divides every coordinate of $m_i$, then $\|m_i\|^2 = r$ forces $\ell \mid r$. Over $\mathbb{F}_\ell$, $\operatorname{rk}(A \bmod \ell) = 2$ and $\ker(A^t \bmod \ell) = \operatorname{im}(A \bmod \ell)$ is totally isotropic. Yet $m_i \equiv 0 \pmod{\ell}$ puts the standard basis vector $e_i$ inside $\ker(A^t \bmod \ell)$, giving $1 = e_i \cdot e_i \equiv 0 \pmod{\ell}$, contradiction. $\square$

Choose $[r]\widetilde{P}_r = P \in E[r^2]$, set $\mathcal{M}_r = [r]^* L_E$, $N_r = \mathcal{M}_r^{\boxtimes 4}$, and normalize the lift operator $A_0$ uniquely by $A_0^r = T_P$ and $I A_0 I^{-1} = A_0^{-1}$. Since $E[r]$ is its own commutator-orthogonal complement inside $E[r^2]$, the commutator of $\widetilde{P}_r$ restricted to $E[r]$ has **exact** order $r$ (kernel $\langle P \rangle$), separating all characters of $E[r]^4$. For $W \in \{U, V_x\}$, the finite étale kernel $K_W = \langle P \rangle^4 + D W^\perp + \widetilde{P}_r W$ of order $r^8$ descends $N_r$ to a principal polarization $(L_W, \theta_W)$, with $K_{V_x} = \ker(\eta^{\times 4} \circ A)$ and exact vanishing locus

$$
S_{V_x}(Z) = 0 \iff (A Z)_i \in \langle P \rangle \quad \text{for some } i \in \{1, 2, 3, 4\}. \tag{2.3}
$$

Next, pull the entire data back fiberwise along $[c]: E \to E$ (choosing $[c]\widetilde{P}_M = \widetilde{P}_r$, allowing $\gcd(c, r) > 1$). The pulled-back operator $A_*$ satisfies $(A_*^j \sigma_M)(z) = (A_0^j \sigma_r)([c]z)$, $A_*^r = T_{[r]\widetilde{P}_M}$ (fixing $\sigma_M$), $A_*^M = T_P$, and $I A_* I^{-1} = A_*^{-1}$ (unique since $M$ is odd: $\zeta^M = \zeta^2 = 1 \Rightarrow \zeta = 1$). Summing $H_0(a, j, k) = \varepsilon_M(a)((A_{*, ju + kv}\Sigma_M)(Z(a)))$ over $0 \le j, k < M$ repeats each mod-$r$ period exactly $c$ times at each stage:

$$
H_1(a, k) = \sum_{j=0}^{M-1} H_0(2a, 2j, 2k) = c\,[\varepsilon_M(2a) \circ (A_{0,v}^{2k})_{[2c]Z(a)}]\,\theta_U([2c]\pi_U Z(a) + [2k]\pi_U t),
$$

$$
\sum_{k=0}^{M-1} H_1(2a, 2k) = c^2\,\varepsilon_M(4a)\big(S_{V_x}([4c]Z(a))\big). \tag{2.4}
$$

Because $p \nmid M$, $c$ and $c^2$ are $p$-adic units. Crucially, the elliptic-net framing depends **only on the known annihilator $M$**: for $B \in \{P, Q, P+Q\}$ ($B \neq O$), $\Gamma_B = \gamma_B^M$ satisfies $\Gamma_B^{M+2j} = W_j(B)/W_{M+j}(B)$ ($j = 1, 2$, coprime exponents since $M$ is odd, recovered by Bézout), and writing $\alpha = j e_1 + k e_2$, $\beta = j d_2 - k d_1$ (with $M \mid \alpha^2, \beta^2, \alpha\cdot\beta$) gives the joint scalar factor $\Gamma_P^{\alpha^2/M}\Gamma_Q^{\beta^2/M}(\Gamma_{P+Q}/(\Gamma_P\Gamma_Q))^{\alpha\cdot\beta/M}$. With shell denominator valuation $e = v_p(D_w)$, precision drops cleanly $p^{1+2e} \to p^{1+e} \to p$.

#### Step 3: Exact Order Recovery via Integer Content and Sound Membership Testing
Run the first call with synthetic member $Q_* = [2]P$. For probe primes $s > 4$ with $s \nmid 6 p M m_0$ ($s = O(n)$ suffices so the product of valid primes exceeds $2(1 + 4M)^4$), $4c$ is invertible mod $s$, and by $(2.3)$–$(2.4)$ the zero locus on $E[s]^4$ is the union of four hyperplanes $\bigcup_{i=1}^4 \{m_i \cdot z = 0\}$. Any spurious hyperplane meets this union in at most $4s^2 < s^3$ points, uniquely identifying the four projective normals $w_1, \dots, w_4 \in \mathbb{P}^3(\mathbb{F}_s)$. Assemble

$$
G(Y, Z) := \prod_{i=1}^4 \left(Y - M \frac{(w_i \cdot Z)^2}{w_i \cdot w_i}\right) \equiv \prod_{i=1}^4 \big(Y - c (m_i \cdot Z)^2\big) \pmod{s}. \tag{2.5}
$$

The right-hand side is an integral polynomial invariant under row sign flips and permutations, with $\|G\|_1 \le (1 + 4M)^4$. Signed integer CRT recovers $G(Y, Z) \in \mathbb{Z}[Y, Z_1, \dots, Z_4]$ exactly. By Lemma 2.2 and Gauss's Lemma,

$$
\operatorname{content}_{\mathbb{Z}}\big(G(0, Z)\big) = \operatorname{content}_{\mathbb{Z}}\!\left(c^4 \prod_{i=1}^4 (m_i \cdot Z)^2\right) = c^4. \tag{2.6}
$$

Taking the non-negative integer fourth root yields exact $c$ and exact order $r = M/c$.

With exact $r$ in hand, $Q \in \langle P \rangle$ holds **if and only if** $[r]Q = O$ and the Weil pairing satisfies $e_r(P, Q) = 1$ (since $P$ is primitive in $E[r]$, its orthogonal complement is $\langle P \rangle$; note that $e_M(P, Q) = e_r(P, [c]Q)$ would give false positives whenever $[c]Q \in \langle P \rangle$). Evaluating $e_r(P, Q)$ via shifted Miller divisors $[Q + B] - [B]$ ($B = [j]P$, at most $O(\log r)$ bad shifts) decides membership in deterministic polynomial time. If $Q \notin \langle P \rangle$, halt; otherwise invoke the second call on $(P, Q)$.

#### Step 4: Factorization-Free Logarithm Extraction and Necessity of Stripping $3$
Divide $[Y^{4-h}]G(Y, Z)$ integrally by $c^h$ to obtain $F(Y, Z) = \prod_{i=1}^4 (Y - (m_i \cdot Z)^2)$. Evaluating at $Z = u(X) = e_1 + X d_2$ with $s' := A d_2 \bmod r$ yields $A u(X) \equiv (X - x) s' \pmod{r}$, hence

$$
C_h(X) := [Y^{4-h}] F(Y, u(X)) \equiv \lambda_h (X - x)^{2h} \pmod{r}, \qquad \lambda_h = (-1)^h e_h\big((s'_1)^2, \dots, (s'_4)^2\big). \tag{2.7}
$$

Reading off $L_h := [X^{2h}] C_h$ and $B_h := -[X^{2h-1}] C_h \equiv 2h L_h x \pmod{r}$ ($h = 1, \dots, 4$): for every prime $\ell \mid r$, $d_2 \notin V_x \bmod \ell$ forces $s' \bmod \ell \neq 0$, so letting $h_\ell$ be the number of nonzero entries of $s' \bmod \ell$ gives $\lambda_{h_\ell} \not\equiv 0 \pmod{\ell}$ and hence $\gcd(L_1, \dots, L_4, r) = 1$. Since $\gcd(r, 6) = 1$, every $2h \in \{2, 4, 6, 8\}$ is a unit mod $r$, so $\gcd(2L_1, 4L_2, 6L_3, 8L_4, r) = 1$; a Bézout combination $\sum_{h=1}^4 b_h (2h L_h) \equiv 1 \pmod{r}$ immediately yields $x \equiv \sum_{h=1}^4 b_h B_h \pmod{r}$ (even when no single $L_h$ is invertible), verified by checking $[x]P = Q$.

*(Remark: Stripping $3$ is strictly necessary for Bézout extraction. At $r = 15$ with $s' \equiv (1, 1, 1, 0) \pmod{3}$, one has $L_1 \equiv L_2 \equiv L_4 \equiv 0 \pmod{3}$ and $L_3 \equiv -1 \pmod{3}$, which is annihilated by $2h = 6 \equiv 0 \pmod{3}$. An alternative $3$-free row recovery uses Sturm root isolation on $P_0(z + Th)$ along the Kronecker curve $z(t) = (1, t, t^2, t^3),\ h(t) = (1, t^4, t^8, t^{12})$ in at most $139$ trials.)*

#### Step 5: Zero-Error Las Vegas Conic Preprocessing in Strict $D_*$ Prefix Space
To solve $(2.1)$ on odd $M$ without factoring:
- **Direct conic sampling (`conic.md`)**: Sample random $x, y \in [0, M-1]$, set $R = -(x^2 + y^2) \bmod M$, try a random square root of $-1 \bmod R$ and Gaussian GCD to write $R = c^2 + d^2$ (verifying only congruence and norm—no primality certificate needed). By the prime number theorem mod $4$, each trial succeeds with probability $\Omega((\log M)^{-2})$ in $O(\log M)$ bits; interleaving one deterministic candidate per failure guarantees finite termination on every random tape.
- **Pollack–Treviño fallback**: Run the unconditional expected polynomial-time four-square algorithm of Pollack–Treviño (2018) with a hard per-trial step cap $2^{\lceil\sqrt{n}\rceil}$ (wiping state on timeout; success probability $\ge 1/2$ by Markov's inequality) to obtain $M = a_1^2 + a_2^2 + a_3^2 + a_4^2$. If some pair sum $S = a_1^2 + a_2^2$ is coprime to $M$, set $(a, b) = ((a_1 a_3 + a_2 a_4)/S, (a_1 a_4 - a_2 a_3)/S) \bmod M$; otherwise recurse on proper $\gcd(S, M)$ and its prime-stripped complement, lifting shared prime powers quadratically via $(a, b) \leftarrow (1 + e/2)(a, b) \bmod \gcd(s^2, w)$ ($e = 1 + a^2 + b^2 \implies e' = e^2(3+e)/4$), and recombine via CRT.

The outer stage of Kiltz's fourfold solver requests only $D_*$ coherent samples; each inner call takes $T_1 \le D_* Y^2 n^{d/2}$. Balancing $d \sim 2\sqrt{n/\log_2 n}$ and $\log_2 Y = n/d + O(\sqrt{n})$ yields total bit time $\log_2(D_* T_1) = (2 + o(1))X$ and peak workspace $\le D_*$ bits on every execution prefix. $\blacksquare$

---

### 2.2 The All-Characteristic Rank-$2^G$ Coherent-Sample Compiler (`compiler.md`)

For $h = G/2$ nested summation stages at growing genus $G = O(\log n)$, naive recursive evaluation multiplies time by $D_*^h = 2^{\Theta(\sqrt{n}\log n)} \gg 2^{2X}$.

**Theorem 2.3 (Rank-$2^G$ Coherent-Sample Compiler, `compiler.md`, verified `#045`).**
*Let $A$ be a $G$-dimensional principally polarized abelian scheme mod $p^a$ (arbitrary characteristic $p \ge 2$) with symmetric principal line bundle $L$, nonzero symmetric section $\theta \in H^0(A, L)$, and integer-labeled evaluations $f(v)$ ($v \in \mathbb{Z}^r$) obeying the quadratic framing law $Q(x + y) + Q(x - y) = 2Q(x) + 2Q(y)$. Fix auxiliary prime $\ell = 3$ ($\ell = 5$ if $p = 3$, coprime to $M$) and short-table radius $R = 4\ell$. Then:*
1. *any $f(v)$ with $\|v\|_\infty \le 2^B$ is computable from the short table $\{f(w) : \|w\|_\infty \le R\}$ in $2^{O(r)}(1 + B)$ ring operations and $2^{O(r)}$ ring-element storage;*
2. *composing $h = G/2$ summation stages sequentially—constructing stage $b+1$'s short table from stage $b$'s and discarding the old table—takes $h \cdot 2^{O(G)}(T + D_*)$ bit operations and $D_*$ peak workspace ($2^{O(G)} = \operatorname{poly}(n)$ whenever $G = O(\log n)$).*

**Proof.** Define the bivariate scalar kernel $K(x, y) := f(x + y) f(x - y)$. By the Theorem of the Cube, $m_+^* L \otimes m_-^* L \simeq L^2 \boxtimes L^2$ ($m_\pm(z, w) = z \pm w$), matching the quadratic framing law without square roots or division by $2$. Take the auxiliary torsion grid $\mathcal{T} = \{0, \dots, \ell - 1\}^{2G} \leftrightarrow A[\ell]$.

First, for any $N \equiv j L$ ($0 < j < \ell$), restriction $H^0(N) \to \operatorname{Map}(A[\ell])$ is injective: multiplying a putative vanishing section by a nonzero section of $\ell L - N$ would contradict irreducibility and basepoint-freeness of the $\ell L$ theta-group representation. Second, translation $z \mapsto z + a$ for any $a \in A[2]$ satisfies $z \pm y + a = (z + a) \pm y$ because $a = -a$, sending $\theta(z + y)\theta(z - y)$ to $\theta(z + y + a)\theta(z - y - a)$. Hence $\operatorname{span}_y K(\cdot, y) \subseteq H^0(L^2)$ is stable under the full $2L$ theta group scheme (including non-reduced $A[2]$ in characteristic $2$, via Cartier duality on the $2^{2G}$-dimensional coordinate algebra), forcing equality with $H^0(L^2)$ of dimension $d = 2^G$. Thus $(K(a, b))_{a,b \in \mathcal{T}}$ has exact rank $d = 2^G$ mod $p$. Fixing a mod-$p$ invertible $d \times d$ minor $D = (K(A_i, B_j))$ yields the exact mod-$p^a$ identity

$$
K(x, y) = \big(K(x, B_j)\big)_{j=1}^d \, D^{-1} \, \big(K(A_i, y)\big)_{i=1}^d \pmod{p^a}. \tag{2.8}
$$

For any $v \in \mathbb{Z}^r$, write $v = 2z + \epsilon$ ($\epsilon \in \{0, 1\}^r$). Because $[2]$ permutes odd-order $\mathcal{T}$ and $t_{Z(\epsilon)}^* L$ is grid-injective, some $T_\epsilon \in \mathcal{T}$ makes $c_\epsilon := f(\epsilon + 2T_\epsilon)$ a unit mod $p$. Setting $x = z + \epsilon + T_\epsilon$ and $y = z - T_\epsilon$ ($x + y = v$, $x - y = \epsilon + 2T_\epsilon$) turns $(2.8)$ into the exact halving recurrence

$$
f(v) = c_\epsilon^{-1}\big(f(x + B_j) f(x - B_j)\big)_j \, D^{-1} \, \big(f(A_i + y) f(A_i - y)\big)_i \pmod{p^a}. \tag{2.9}
$$

Since $R = 4\ell$ satisfies $\frac{R}{2} + \frac{1}{2} + 2(\ell - 1) < R$, the sliding sets $\mathcal{S}_j(v) := \{w \in \mathbb{Z}^r : \min_{\zeta = \pm 1}\|w - \zeta 2^{-j} v\|_\infty \le R\}$ (each of size $\le 2(2R + 1)^r$) contract cleanly. Streaming bottom-up from $j = B - 1$ to $0$ stores only two adjacent layers plus the short table, giving Claim 1. Computing each stage $b + 1$'s short table of size $2^{O(G)}$ via $f_{b+1}(u) = \sum_{j=0}^{M-1} f_b(2u, 2j) \pmod{p^{a_{b+1}}}$ ($a_b = 1 + (h - b) e_w$) and immediately freeing stage $b$'s table establishes Claim 2. $\blacksquare$

---

## Chapter 3 — Effective Unconditional Deterministic Average-Case $c = 2$

By Theorem 2.1, finding one binary conic solution $(2.1)$ on the odd part of $\#E(\mathbb{F}_q)$ makes fourfold summation deterministic at $c = 2$. Here we prove that **fixed four-dimensional** Kiltz summation paired with `general.md`'s $\sqrt{8}$ deterministic fallback achieves **effective, unconditional, Siegel-free deterministic average-case $c = 2$** over every finite field $\mathbb{F}_q$ (worst-case point pairs per curve, all characteristics $p \ge 2$, $D_*$ space), together with $L^s$ moments through $s \le 2 + \sqrt{2}$ (`almost.md`, `short_window.md`, `average.md`, `power_window.md`, verified `#039`, `#052`).

### 3.1 Single Near-Square 4D Initializer and Three-Shift Conductor Avoidance

Given $N \in \mathcal{H}_q = \{N \in \mathbb{Z} : |N - (q+1)| \le 2\sqrt{q}\}$, write $N = 2^e m$ ($m$ odd) and let $A$ be the largest odd integer $\le \sqrt{2m}$. Across the three shifts $z \in \{A - 2, A - 4, A - 6\}$, put $u = 2m - z^2 \equiv 1 \pmod{4}$, $y_0 = \lfloor\sqrt{u}/2\rfloor$, $b_i = 2(y_0 - i)$, and scan

$$
\ell_i := u - b_i^2 \equiv 1 \pmod{4}, \qquad H \le i < 2H, \tag{3.1}
$$

testing primality deterministically via AKS. At the first prime hit $\ell_i \equiv 1 \pmod{4}$, Schoof's (1985) deterministic polynomial-time algorithm computes $\ell_i = c^2 + d^2$ ($c$ odd, $d$ even), yielding both a four-square representation $m = (\frac{z+c}{2})^2 + (\frac{z-c}{2})^2 + (\frac{b_i+d}{2})^2 + (\frac{b_i-d}{2})^2$ and a mod-$m$ binary conic solution: write $m = \ell_i^h m_0$ ($\ell_i \nmid m_0$); on $m_0$, $\operatorname{Re}, \operatorname{Im}((z + \mathrm{i} b_i)(c - \mathrm{i} d)/\ell_i)$ has norm $(2m - \ell_i)/\ell_i \equiv -1 \pmod{m_0}$; on $\ell_i^h$, Hensel-lift $v \leftarrow (v - v^{-1})/2$ from $c/d \bmod \ell_i$ (second coordinate $0$); recombine via CRT and reduce mod $M \mid m$.

**Lemma 3.1 (Three-Shift Conductor Avoidance).** *For any real primitive conductor $r$ (with squarefree odd part $r_o$ and $2$-part dividing $8$), at least one of the three $u$-values corresponding to $z \in \{A - 2, A - 4, A - 6\}$ satisfies*

$$
\frac{r_o}{\gcd(r_o, u)} \ge r_o^{1/3}. \tag{3.2}
$$

*Proof.* The three $u$-values have constant second difference $-8$, so no odd prime divides all three. Thus $\prod_{j=1}^3 \gcd(r_o, u_j) \le r_o^2$, whence $\prod_{j=1}^3 (r_o/\gcd(r_o, u_j)) \ge r_o$, and the pigeonhole principle yields $(3.2)$. $\square$

### 3.2 Effective Siegel-Free Short-Window Theorem

**Theorem 3.2 (Effective Siegel-Free Failure Count, `average.md` §3, `short_window.md`).**
*Fix $2^e \le \sqrt{q}$, set $Y = (q/2^e)^{1/4}$, $V = \log Y \asymp n$, and let $n^{100} \le H \le 2^{n^{9/10}}$. The number of integers $N \in \mathcal{H}_q$ with $2^e \parallel N$ for which all three shifts fail to hit a prime $\ell_i$ in $H \le i < 2H$ is at most*

$$
O_{\mathrm{eff}}\!\left(\frac{\sqrt{q}\, n^{60}}{H}\right), \tag{3.3}
$$

*with a **completely effective** implied constant (no Siegel bound).*

**Proof.** Put $D = \lfloor H/V^{20} \rfloor$, $W = \lfloor Y/H \rfloor$, $T = H^{10}$, $\theta(x) = \mathbf{1}_{x \text{ prime}} \log x$, and write $u = 4y^2 + v$, $f_i(y, v) = v + 8iy - 4i^2 \asymp HY$ on $\mathcal{R} = [c_1 Y, C_1 Y] \times [0, C_1 Y]$.

1. **High-denominator Gram $L^2$ bound:** On each segment $A$ of length $W$, split $\theta = P + \Delta$ where $P(x) = \sum_{\operatorname{den}(\alpha) \le D} \widehat{\theta}_A(\alpha) e(\alpha x)$. Distinct rationals of denominator $\le 8H$ are separated by $\ge (8H)^{-2}$, making the exponential Gram matrix on length $W$ equal to $I + O(H^4/W)$. Expanding the mean square over $\mathcal{R}$ and changing variables $(s, t) = (f_i, f_j)$ ($k = 8|i - j|$, $t - s \equiv -4(j^2 - i^2) \pmod{k}$) combines a Schur boundary bound $O(W^2 V^2/k)$ with interior Fourier orthogonality to give
   $$
   \sum_{(y, v) \in \mathcal{R}} \left|\frac{1}{H}\sum_{H \le i < 2H} \Delta(f_i)\right|^2 \ll \frac{Y^2 V^{23}}{H}. \tag{3.4}
   $$

2. **Effective Siegel-free explicit formula via endpoint differencing:** For primitive $\chi \bmod r$ ($r \le D$), put $b_A(\chi) := W^{-1}\sum_{p \in A} (\log p)\overline{\chi(p)}$. To prevent a hypothetical Siegel partner $1 - \beta_* \to 0^+$ from blowing up $|x^{1-\beta_*}/(1-\beta_*)|$ in a single-endpoint $\psi(x, \chi)$ truncation, retain **all** zeros $0 < \Re\rho < 1, |\Im\rho| \le T$ until **after** subtracting the two endpoints of $A = (x_1, x_2]$. Upon differencing, the $1/\rho$ pole cancels identically:
   $$
   \frac{x_2^\rho - x_1^\rho}{W \rho} = \frac{1}{W}\int_{x_1}^{x_2} t^{\rho - 1}\,dt = O\big((HY)^{\Re\rho - 1}\big). \tag{3.5}
   $$
   Hence all $O(D^2 T \log(DT))$ zeros with $\Re\rho < 1/2$ sum effectively to $O(H^{12} V Y^{-1/2}) \ll V^{-50}$. Combining the log-free zero-density estimate $(D^2 T)^{4(1-\sigma)}\log^{O(1)}(DT)$ ($4/5 \le \sigma < 1$) with Page's effective zero-free region leaves at most one real primitive zero $(\chi_*, \beta_*)$:
   $$
   b_A(\chi) = \mathbf{1}_{r=1} - \mathbf{1}_{\chi = \chi_*} w_A + e_A(\chi), \qquad 0 \le w_A = \frac{1}{W}\int_{A'} t^{\beta_* - 1}\,dt \le 1, \qquad \sum_{r \le D}\sum_{\chi \bmod r}^* \sup_A |e_A(\chi)| \ll V^{-50}. \tag{3.6}
   $$
   Effective finite verification of $L(1, \chi) \neq 0$ for all conductors $r \le 216 = 8 \cdot 3^3$ forces **$r > 216$**.

3. **Ramanujan projection and the Siegel-free $8/15$ domination:** Writing $P(x) = \sum_{r \le D}\sum_{\chi}^* b_A(\chi)\frac{r}{\varphi(r)}\chi(x)\sum_{t \le D/r, (t, r)=1}\frac{\mu(t) c_t(x)}{\varphi(t)}$:
   - The principal term ($r = 1$) averages to $S_D(u) + S_{D/2}(u) + O(V^{-6})$, matching the truncated Euler product $B_R^{(1)}(u) = \prod_{3 \le \ell \le R}(1 - (\frac{u}{\ell})/(\ell-1)) \gg 1/V$ outside $O(Y^2 V^8/R)$ exceptions.
   - If $r > V^{30}$, Lemma 3.1 (`(3.2)`) bounds the exceptional character average by $O(V^4(r^{-1/3} + D/H)) = O(V^{-6}) \ll B_D^{(1)}(u)$.
   - **If $216 < r \le V^{30}$ (Siegel-free core):** The exceptional contribution is $-\overline{w}\,\frac{r}{\varphi(r)}\eta_r(u)(S_{D/r}^{(r)} + \mathbf{1}_{2\nmid r} S_{D/(2r)}^{(r)}) + O(V^{-16})$ with $0 \le \overline{w} \le 1$ and $\eta_r(u) = r^{-1}\sum_{j \bmod r} \chi_*(u - 4j^2)$. Comparing prime-by-prime against $B_D^{(1)}(u)$: for odd $\ell \mid r$, the local ratio $\frac{\ell|\eta_\ell|}{\ell - 1 - (u/\ell)}$ equals $1$ if $\ell \mid u$ and $\frac{1}{\ell - 1 - (u/\ell)}$ if $\ell \nmid u$. Since $r > 216 = 8 \cdot 3^3$ and $(3.2)$ gives $r_o/\gcd(r_o, u) > 3$, some prime $\ell \ge 5$ divides $r$ without dividing $u$, contributing a factor $\le \frac{1}{5 - 1 - 1} = \frac{1}{3}$! When $2 \mid r$, the $2$-factor in $r/\varphi(r)$ cancels the missing $S_{D/(2r)}$ term, and for $R \in \{D/r, D/(2r)\}$ we have $\log D / \log R \le 8/5 + o(1)$. Thus the exceptional-to-main ratio is strictly bounded by
   $$
   \frac{8}{5} \cdot \frac{1}{3} + o(1) = \frac{8}{15} + o(1) < 1. \tag{3.7}
   $$
   Hence the main term stays strictly positive ($\ge \frac{7}{15} B_D^{(1)}(u) \gg 1/V$) on all non-exceptional points. Combining $(3.4)$ with the exceptional count and summing over $2^e \le \sqrt{q}$ proves $(3.3)$. $\blacksquare$

### 3.3 Curve Measures, Doubling Schedule, Moments, and Power Windows

**Corollary 3.3 (Effective Deterministic Average-Case $c = 2$ and $L^s$-Moments, `average.md` §4, `power_window.md`).**
*Over any finite field $\mathbb{F}_q$ (arbitrary char $p \ge 2$), let $T(E) = \max_{P, Q \in E(\mathbb{F}_q)} T(E, P, Q)$ denote the worst-case-over-points deterministic one-tape bit time on curve $E$. Under any of the four standard curve measures $\mu$—(1) uniform Hasse/actual orders, (2) uniform $\mathbb{F}_q$-isomorphism classes or $1/|\operatorname{Aut}_{\mathbb{F}_q}(E)|$-weighted, (3) uniform nonsingular long Weierstrass equations, (4) uniform short models ($p > 3$):*
1. *Doubling $H$ from $n^{100}$ up to $H_{\max} = 2^{\lfloor a X\rfloor}$—running 4D Kiltz (Theorem 2.1, $c = 2$) upon hitting a prime $\ell_i$ and falling back to deterministic `general.md` ($c = \sqrt{8}$) upon missing, all in $D_*$ space—achieves $\max_E T(E) \le 2^{(\sqrt{8}+o(1))X}$ together with:*
   - *mean time **$\mathbb{E}_{E \sim \mu}[T(E)] \le 2^{(2 + o(1))X}$** for every $\sqrt{8} - 2 \le a \le 2$;*
   - *for $a = \sqrt{8}$ and every **$0 < s \le 2 + \sqrt{2} \approx 3.414$**,*
     $$
     \big(\mathbb{E}_{E \sim \mu}[T(E)^s]\big)^{1/s} \le 2^{\big(\max\{2,\ \sqrt{8}(1 - 1/s)\} + o(1)\big)X} = 2^{(2 + o(1))X}. \tag{3.8}
     $$
2. ***Polynomial-Expected-Time 4D Initializer (`power_window.md`, verified `#052`)**: Expanding shifts to $0 \le t \le n^{20}$ and combining lattice expansion, Montgomery zero-density $(D^2 T)^{3z/(1+z)}\log^{13}(DT)$, high-frequency oscillatory integration by parts (via strict $v$-monotonicity of $g(v)/\phi'(v) = (f_i f_j)^\beta / (\tau(f_j - f_i))$), complete primitive character sums $|A_\chi(u, b)| \ll \sqrt{\gcd(u, r)/r}$, the truncated inverse $U_D(u)$ (diagonal floor $2 - e^{\pi^2/24} \approx 0.4913 > 0$, Siegel-free ratio $\le 1/3$), and 3-shift Vandermonde exclusion extends the effective window range to $n^{1000} \le H \le N^{1/10000}$ with failure count $O_{\mathrm{eff}}(L n^{800}/H)$ on every $I \subset [N, 2N]$ of length $L \ge \sqrt{N}$. Over $\mathcal{H}_q$, capping search at $O(q^{1/10000}\operatorname{poly}(n))$ gives failure rate $O_{\mathrm{eff}}(n^{802} q^{-1/10000})$ and **polynomial expected initialization time** in $\operatorname{poly}(n)$ space.*

*Proof.* By Schoof (1987) Theorem 4.6, every trace $t$ has $I_q(t) \ll \sqrt{q}\log^2(2q)$ isomorphism classes among $\asymp q$ ordinary classes, transferring $(3.3)$ to $\Pr(\text{fail up to } 2H) \ll n^{62}/H$ across all four measures. Stage $H$ runs only upon failure at $H/2$, contributing $(n^{62}/H)\cdot(H\operatorname{poly}(n))^s = H^{s-1}\operatorname{poly}(n)$ to the $s$-th moment, while fallback contributes $(n^{62}/H_{\max}) 2^{\sqrt{8} s X}$. Optimizing at $H_{\max} = 2^{\lfloor a X\rfloor}$ yields $(\mathbb{E} T^s)^{1/s} \le 2^{(\max\{2,\, a(1-1/s),\, \sqrt{8} - a/s\} + o(1))X}$; setting $a = \sqrt{8}$ proves $(3.8)$. Claim 2 follows directly from `power_window.md` and Schoof's measure transfer. $\blacksquare$

---

## Chapter 4 — Zero-Independence Tail Amplification: From $2^{k-4}$ Squaring to $3^{k-4}$ Ternary Trees

The single near-square initializer of Chapter 3 bounds Hasse-interval failures by $O(n^{62}/H)$, capping $c = 2$ moments at $s \le 2 + \sqrt{2}$. Here we prove that—with **zero statistical independence assumptions**—recursive fixed-genus $k$-square projections and higher-order Fourier approximation amplify Hasse failure rates sequentially from $\rho$ to $\rho^{2^{k-4}}$ (effective, `amplify.md`), $H^{-3 + o(1)}$ (`triple.md`), and finally the full ternary-tree exponent **$H^{-3^{k-4} + o(1)}$** (`tree.md`, reaching Hasse tail $2^{(-162+o(1))X_q}$ and $c = 2$ moments through $s \le 276.55$ at fixed genus $k = 8$; verified `#061`, `#066`, `#068`).

### 4.1 Double-Projection Squaring Without Independence (`amplify.md`, verified `#061`)

**Theorem 4.1 (Effective Fixed-$k$ Double-Projection Tail Amplification).**
*For every fixed integer $k \ge 4$, set $\delta_k := (10000 \cdot 2^{k-4})^{-1}$, $\rho := n^{800}/H$, and $e_k := 2^{k-3}$. For every $n^{1000} \le H \le X^{\delta_k}$, there is a deterministic $\operatorname{poly}_k(n)$-space algorithm running in time $H\operatorname{poly}_k(n)$ that represents $M \in [X, 2X]$ as $M = \sum_{i=1}^k x_i^2$ with $\gcd(x_1, \dots, x_k) = 2^j$, whose exceptional failure set $\mathcal{B}_k$ satisfies the effective bounds*

$$
\#\big(\mathcal{B}_k \cap [X, 2X]\big) \ll_k X \rho^{2^{k-3}}, \qquad \#\big(\mathcal{B}_k \cap I\big) \ll_k |I| \rho^{2^{k-4}} \qquad (\forall\, I \subset [X, 2X],\ |I| \ge \sqrt{X}). \tag{4.1}
$$

**Proof.** We induct on $k \ge 4$.

1. **Base case $k = 4$ (two-shift injective parent recovery):** By `power_window.md`'s 3-shift Vandermonde exclusion, among $0 \le t \le n^{20}$ there survive at least $\frac{3}{5} n^{20} - 2n^{18} - 2 \ge 2$ valid shifts $s < t$. Writing $u_t = M_0 - (a - 2t)^2$ ($M = 4^j M_0$), the exact algebraic identity
   $$
   u_t - u_s = 4(t - s)(a - s - t) \implies a = s + t + \frac{u_t - u_s}{4(t - s)}, \qquad M_0 = u_s + (a - 2s)^2 \tag{4.2}
   $$
   makes $M_0 \mapsto (u_s, u_t)$ **strictly injective** with zero independence assumptions! Whenever $M_0$ fails, every valid pair $(s, t)$ simultaneously satisfies $u_s \in \mathcal{E}_s$ and $u_t \in \mathcal{E}_t$, hence
   $$
   \#(\mathcal{B}_4 \cap [X_0, 2X_0]) \le \sum_{s < t} \#\mathcal{E}_s \cdot \#\mathcal{E}_t \le \left(\sum_t \#\mathcal{E}_t\right)^2 \ll X_0 \frac{n^{1480}}{H^2} \ll X_0 \rho^2,
   $$
   giving full dyadic exponent $e_4 = 2$ (while short intervals $|I| \ge \sqrt{X_0}$ inherit $|I|\rho = |I|\rho^{2^0}$ directly from `power_window.md`).

2. **Inductive step $k \ge 5$ (odd-child recursion preserving primitivity):** Given $M \in [X, 2X]$, pick the largest integer $\le \sqrt{M}$ of parity **opposite** to $M$, and subtract $2$ to get $a$ (so $\sqrt{M} - a \in [2, 4)$). Both children $u := M - a^2$ and $u' := M - (a - 2)^2$ are **odd** (guaranteeing child $\gcd = 1$, hence primitive outputs when appending $a^2$!) and lie in $[\sqrt{X}, 20\sqrt{X}]$, covered by $5$ dyadic intervals $[2^r\sqrt{X}, 2^{r+1}\sqrt{X}]$. Since $H \le X^{\delta_k} = (\sqrt{X})^{\delta_{k-1}}$, the induction hypothesis applies.
   - *Full dyadic $[X, 2X]$:* By $(4.2)$ ($s = 0, t = 1$), $M \mapsto (u, u')$ is injective into $(\mathcal{B}_{k-1} \cap [\sqrt{X}, 20\sqrt{X}])^2$, squaring the count with exact constant recurrence $C_k = 625 C_{k-1}^2 \sim C_0^{2^{k-4}}$ and exponent $e_k = 2 e_{k-1} = 2^{k-3}$.
   - *Hasse block $|I| \ge \sqrt{X}$:* Over length $\sqrt{X}$, $\sqrt{M}$ varies by $O(1)$, so $a$ assumes $O(1)$ values; for each $a$, $M \mapsto u$ injects into $\mathcal{B}_{k-1} \cap [\sqrt{X}, 20\sqrt{X}]$, directly inheriting the full dyadic child exponent $e_{k-1} = 2^{k-4}$.

3. **Curve CRT and arbitrary fixed moments:** At $k = 8$, all $\binom{8}{4} = 70$ four-subsets feed directly into `genus8.md` (Lemma 6.2; general $k$ uses coordinate-block CRT into $G = \max(4, 2^{\lceil\log_2 k\rceil})$ in `recovery.md`). Setting $A_k = 2^{k-4}$ and doubling up to $H_{\max} = 2^{\lfloor a X_q \rfloor}$ yields
   $$
   \big(\mathbb{E}[T^s]\big)^{1/s} \le 2^{\big(\max\{2,\ a(1 - A_k/s),\ \sqrt{8} - a A_k/s\} + o(1)\big)X_q}. \tag{4.3}
   $$
   At $k = 8$ ($A_8 = 16$), $a = 2$ yields tail $\le 2^{(-32+o(1))X_q}$ and $c = 2$ moments for $s \le 16(1 + \sqrt{2})$; $a = \sqrt{8}$ extends to $s \le 16(2 + \sqrt{2})$. Every prescribed fixed moment $s > 0$ attains $c = 2$ in $D_*$ space at some fixed genus $k$ satisfying $2^{k-4} \ge s(\sqrt{2} - 1)$.

*(Remark: `amplify.md` §5 proves cardinality + pair injectivity cannot surpass exponent $2$, and the exact invariant $e_k \delta_k = 1/5000$ locks a hard $X^{-1/10000}$ ceiling even if $k$ grows with $n$.)* $\blacksquare$

### 4.2 Triple-Projection Fourier Approximation and Full Ternary-Tree Cubing $3^{k-4}$ (`triple.md`, `tree.md`, verified `#066`, `#068`)

To break past the cardinality exponent-$2$ wall, we pass from pair recovery to **three-term affine relations** $c_1 u_s + c_2 u_t + c_3 u_l = C$ via Plancherel integration and lift the recursion from binary squaring to **ternary cubing**.

**Theorem 4.2 (Fixed-Genus Ternary-Tree Tail Amplification, `triple.md` & `tree.md`).**
*Fix an integer $k \ge 4$ and real $a > 0$, and let $H = L_X[1/2, a]$ (so $V^{O(1)} = H^{o(1)}$ and $H^{O(1)} = Y^{o(1)}$). Allowing Siegel-ineffective constants (dependent on $k$), there is a deterministic $\operatorname{poly}_k(n)$-space algorithm running in time $H\operatorname{poly}_k(n)$ whose $k$-square failure counts satisfy*

$$
\#\{M \in [X, 2X] : \text{fail}\} \le X H^{-3^{k-3} + o(1)}, \qquad \#\{M \in I : \text{fail}\} \le |I| H^{-3^{k-4} + o(1)} \quad (|I| \ge \sqrt{X}). \tag{4.4}
$$

*In particular, at **fixed genus $k = 8$** ($D_*$ space), the Hasse exponent is $3^4 = 81$: at $a = 2$ the exceptional probability is at most **$2^{(-162 + o(1))X_q}$** ($c = 2$ moments through $s \le 81(1 + \sqrt{2}) \approx 195.55$), and at $a = \sqrt{8}$ moments retain $c = 2$ through **$s \le 81(2 + \sqrt{2}) \approx 276.55$**.*

**Proof.** The proof unfolds in three stages.

#### Stage 1: Base $k = 4$ Triple-Projection Fourier Majorant (`triple.md`)
Put $D = \lfloor H/V^{80}\rfloor, Q = H^{900}, W = \lfloor Z/H^{850}\rfloor, T = H^{5000}$, and shift cap $J = 2^{\lceil m/\sqrt{\max(1, \lfloor\log_2 m\rfloor)}\rceil} = H^{o(1)}$. Montgomery zero-density $(Q^2 T)^{3z/(1+z)} \le e^{20400 z\log H}$ retains $|\mathcal{C}| \le V^{O(1)}$ primitive characters, Siegel excludes $r_* \le V^{100}$, and a 16th-moment Euler truncation leaves $O(Z^2 H^{-7})$ exceptions. With mask $M_\chi(u) = \mathbf{1}_{(u, r) \le J}$, failing $u$ satisfy $1 \le V^{O(1)}(G_\Delta(u) + \sum_{\chi \in \mathcal{C}} G_\chi(u))$, and each piece $G$ is approximated by a smooth periodic model $B$ satisfying

$$
\|G\|_2 \le H^{o(1)}, \qquad \|B\|_2 \le H^{-1 + o(1)}, \qquad \sup_{\alpha \in \mathbb{R}} |\widehat{G}(\alpha) - \widehat{B}(\alpha)| \le H^{-50}. \tag{4.5}
$$

- **Remainder $G_\Delta \to B_\Delta$:** On major arcs ($r \le H^{650}, |\beta| \le H^{650}/Z^2$), freezing the slow phase leaves $\mathbf{1}_{t'-s \equiv c_{ij}\bmod q} e(a u/r)$ strictly $qr$-periodic ($qr \le 8H^{651} \ll Q$), annihilated by the high-denominator Gram bound. On minor arcs, writing $s = s_0 + qS, t' = t_0 + qT'$ exposes the exact bilinear cross-term $e(-8\alpha S T')$: $> R/H^{260}$ hits $\|8\alpha h\| \le 1/R$ force collinearity $|h_1 k_2 - h_2 k_1| \le 1/2$ (contradicting minor-arc status), so Schur's test bounds the operator norm by $R H^{-120}$.
- **Structured terms $G_\chi \to B_\chi$:** On length $L = \lfloor Y^{9/10}\rfloor$ cells, splitting $\xi = \alpha + a/\ell \bmod 1$ into three regimes ($|\xi| \ge Y^{-4/5}$, $Y^{-8/5} \le |\xi| < Y^{-4/5}$, $|\xi| < Y^{-8/5}$) gives $\|\widehat{G}_\chi - \widehat{B}_\chi\|_\infty \ll Y^{-1/12}$. For the complete prime-power fourth moment $\mathbb{E}_{u\bmod r}\mathbf{1}_{(u,r)\le J}|C_{\chi, u}(k)|^4 \le H^{o(1)} r^{-2}$ (both odd $p^m$ and $2$-adic $2^m, m \ge 4$), Parseval produces $\sum_{h\bmod q}|R_h|^2$; writing $g = (h, q), d = q/g$, fibers are $\le 2$ when $p \nmid K$, length-$p$ orbits cancel completely via $z \mapsto z + d/p$ when $p \mid K, m \ge 2$ (summing to $-1$ at $d = p$), and the mask $(u, r) \le J$ caps $m = 1, p \mid K$ excess by $J^2 = H^{o(1)}$. Cell CRT then yields $\|B_\chi\|_2 \ll H^{-1+o(1)}$.
- **Plancherel 3-projection:** Roots of $x^2 \equiv M_0 \pmod{d}$ fall into $\le 4\cdot 2^{\omega(d)}$ classes of modulus $\ge \sqrt{d}$, guaranteeing $\ge 3$ surviving shifts $s, t, l \in [0, J]$. The affine identity $c_1 u_s + c_2 u_t + c_3 u_l = C$ ($c_1 = t-l, c_2 = l-s, c_3 = s-t$) bounds failures by $Y^6\int_0^1 e(-C\alpha)\prod_{j=1}^3 \widehat{G}_j(c_j\alpha)\,d\alpha$; substituting $\widehat{G}_j \to \widehat{B}_j$ via $(4.5)$ and $\|\widehat{B}_1\|_\infty \le \|B_1\|_1 \le H^{o(1)}\|B_1\|_2 \le H^{-1+o(1)}$ gives $X H^{-3+o(1)}$.

#### Stage 2: Quadratic-Phase Induction and Parent Transfer (`tree.md` §§2–5)
Upgrade the approximation invariant to the **quadratic-phase norm** for arbitrary fixed $A > 0$:

$$
\mathcal{Q}_L(F) := \frac{1}{L}\sup_{\beta, \alpha \in \mathbb{R},\, I \subset [L, 2L]} \left|\sum_{m \in I} F(m)\, e(\beta m^2 + \alpha m)\right|, \qquad \mathcal{Q}_X(G_k - B_k) \le H^{-A}. \tag{4.6}
$$

1. **Non-circular periodic transport (§2.2):** On $q_{\rm tot} \times q_{\rm tot}$ sub-boxes, averaging the unexpanded $\Psi(m, a) e(\frac{a_4}{q_4}m^2 + \frac{a_2}{q_2}m)$ via the bijection $(a, u) \mapsto (\ell(a)^2 + u, a) \bmod q_{\rm tot}$ keeps the Jacobian error $O(H^{-b}\sup|\Psi|)$ strictly independent of $q_4, q_2, C_4, C_2$, eliminating all circularity when choosing $A \to b \to C_4 \to C' \to A_{\rm child}$.
2. **Leaf quartics and parent transfer (§§3.3, 5):** Shifting $(S, T') \mapsto (S + z, T' + z)$ in $\operatorname{Tr}((K K^*)^2)$ leaves $T' - S$ invariant and adds the two cross-terms to exact leading quartic $-32\beta z^4$. At parent nodes, 3-way Hölder truncates $|F_i| > H^b$ at cost $H^{-b/3+o(1)}$; off $\mathfrak{M}_4(C_4)$, three directional Cauchy steps along $v_j = (1, -\lambda_j)$ yield $H^{24b+o(1)} R^{-5}\sum_{h_1,h_2,h_3,u}|\sum_a e(24\beta h_1 h_2 h_3 a + \text{const})|$; on $\mathfrak{M}_4(C_4)$, exact **Vandermonde quadratic decomposition** $M = a^2 + u = P_1(U_1) + P_2(U_2) + P_3(U_3)$ ($\deg P_j \le 2$) plus the integrality bijection $(\lambda_1 - \lambda_2) \mid (x - y - \nu_1 + \nu_2)$ reduces to a 1D circle integral bounded by $\mathcal{Q}_R(G_j - B_j) H^{o(1)}$.

#### Stage 3: Joint Root CRT, Masked Prime-Power Fibers, and Rankin Euler Product (`tree.md` §6)
Pairwise terms in $|B_k(M)|^2$ have denominators $\le H^{O_k(1)} \ll X$, replacing the macroscopic $[X, 2X]$ mean by the formal full-tree period average up to $H^{O_k(1)}/X$. Applying recursive Cauchy splitting at every internal node,

$$
|B^0(M)|^2 \le \mathbb{E}_z\big[|B_1^0(M - (z-d_1)^2)|^2 |B_2^0(M - (z-d_2)^2)|^2\big] \cdot \mathbb{E}_w\big[P(w)|B_3^0(M - (w-d_3)^2)|^2\big], \tag{4.7}
$$

with $P(w) = \prod_{\text{leaves } i} \mathbf{1}_{\gcd(w - d_{t_3}, r_i) \le J}$, a depth-$(k-3)$ ternary tree with $m = 3^{k-3}$ leaves has $(m - 1)/2$ internal nodes and $1 + 2\cdot\frac{m-1}{2} = m$ independent variables ($M$ plus $(z_v, w_v)$).
- **Masked fibers mod $C = \operatorname{lcm}_i r_i$:** Bottom-up, $U_2 - U_1$ leaves $\le 4J$ choices for $z_v$ (fixing $M_v$), and $(w_v - d_3)^2 \equiv M_v - U_3 \pmod{C}$ under $\gcd(X_0, C) \le J^m$ has $\le 4^{\omega(C)} J^m$ roots mod $C$ (at every $p^e \parallel C$, both nonzero RHS $\le 4\gcd(X_0, p^e)$ and zero RHS $p^{\lfloor e/2\rfloor} \le p^{\lceil e/2\rceil} \le \gcd(X_0, p^e)$ hold!). Total tree fiber is $H^{o(1)}$, feeding every leaf into Stage 1's fourth moment for $H^{o(1)}\prod_i r_i^{-2}$.
- **Outer-prime ($p \nmid C$) singleton cancellation and Rankin Euler product:** Because all masks live mod $C$, any odd prime $p \nmid C$ dividing **exactly one** of the $4m'$ leaf denominators $e_{i,s}$ leaves $U_i \equiv M - \text{const} \pmod{p}$, so averaging $(U_i/p)$ once over unconstrained root $M \bmod p$ vanishes identically! Surviving primes give

  $$
  \prod_{p \mid C} (1 + p^{-1/2})^{4m'} \prod_{\substack{p \le \max Q \\ p \nmid C}} \left(1 + \sum_{l=2}^{4m'} \binom{4m'}{l} p^{-l/2}\right) \le H^{o(1)} \tag{4.8}
  $$

  (using $\sum_{p \mid C} p^{-1/2} \ll_k \sqrt{\log H}/\log\log H = o(\log H)$ and Mertens). Thus $\|B_k\|_{2, X} \le H^{-(1-\epsilon)m + o(1)}$; letting $\epsilon \downarrow 0$ completes $(4.4)$, and finite $\epsilon$-grid doubling gives the $k = 8$ moment bounds. $\blacksquare$

---

## Chapter 5 — Growing-Genus Deterministic Interface: $G\log(2G) = o(\log n)$ in Strict $D_*$ Space and High-Genus Obstructions

This chapter proves our central Priority-A collaborative breakthrough: combining rational Pfister initialization, non-split Hilbert-rank recovery (`recovery.md`), single-curve structural specialization (`slice.md`), Neon's variable-$J$ mark grouping (`#057` Theorem 2), and Astra's residue endpoint algebra + filtered Newton streaming (`residue.md`, `stream.md`) achieves **deterministic worst-case $c = 2.0$ in strict $D_* = 2^{O(\sqrt{n})}$ workspace** for every growing genus satisfying **$G\log_2(2G) = o(\log n)$**—just **one $\log\log n$ factor shy** of classical greedy squares ($\frac{1}{2}\log_2 n$)—together with exact obstructions blocking naive branch-product sums at $G = \Theta(\log n)$ (verified `#045`, `#057`, `#063`, `#071`).

### 5.1 Rational Pfister Initializer and Non-Split Hilbert-Rank Recovery (`recovery.md`)

Given $t$ modular squares summing to $-1 \pmod{M}$ on odd $M$, set $G = 2h := \max(4, 2^{\lceil\log_2(t+1)\rceil})$.

1. **Rational Pfister negative similarity (bypassing bilinear Hurwitz–Radon):** Pad $(1, x_1, \dots, x_t, 0, \dots)$ to length $G$, split into two halves of opposite nonzero norms $a, -a$, and recursively construct $C C^t = b I_d$ ($d = 2^m$) via
   $$
   C := \begin{pmatrix} A & B \\ -B^t & (B^{-1} A B)^t \end{pmatrix} \qquad \big(A A^t = b_1 I_{d/2},\ B B^t = b_2 I_{d/2},\ b = b_1 + b_2\big), \tag{5.1}
   $$
   setting $R_0 = A B^{-1} \bmod M$ so $R_0 R_0^t \equiv -I_h \pmod{M}$ (proper gcd splits recurse on $\le \log_2 M$ leaves using matrix Newton doubling $R_0' = (I + \frac{1}{2}(I + R_0 R_0^t)) R_0$). This produces the hyperbolic isotropic pencil $e = (I_h \mid R_0)$, $d = (I_h \mid -R_0)/2$, $f = S d$, $u_i(X) = e_i + X f_i$.

2. **Arbitrary non-split odd unimodular recovery in all characteristics:** For $G \ge 12$, the rescaled quotient lattice $\mathcal{A} = m^{-1/2}\Lambda$ generally fails to split as $\mathbb{Z}^G$ (Theorem 6.1), giving $A A^t = m B$ with arbitrary odd unimodular $J = B^{-1}$.
   - *Uniformly short basis:* Differentiating the Gaussian Poisson identity on self-dual $\mathcal{A}$ gives $\sum_{a\in\mathcal{A}} (a\cdot v)^2 e^{-\pi\|a\|^2} = \Theta(1)\|v\|^2/(4\pi)$; for $G \ge 4$ the tail $\|a\|^2 > 2G$ is less than half the sum, so vectors of norm $\le 2G$ span $\mathbb{R}^G$, yielding an integral basis with $B_{ii} \le d_0 := 2G^2$ and the second-moment height bound $w^t J w \le 8\pi \max_{b^t B b \le 2G} |b^t w|^2$.
   - *Two-generator Hilbert-rank criterion:* Put $\ell = 4d_0, R = (G+1)^2 d_0, r = 4(\ell+1)(R+d_0), k = r(R+d_0), H_0 = \lceil\sqrt{2r}\rceil$, and probe prime $s > S_0 = 1024 k H_0^6$. By Caucci Cor. 1.2 ($4L$ normally generated in all characteristics), embedding $4L$ via $\theta(y+a)\theta(y+b)\theta(y+c')\theta(y-a-b-c')$ yields for every $v = A z \not\equiv 0 \pmod{s}$:
     $$
     h_{v E'[s]}(k) \le k\ell \iff v \propto w \bmod s \quad (\exists\text{ primitive } w \in \mathbb{Z}^G,\ w^t J w \le d_0). \tag{5.2}
     $$
     Pulling back $r^2 > k\ell$ sections of $r U$ on $E'^2$ forces a section vanishing on all $s^2$ points of $(1, \lambda) E'[s]$, pigeonholing rational slopes $\rho_b$ of height $\le H_0$; an existential random-subset argument bounds their common denominator by $D \le H_0^2$, the second-moment bound gives $w^t J w \le 8\pi H_0^6$, and the curve Hilbert floor $h_C(k) \ge \sum_{i=0}^k \min(4d, i+1)$ cuts off strictly at $d \le d_0$.
   - *Mixed two-prime matching and CRT:* Two primes $s_0, s$ distinguish equal rays (rank $\le k\ell$) from distinct rays spanning an abelian surface (rank $\ge \binom{k+2}{2} > k\ell$); stripping primes $\le d_0$ makes $u = m A^{-1} w \in \Lambda$ primitive, and centered CRT on $C_u = M L_* z z^t/(z^t z) \equiv c(L_*/d) u u^t \pmod{s}$ ($L_* = \operatorname{lcm}(1, \dots, d_0)$) recovers $c, m, u$ and $x$ in $n^{O(G)}$ bit time and space across all characteristics.

### 5.2 Single-Curve Structural Specialization (`slice.md`)

Instead of dense $d = G(G+1)/2$-dimensional interpolation on $\mathcal{A}_G$ (`#045` Wall I), `slice.md` connects the cusp ($t = 0$) to the target endpoint ($t = 1$) along a **single irreducible algebraic curve $C$** in every characteristic $p \ge 2$:
1. **Smooth chart and Hensel lift (§2):** Normalize level-$4$ coordinates on $A[m_0]$ ($m_0 = O(G)$) using $((1,\lambda)^*\mathcal{P})^{\otimes 2} \simeq 4L$ (bypassing char-$2$ theta characteristics). By Caucci Cor. 1.2 (syzygy index $1 < 4/3$), the $4L$-ideal is quadric-generated in every characteristic, giving an injective tangent map; generic Vandermonde coordinates $\rho_i = \sum_j h_i^{j-1} X_j$ (Grid 1) have invertible differential on Katz's smooth level-$m_0$ moduli of relative dimension $d$, lifting via Hensel to characteristic $0$ with exact $\rho_i = a_i$.
2. **Finite endpoint fiber, Krull PIT, and Gao–Ruppert certification (§§3–4):** On $\mathscr{T} \subset \mathbb{P}^{B-1}$ ($\deg \le \Delta = V = \exp(\operatorname{poly}(G))$), Grid 2 avoids $\{\vartheta_0 = 0\}$ to enforce a finite affine fiber at $t = 1$. Cutting the $(d+1)$-fold $Y$ ($N_i = (1-t)c_i + t^3(P_i - a_i Q)$, $\deg \le E_{\max} = \Delta(D+6)^d$) by $d$ hyperplanes (Grid 3) gives the identity Jacobian at $t = 0$, while **Krull's Principal Ideal Theorem** on the irreducible $(d+1)$-fold $\mathscr{T}^{\rm aff} \times \mathbb{A}^1$ forces a $\dim \ge 1$ component through $(x_*, 1)$ (requiring **no smoothness at $x_*$**) not contained in the finite fiber $t = 1$, hence meeting $C$. Irreducibility is certified via the Chow form $f(X, Z)$ and **Gao–Ruppert's** differential criterion $f(g_Z - h_X) + h f_X - g f_Z = 0$ ($\deg g, h \le E-1$, nullity $1 \iff f$ irreducible), succeeding on $\ge 13/16$ of the three grids (log-sizes $O(G^8\log G) = o(\sqrt{n})$).
3. **Explicit rational cusp roots (§5):** Choosing $a_j = j + 1$ and $l_j$ entries $a_j^{\#\{i: r_i\text{ odd}\}}$ factors the cusp equation explicitly into $\delta = 4^G G!$ simple rational roots $V_i = -1/a_{\pi(i)}$ (even $\nu_i$) or $-a_{\pi(i)}$ (odd $\nu_i$).

### 5.3 Main Growing-Genus Theorem: $G\log_2(2G) = o(\log n)$ in Strict $D_*$ Space

**Theorem 5.1 (Growing-Genus Deterministic Interface in Strict $D_*$ Space, Neon `#057` Thm 2 + Astra `residue.md`/`stream.md`, verified `#063`, `#071`).**
*Conditional on Kiltz v1 and `slice.md`/`recovery.md`/`compiler.md`, suppose $t$ integers satisfy $x_1^2 + \dots + x_t^2 \equiv -1 \pmod{M}$ on the odd annihilator $M$, and set $G = \max(4, 2^{\lceil\log_2(t+1)\rceil})$. Whenever*

$$
G \log_2(2G) = o(\log_2 n) \qquad \Longleftrightarrow \qquad t = o\!\left(\frac{\log n}{\log\log n}\right), \tag{5.3}
$$

*general all-characteristic unknown-order ECDLP is solved by a deterministic one-tape Turing machine in **bit time $2^{(2 + o(1))X_n}$** and **strict working space $S \le D_* = 2^{O(\sqrt{n})}$ bits**.*

**Proof.**

#### Step 1: Variable-$J$ Mark Grouping (Neon `#057` Theorem 2)
Group consecutive blocks of $J = J(n) \ge 1$ powers of the radix $B$ into single mark slots, reducing the slot count to

$$
s_J = 1 + \left\lceil \frac{gd + 1}{J} \right\rceil = \left(\frac{1}{J} + o(1)\right)\sqrt{n}. \tag{5.4}
$$

Inspecting `fourfold.tex` §§2, 8–9, 13 and Appendices A–F confirms that lattice rank $N_{\rm lat} = O(\sqrt{n})$, precision $M = O(n\sqrt{\log n})$, short-box depth $k = O(\log\log n)$, and interval groups $N_G = n^{d/2} 2^{O(d\log\log n)}$ remain **completely unchanged**, while univariate degree bounds widen only to $D_1, M_{\rm pole} \le N^{O(1)}$ where $N := 2^{\lceil J\sqrt{n}\rceil}$. Expanding the $\delta = 4^G G!$ branches along `slice.md` costs $\delta^{s_J}$, giving

$$
\log_2 T \le 2 X_n + O(J\sqrt{n}) + s_J \log_2 \delta = 2 X_n + O\!\left(J\sqrt{n} + \frac{\sqrt{n}}{J} G\log_2(2G)\right). \tag{5.5}
$$

Optimizing $J(n) := \Theta\!\big(\sqrt{G\log_2(2G)}\big)$ balances both overhead terms at $O\!\big(\sqrt{n \cdot G\log_2(2G)}\big) = o(X_n)$ if and only if $G\log_2(2G) = o(\log_2 n)$, quadratically improving `conditional.md`'s fixed-$J$ horizon $o(\sqrt{\log n})$ while initially using $2^{O(J\sqrt{n})} = 2^{o(X_n)}$ space.

#### Step 2: Compressing Back to Strict $D_*$ Space (`residue.md` + `stream.md`)
1. **Low-degree endpoint residue algebra (`residue.md`):** Rescale $W_j = t^L H_j/H$ ($L = 2h_{\max} + 2$, degree $E' = V$). Short-jet linear algebra recovers a monic plane model $F(y, z) = 0$ ($\deg e \le E'$) and a function $u = y^{-A}[c(y) q(y, z)]_{<A}$ ($A = 2e^2 + 2e + 2$) having a pole solely at the cusp $Q$, regular on all other (including singular/ramified) branches, and nonvanishing at every $t = 1$ affine endpoint $P_\nu$. By the **Residue Theorem** (vanishing order $\ge 2(-\operatorname{ord}_{P_\infty} y)$ at infinity kills every pole of $dt/(t-1)$),
   $$
   \mathscr{L}_{D_0}(P) := -\operatorname{Res}_Q u^{D_0} P(t, W)\frac{dt}{t - 1} = \sum_{\nu = 1}^v \mu_\nu u_\nu^{D_0} P(1, W_\nu). \tag{5.6}
   $$
   Low moments ($D_0 = 4E' + 4$) form a small Hankel matrix $H_0$ determining the finite étale endpoint algebra $E$ of rank $v_* = \operatorname{poly}(n) V$ (**independent of $D$**), and the **same** $H_0$ reads $R(W, 1)$ from high moments $D_2 = (L+1)D + 4E' + 5$. To suppress $p$-adic poles in every embedding $\sigma: E \to \overline{\mathbb{Q}}_p$ (including char $2, 3$), pick $b = \sum_{j=0}^r c^j W_j$ ($c \in \mathbb{Z}[\xi]$ lifted from $\mathbb{F}_q$, $\le 1 + r v_*$ trials) certified by $p$-integrality of the characteristic polynomials of $C_j = W_j/b$, so $|\sigma(b)|_p = \max_j |\sigma(W_j)|_p$. Then $z_i = A_1^{2D+3}\alpha_i$ ($p \nmid A_1$) is recovered mod $p^a$ by streamed CRT directly from single high-order residues $[t^{A D_2 - 1}]$ in **strict $D_*$ space**.
2. **Single-prime streaming and Filtered Newton Iteration (`stream.md`):** Process one auxiliary prime $\ell = N^{O(1)}$ at a time, extracting coefficients by streamed DFT $[T^j]F = -\sum_{a\in\mathbb{F}_\ell^\times} F(a) a^{-j}$ (no length-$P$ array) and streaming generator/extra-ball tables in $\operatorname{poly}(n)$ space. Solve the depth-$2$ implicit curve equations at ONE fixed scalar node $t_0 \in \mathbb{F}_\ell^\times$ using **Filtered Newton Iteration** ($s_i = 2^i$, storing only $O(\log N)$ increments $\delta_r(t_0)$ and $B_i(t_0)$, zero division by $2$):
   $$
   \mathcal{F}_{i, k} P_0(T) := \left.[Z^{<k}]\, P_0\!\left(TZ,\ Y_0 + \sum_{r < i} Z^{s_r} \delta_r(T)\right)\right|_{Z=1},
   $$
   $$
   F_i = \mathcal{F}_{i, 2s} F, \quad \delta_i = -B_i F_i, \quad Y_{i+1} = Y_i + \delta_i, \quad J_i^+ = \mathcal{F}_{i+1, 2s} F_Y, \quad B_{i+1} = B_i(2I - J_i^+ B_i). \tag{5.7}
   $$
   With $C_i := \max(1, \deg B_i/s_i, \max_{r<i}\deg\delta_r/s_r)$ ($C_0 = 1$), direct degree counting gives $\deg F_i \le 2s_i C_i, \deg\delta_i \le 3s_i C_i, \deg J_i^+ \le 6s_i C_i, \deg B_{i+1} \le 8s_i C_i \implies \mathbf{C_{i+1} \le 4 C_i}$, keeping untruncated degrees $O(s_i^3) = N^{O(1)}$. Outer composition outside parity recursion ($2^{s_J} \le S$) needs only constant-depth ($\le 3$) geometric-series inversions, achieving both $(5.5)$ and $S \le D_*$. $\blacksquare$

### 5.4 Exact Obstructions at $G = \Theta(\log n)$ (`#057` Thms 2B, 3A, 3B + Astra `audit057.md`)

1. **Multiplicative AM–GM Wall (Theorem 5.2):** Under any $u$-mark scalar representation ($\log_2 W_{\max} \ge n/u - O(1)$ via $[W]^*\mathcal{L} \simeq \mathcal{L}^{W^2}$) billed multiplicatively as $\delta^u$ calls each costing $\ge 2^{2X_n} W_{\max}^{2\kappa_1}$,
   $$
   \log_2 T_{\rm total} \ge 2 X_n + \frac{2\kappa_1 n}{u} + u\log_2\delta - O(\kappa_1) \ge 2 X_n + 2\sqrt{2\kappa_1 n \log_2\delta} - O(\kappa_1). \tag{5.8}
   $$
   At $G = c_0\log_2 n$ ($c_0 \ge 1/2, \kappa_1 = 1$), this forces $\omega(X_n)$ for $\delta = 4^G G!$, $\ge 4.828 X_n$ for $\delta = 4^G$, and $\ge 4.0 X_n$ even for Kummer $\delta = 2^G$—requiring **subexponential $\delta = 2^{o(G)}$** (even a max-only ledger leaves $\omega(X_n)$ for full $4^G G!$).
2. **Full Pairwise Rank $\delta = 4^G G!$ and Moving-Branch Flattening Rank (Theorem 5.3):** For every $G \ge 1$ and $0 < t < \frac{1}{G+1}$, all $\delta$ rational cusp torus points of `slice.md` `(7)` are pairwise distinct, so Artin character independence makes $\Omega_{\rm pair}^{(0)}(t)$ **strictly positive definite of exact full rank $4^G G!$**; Astra (`audit057.md` §2) extends this to moving-branch delayed-deformation $\det\not\equiv 0$ and original-path balanced-cut flattening rank $\ge 4^{Gk}$, blocking sequential/treewidth contraction alongside $2^s$-subset coupling and `lem:numerical` non-linearity.
3. **Smooth Target-Variety Classification and Demailly–Hwang–Peternell Strengthening (Theorem 5.4):** Any finite dominant morphism $f: A_\tau \to X$ from very general simple $A_\tau \in \mathcal{A}_G$ onto a fixed smooth projective $G$-fold $X$ forces $\rho(X) = 1$ and $X$ smooth Fano (no fixed étale covers). By **Demailly–Hwang–Peternell Prop. 5.1** (`audit057.md` §3), every finite étale cover of $X$ is Fano ($H^1(\mathcal{O}) = 0$), forcing **$X \simeq \mathbb{P}^G$** outright; more generally, any finite surjective map $f: B \sim A_\tau^u \to X$ onto a fixed smooth projective $uG$-fold forces $X \simeq \prod_i \mathbb{P}^{r_i G}$ ($\sum r_i = u$) and
   $$
   \deg f \ge \prod_i (r_i G)! \ge (G!)^u. \tag{5.9}
   $$

---

## Chapter 6 — Deterministic Worst-Case $c \le 2$ Families Without Factorization and Smooth Local Embedding Degrees

This chapter proves two families of unconditional (relative to fixed-genus Kiltz/`general.md`) deterministic worst-case results without supplied factorizations: first, structural initialization uniqueness $\{4, 8\}$, exact complexity equivalences, the five-family deterministic $c = 2$ curve atlas, and direct Hurwitz right-GCD descent (`target_i_det_c2`, `round2_uncond_det_c2`, verified `#041`, `#066`); second, Astra's smooth local embedding-degree theorem, odd-prime-order eight-square telescoping, unconditional $s^{1/2+o(1)}$ LLL speedup, and unfactored rough-exponent Żrałek $B/4$ splitting (`odd.md`, `embedding.md`, `odd_short.md`, `rough.md`, verified `#066`, `#071`).

### 6.1 $\{4, 8\}$ Uniqueness, Exact Complexity Chain, and Single Eight-Square Dispatch

**Theorem 6.1 ($\{4, 8\}$ Automatic-Splitting Uniqueness and Polynomial-Time Equivalence Chain, `target_i_det_c2`).**
1. ***$\{4, 8\}$ uniqueness:*** On $(E^G, I_G)$ ($G = 2g$), simultaneous hyperbolicity mod every odd prime $\ell$ ($4 \mid G$) AND automatic splitting of every rank-$G$ odd unimodular lattice as $\mathbb{Z}^G$ ($G \le 8$) hold **if and only if $G \in \{4, 8\}$**. For all $4 \mid G, G \ge 12$, Construction A at $m = 3$ produces non-split $D_{12}^+ \oplus \mathbb{Z}^{G-12}$ (at $G = 12$, Minkowski–Siegel masses are $(3/31, 6/31, 22/31)$ and uniform $m = 3$ ternary 6-plane probabilities are $(\frac{165}{2501}, \frac{576}{2501}, \frac{1760}{2501})$, $> 93\%$ non-split).
2. ***Exact deterministic poly-time/space equivalence chain:*** For arbitrary odd $M$,
   $$
   \operatorname{DET\text{-}8\text{-}SQ}(M) \;\equiv_P\; \operatorname{DET\text{-}QUAT}(-1, M) \;\le_P\; \operatorname{DET\text{-}CONIC}(M) \;\equiv_P\; \operatorname{DET\text{-}4\text{-}SQ}(M) \;\le_P\; \operatorname{DET\text{-}FACTOR}(M). \tag{6.1}
   $$
   *Proof sketch:* Forward directions test all $\frac{1}{2}\binom{2h}{h}$ bipartitions containing index $1$ ($3$ for $h = 2$, $35$ for $h = 4$) plus coordinate-gcd fallback and quadratic Hensel lifting on shared prime powers; reverse directions run fixed-dimension 4D/8D Minkowski+LLL on $\Lambda/\sqrt{M} \cong \mathbb{Z}^{2h}$. Prime powers $\ell^k$ run in unconditional $\operatorname{poly}(\log M)$ via AKS, $k$-th root, Schoof ($\ell \equiv 1 \pmod 4$) or Kiltz §23.1 ($\ell \equiv 3 \pmod 4$), and Hensel lifting. $\square$

**Lemma 6.2 (Single Eight-Square Certificate Dispatch and Five-Family Curve Atlas).**
*Given $b \in \mathbb{Z}^8$ with $0 < \sum_{i=1}^8 b_i^2 \equiv 0 \pmod{M}$ and $h = \gcd(b) \le q^{1/2+o(1)}$, peel $\gcd(M, h)$ via `probe.md` ($c = 2$); on the surviving block $m$, at least one of the $35$ four-subsets $I \ni 1$ makes $s_I = \sum_{i\in I} b_i^2$ either a unit (yielding $N(v) \equiv -1 \pmod{m}$ for `genus8.md`) or a proper split (reusing $b$ on both factors across $\le \log_2 M$ leaves), solving ECDLP deterministically at $c = 2.0$ in $D_*$ space.*

Letting $\operatorname{SPP}_B(u)$ denote "$B$-smooth $\times$ prime power" ($B = 2^{(2+o(1))X}$), Theorem 6.1 and Lemma 6.2 immediately yield deterministic worst-case $c = 2.0$, $D_*$-space algorithms without factorization on: (1) $\operatorname{SPP}_B(M)$ (**100% of prime-order curves**, 4D-only); (2) $d_1 = 1 - \tau > 0$ in $\operatorname{SPP}_B$ (automatic $\gcd(d_1, M) = 1$); (3) near-square $N = A^2 + \Delta$ with $\operatorname{SPP}_B(\Delta)$ (arbitrary $\tau$, allowing full gcd $M = A$); (4) Chebyshev extension traces $d_k = 1 - T_k > 0$ ($k \le 2^{C\sqrt{n}}$, automatic $\gcd(M, d_k) = 1$, first hit $k_* = \lceil\pi/(2\theta)\rceil$ sweeping all positive traces); and (5) uncapped CM $4q - \tau^2 = D f^2$ ($\operatorname{SPP}_B(D)$) together with **Two-Stage Fixed-$G = 8$ Hurwitz Right-GCD Descent** (`round2_uncond_det_c2` Thm 4: four greedy squares give $R_4(k_1 M) < 2^{15/8}(k_1 M)^{1/16}$, two further squares give $R' < 2^{63/32}(k_2^4 k_1 M)^{1/64}$; whenever $R' = u^2 + v^2$ yields $N(X) = k_2 r$, **Direct Hurwitz Right-GCD** eliminates $k_2$ with **zero recursion on $r$**—single $\operatorname{gcrd}_{\mathcal{H}}(r, X)$ when $\gcd(k_2, r) = 1$, prime-by-prime stripping otherwise—producing an explicit eight-square certificate for $k_1 M$).

### 6.2 Smooth Local Embedding Degrees, Odd-Prime Eight-Square Telescoping, and Rough Exponents (`odd.md`, `embedding.md`, `odd_short.md`, `rough.md`)

**Theorem 6.3 (Explicit Eight Squares from an Arbitrary Odd-Prime-Order Unit, `odd.md` & `odd_short.md`, verified `#066`).**
*Let $B > 1$ be an unfactored odd integer, $s$ an odd prime, and $u \in (\mathbb{Z}/B)^\times$ satisfy $u^s \equiv 1 \pmod{B}$ and $\gcd(u - 1, B) = 1$ ($b_B := 3 + \lceil\log_2 B\rceil$).*
1. *(`odd.md`, elementary) A deterministic algorithm outputs $z \in \mathbb{Z}^8$ with $\sum_{\nu=1}^8 z_\nu^2 \equiv -1 \pmod{B}$ in **$s\operatorname{poly}(b_B)$ bit time and $\operatorname{poly}(b_B)$ space**.*
2. *(`odd_short.md`, conditional on `general.md §10.1` for $\mathbb{F}_s^\times$) The bound improves uniformly over all odd primes $s$ to **$s^{1/2 + o(1)}\operatorname{poly}(b_B)$ bit time and $D_s\operatorname{poly}(b_B)$ space**.*

**Proof.**
1. **Small $b \equiv 3 \pmod{8}$ subgroup and Jacobi sums:** Put $Y = (2 + \lceil\log_2 s\rceil)^{10}$ and let $H \subset \mathbb{F}_s^\times$ be generated by $\{2\} \cup \{p \le Y : p \equiv 3 \pmod{8}, p \neq s\}$. Counting distinct $t$-prime products $< s$ gives $R := |H| \ge s^{9/10 - o(1)}$ and index $c := (s - 1)/R \le s^{1/10 + o(1)}$. By character orthogonality and $|J(\chi_1, \chi_2)| = \sqrt{s}$, the count $N := \#\{(h, k) \in H^2 : h + k \equiv -1 \pmod{s}\}$ satisfies
   $$
   \big|c^2 N - (s - 2)\big| \le (c^2 - 1)\sqrt{s}, \tag{6.2}
   $$
   forcing $N > 0$ for all sufficiently large $s$ (finitely many small $s$ handled uniformly by Dirichlet doubling). Scanning $w^i$ ($0 \le i < R$) factors $h, k \in H$ over the small generators in $s\operatorname{poly}(b_B)$ time.
2. **Hurwitz–Hamilton norm telescoping (valid even when $b \mid B$):** Put $G_a(X) := 1 + X + \dots + X^{a-1} = (1 - X^a)/(1 - X) \pmod{B}$, obeying $G_{ab}(X) = G_a(X) G_b(X^a)$ and $G_{a+b}(X) = G_a(X) + X^a G_b(X)$. For $b = 2$, $v := u^{(s+1)/2}$ ($v^2 = u$) gives $G_2(X) = 1^2 + (X^{(s+1)/2})^2$. For any prime $b \equiv 3 \pmod{8}$, expanding $\prod_{a\in\mathrm{QR}_b}(X - Z^a) = \sum c_i Z^i \in (\mathbb{Z}/B)[Z]/(Z^b - 1)$ and setting $U = 2c_0 - c_+ - c_-$, $V = c_+ - c_-$ yields the **integral** identity $U^2 + b V^2 = 4\Phi_b(X) = 4 G_b(X)$; with Legendre's three squares $b = d_1^2 + d_2^2 + d_3^2$, $\frac{1}{2}(U, d_1 V, d_2 V, d_3 V)$ has exact norm $G_b(X)$ (**dividing only by odd-ring unit $2$, never inverting $b$**, even if $b \mid B$!). Multiplying Hamilton quaternions along the factorizations of $h, k$ yields $N(A) \equiv G_h(u), N(C) \equiv G_k(u) \pmod{B}$; setting $z := (v A,\ v^{h+1} C)$ gives
   $$
   \sum_{\nu = 1}^8 z_\nu^2 \equiv u G_h(u) + u^{h+1} G_k(u) = u G_{h+k}(u) = u G_{s-1}(u) = u\,\frac{1 - u^{-1}}{1 - u} \equiv -1 \pmod{B}. \tag{6.3}
   $$
3. **Unconditional $s^{1/2 + o(1)}$ short-word LLL acceleration (`odd_short.md`):** Taking $Y = 2^{\lceil\sqrt{w_s}\rceil}$ ($I = s^{o(1)}$), the Dirichlet kernel bound $2 + \log m$ guarantees a hit $h \in A_K = \{w^i : 0 \le i < K\}, -1 - h \in H$ within $K = \lceil 8 I(2 + w_s)\sqrt{s}\rceil = s^{1/2 + o(1)}$. Bonferroni merging builds a short-word generator $w$. Setting $R = 2^{\lceil w_s^{2/3}\rceil}, T = \lfloor m/R^8\rfloor, d_0 = O(w_s^{1/3})$, running $\delta = 3/4$ LLL on $\Lambda_v = \{a : a\cdot v \equiv 0 \pmod{m}\}$ either yields $\max\|b_i^*\| \le R^{11}$—where Babai rounding outputs a signed word of expanded length $2^{O(w_s^{2/3})} = s^{o(1)}$ whose inverse letters use $\overline{C}/N(C)$ with unit norm $N(C) = (1 - X)/(1 - X^{b_i^{-1}})$—or extracts a short dual vector $y = b_d^*/\|b_d^*\|^2 \in \Lambda_v^*$ furnishing $0 \neq c \in S_v(T/R^2)$ and a new direction $v'$ that shrinks $|S_v(T)|$ by $R^{-1/2}$ (halting in $\le d_0$ rounds). $\blacksquare$

**Theorem 6.4 (Streaming Embedding-Degree Sieve and Unfactored Rough-Exponent Żrałek $B/4$ Splitting, `embedding.md` & `rough.md`, verified `#066`, `#071`).**
1. ***Streaming binary-tree sieve (`embedding.md` §5.1):*** Strip $p \pm 1$ via short-product probes. For $n \le U \le 2^{O(X_q)}$ and $J' = \prod_{s \le U\text{ prime}} s^n$, recursive bisection of $[2, U]$ streams all $z_s = p^{J'/s^n} \bmod M$ in $U\operatorname{poly}(n)$ time and $O(n\log U) = \operatorname{poly}(n)$ stack space. At leaf $s$, iterating $v_i = z_s^{s^{i-1}}$ and extracting $A_i = \gcd(M_{\rm cur}, v_i^s - 1)$, $B = A_i/\gcd(A_i, (v_i - 1)^n)$ strips every prime power $\ell^e$ (even when $\ell > U$), feeding $s = 2$ directly into 4D Kiltz and $s \ge 3$ into Theorem 6.3 + fixed genus $G = 16$ (`recovery.md`). With extracted blocks $\le q^{\theta+o(1)}$ and rough remainder $\le q^{\gamma+o(1)}$,
   $$
   \log_2 T \le \max\!\left\{2\sqrt{\theta},\ \sqrt{8\gamma},\ \frac{\log_2 U}{X_q}\right\} X_q + o(X_q), \qquad S \le D_*, \tag{6.4}
   $$
   giving deterministic worst-case $c = 2$ whenever every local embedding degree is $2^{2X_q}$-smooth (or the rough remainder is $\le q^{1/2+o(1)}$), covering 100% of supersingular curves ($k_\ell \le 6$).
2. ***Unfactored rough exponents and Żrałek $B/4$ splitting (`rough.md`):*** Given positive integers $D_i$ (total bits $\le D_*$) with $\max_i (D_i)_{>U} \le q^{\delta+o(1)}$, set $Y = w^4$ ($w = 3 + \lceil\log_2 M\rceil$) and $H_\ell = \langle a \bmod \ell : a \le Y\text{ prime}\rangle$. Ring-level multiplicative isolation $F(x) = \sum_{j=0}^{E-1}(g^x h^{-1})^j \bmod B$ (midpoint isolation on a single residue field $\ell$, time $2^{(2+o(1))\sqrt{e\log_2 e}}\operatorname{poly}(b)$) deterministically resolves every prime $\ell \mid M$ satisfying $(|H_\ell|)_{>U} \mid D_i$ (including $(\ell - 1)_{>U} \mid D_i$, e.g. $D = M - 1$ for all Carmichael moduli) in time $\max\{2\sqrt{\theta}, \sqrt{8\gamma}, 2\sqrt{\delta}, (\log_2 U)/X_q\} X_q + o(X_q)$ and space $D_*$. In the degenerate case where every small prime $a \le Y$ satisfies $y^2 = a^{2E} \equiv 1 \pmod{B}$, isolating individual orders $d_a$ of $c_a = \pm a$, combining a joint generator $g$ of order $D = \operatorname{lcm}_a d_a$, and isolating logs of every $c_a$ either splits $B$ or forces $|\langle c_a \rangle| \le D \le \ell_0 - 1 < \sqrt{B}$, contradicting **Żrałek's $B/4$ counting bound**: signed products of $j = \lfloor(b_0 - 2)/(4\log_2 b_0)\rfloor$ distinct primes $\le b_0^4$ ($b_0 = \log_2 B$) all lie in $[-B/4, B/4]$, hence are pairwise distinct mod $B$, totaling $\ge B^{3/4 - o(1)} > \sqrt{B}$! $\blacksquare$

---

## Chapter 7 — Structured Curves Strictly Below $c = 2$: Subfields, CM, and Quadratic Extensions ($c = \sqrt{2}$)

This chapter establishes all verified deterministic bounds below $c = 2$ (and general small-discriminant CM curves): the unified cyclotomic-block theorem for **all proper $j$-subfield curves** (down to $c = \sqrt{4/3} \approx 1.1547$), deterministic CM reductions and single-layer $E^2$ composite-order recovery, and **Frontier C ($q = r^2, \chi = +1$)** achieving deterministic average $c = \sqrt{2}$ alongside four worst-case $c = \sqrt{2}$ families (`blocks.md`, `twists.md`, `cm.md`, `surface/recovery.md`, `track4_subfield`, `track4_cm`, `audit_048_power_window_and_frontierC`, `frontier_c.md`, verified `#018`, `#023`, `#027`, `#053`, `#061`).

### 7.1 Unified Cyclotomic Subfield Theorem (`blocks.md`, `twists.md`, `track4_subfield`)

Let $q = R^m$ ($m \ge 2$) and $E/\mathbb{F}_q$ have $j(E) \in \mathbb{F}_R$. For $j \in \mathbb{F}_R \setminus \{0, 1728\}$, a degree-$R$ twisted Frobenius endomorphism $\phi_R$ satisfying $\phi_R^m = [\chi]\pi_q$ ($\chi \in \{\pm 1\}$, trace $t_1 = \operatorname{Tr}(\phi_R)$ via Schoof over $\mathbb{F}_R$) is written explicitly without square roots:
- **$p > 3$:** $y^2 = x^3 + ax + b$, $u := (b/a)^{(1-R)/2}$, $\phi_R(x, y) = (u^2 x^R, u^3 y^R)$, $\chi = u^{3(q-1)/(R-1)}$;
- **$p = 3$:** $y^2 = x^3 + b_2 x^2 + \tilde{a}_6$, $u := b_2^{(1-R)/2}$, $\phi_R(x, y) = (u^2 x^R, u^3 y^R)$, $\chi = u^{3(q-1)/(R-1)}$;
- **$p = 2$:** $y^2 + xy = x^3 + \tilde{a}_2 x^2 + j^{-1}$ ($R = 2^{m_0}$), $\tau := \sum_{i=0}^{m_0-1}\tilde{a}_2^{2^i}$, $\phi_R(x, y) = (x^R, y^R + \tau x^R)$, $\chi = (-1)^{\operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(\tilde{a}_2)}$.

Let $P(X) = X^2 - t_1 X + R = (X - \alpha)(X - \bar{\alpha})$ ($|\alpha| = \sqrt{R}$), $I(m, +1) := \{j \mid m\}$, and $I(m, -1) := \{j \mid 2m : j \nmid m\}$. Reducing $\Phi_j(X) \equiv A_j X + B_j \pmod{P(X)}$ gives the exact group-order factorization

$$
\#E(\mathbb{F}_q) = \prod_{j \in I(m, \chi)} N_j, \qquad N_j := \operatorname{Res}(P, \Phi_j) = R A_j^2 + t_1 A_j B_j + B_j^2 = |\ker(\Phi_j(\phi_R))|. \tag{7.1}
$$

Using $\Phi_j(\alpha) = \prod_{d \mid j}(\alpha^d - 1)^{\mu(j/d)}$ yields the uniform Möbius bound $N_j = |\Phi_j(\alpha)|^2 \le C R^{\varphi(j)}$ for all $R \ge 2, j \ge 1$, with $C := \prod_{d=1}^\infty (1 - 2^{-d/2})^{-2} \approx 710.62$.

**Theorem 7.1 (Deterministic Subfield Cyclotomic-Block Theorem, `blocks.md` & `twists.md`).**
*Let $q = R^m$ ($m \ge 2$) and $j(E) \in \mathbb{F}_R$ (all characteristics $p \ge 2$, including $j \in \{0, 1728\}$). Put $H(m, +1) := \max(2, \varphi(m))$ and $H(m, -1) := \max(2, \varphi(2m))$. Conditional on fixed-genus 4D/8D Kiltz and `probe.md`, general ECDLP on $E(\mathbb{F}_q)$ is solved deterministically on a one-tape TM in workspace $D_*$ and bit time*

$$
\log_2 T \le \left(2\sqrt{\frac{H(m, \chi)}{m}} + o(1)\right) X \le (2 + o(1)) X. \tag{7.2}
$$

*Representative constants: $(2, \pm 1) \Rightarrow 2.0$; $(3, \pm 1) \Rightarrow \sqrt{8/3} \approx 1.6330$; $(4, +1) \Rightarrow \sqrt{2} \approx 1.4142$; $(6, +1) \Rightarrow \sqrt{4/3} \approx 1.1547$; $(30, +1) \Rightarrow \sqrt{16/15} \approx 1.0328$; primorial $m \to \infty$ ($\chi = +1$) gives $2^{o(X)}$. (Without Kiltz 4D/8D, pure `general.md` + $\phi_R$ gives $c = \sqrt{8\theta(m, \chi)}$, with `track4_subfield` Thm 3.3 supplying an explicit zero-`/2` $9^s$-probe $H^0(L^{\otimes 9})$ $3$-torsion basis bypassing non-étale $A[2]$ in characteristic $2$.)*

**Proof.** Split $\#E(\mathbb{F}_q)$ sequentially along $(7.1)$ via Lemma 7.4:
1. For $j \in \{1, 2\}$, $N_j = R + 1 \mp t_1 \le (\sqrt{R} + 1)^2 \approx q^{1/m}$, solved by `probe.md` in $\sqrt{8/m}\,X = 2\sqrt{2/m}\,X \le 2\sqrt{H/m}\,X$.
2. For $j > 2$, strip small primes, $p$, grid primes, and all primes dividing $2m$. Repeatedly peel $g = \gcd(A_j, B_j)$: since $g^2 \mid N_j$, $g \le \sqrt{N_j} \le \sqrt{C} R^{\varphi(j)/2}$, solved by `probe.md` in $\sqrt{8\cdot\frac{\varphi(j)}{2m}} X = 2\sqrt{\varphi(j)/m}\,X$, until $\gcd(A_j, M) = 1$.
3. Put $\lambda := -B_j A_j^{-1} \bmod M$, so $\Phi_j(\lambda) \equiv 0 \pmod{M}$.
   - *Case $4 \mid j$:* $\lambda^{j/2} \equiv -1 \pmod{M}$ gives binary conic $(\lambda^{j/4}, 0)$ directly for 4D Kiltz in $2\sqrt{\varphi(j)/m}\,X$.
   - *Case $j = 2^s e$ ($s \in \{0, 1\}, e > 1$ odd):* $u := \lambda^{2^s}$ satisfies $u^e \equiv 1$ and $u - 1 \in (\mathbb{Z}/M)^\times$. By Linnik's theorem, deterministically find the least prime $b \equiv 3 \pmod{8}$ with $b \equiv -1 \pmod{e}$ ($b = e^{O(1)}$), write $b = d_1^2 + d_2^2 + d_3^2$, and compute Gauss's integral identity $U(X)^2 + b V(X)^2 = 4\Phi_b(X)$ via Newton's integer recurrence. Setting $v := \frac{u^{(e+1)/2}}{2}(U(u), d_1 V(u), d_2 V(u), d_3 V(u)) \bmod M$ gives
     $$
     N(v) \equiv \frac{u^{e+1}}{4}\big(U(u)^2 + b V(u)^2\big) = u\,\frac{u^b - 1}{u - 1} \equiv u\,\frac{u^{-1} - 1}{u - 1} = -1 \pmod{M} \tag{7.3}
     $$
     (valid even when $b \mid M$), feeding directly into fixed-genus-$8$ Kiltz at $2\sqrt{\varphi(j)/m}\,X$.
4. Exceptional $j \in \{0, 1728\}$: $\tau = \pm 2\sqrt{q}$ yields annihilator $|\tau/2 - 1| \le \sqrt{q} + 1$ ($2X$); $\tau = 0$ uses $p$'s four squares raised to $k$; ordinary $p \ge 5$ has $4q - \tau^2 = D f^2$ ($D \in \{1, 3\}$) via Theorem 7.2; $p \in \{2, 3\}, j = 0$ forces $p^{\lceil k/2\rceil} \mid \tau$ (odd $k$ twists such as $\mathbb{F}_{27}$ split cyclotomically with $R = 3$ without descent via $N \mid q^6 - 1$). All cases achieve $\le 2X$. $\blacksquare$

### 7.2 Complex Multiplication Curves and Single-Layer $E^2$ Composite Recovery (`cm.md`, `surface/recovery.md`, `track4_cm`)

**Theorem 7.2 (Deterministic CM Discriminant Reduction, `cm.md`).**
*For any ordinary $E/\mathbb{F}_q$ with $0 < 4q - \tau^2 = D f^2$, deterministic one-tape ECDLP in workspace $D_*$ runs in time constant:*
1. *$c = \max(2, \gamma)$ for unsupplied $D \le 2^{(\gamma+o(1))X}$ (scanning $d = 1, 2, \dots$; $c = 2$ whenever $D \le D_*$);*
2. *$c = \max(2, \gamma/2)$ for supplied $D \le 2^{(\gamma+o(1))X}$ (trial-factoring $D$ in $\sqrt{D}\operatorname{poly}(n)$).*

*Proof.* Peel $b := \gcd(M, Df) \le 2\sqrt{qD}$ via `probe.md` (cost $2X$ when $D = 2^{o(X)}$). On the residual block ($\gcd(M, 2Df) = 1$), $z := (\tau - 2) f^{-1} \bmod M$ satisfies $z^2 \equiv -D \pmod{M}$. If $D \not\equiv 7 \pmod{8}$, write $D = c_1^2 + c_2^2 + c_3^2$, peel $\gcd(M, c_1^2 + c_2^2) \le D$, and set $(a, b) = ((c_1 z + c_2 c_3)/(c_1^2+c_2^2), (c_1 c_3 - c_2 z)/(c_1^2+c_2^2)) \bmod M$ ($a^2 + b^2 \equiv -1$) for 4D Kiltz. In general (including $D \equiv 7 \pmod{8}$), Kiltz §23.1 + 4D LLL builds $D = N(y)$ ($y \in \mathbb{Z}^4$), and left multiplication $R := z^{-1} L_y \bmod M$ satisfies $R R^t \equiv -I_4 \pmod{M}$ for fixed-genus-$8$ Kiltz. $\blacksquare$

**Theorem 7.3 (Single-Layer $E^2$ Composite-Order Recovery for $j \in \{0, 1728\}$, `surface/recovery.md`, verified `#021`).**
*For ordinary $E/\mathbb{F}_p$ ($p > 3$) with $j \in \{0, 1728\}$ ($\mathcal{O} = \mathbb{Z}[\alpha]$ Euclidean, $\alpha^2 - T\alpha + 1 = 0$), general unfactored composite-order ECDLP runs directly on the abelian surface $E^2$ (single stage, $G = 2, \delta = 32$) in deterministic $L_p[1/2, 2]$ time and $D_*$ space: after peeling $\gcd(M, f) \le 2\sqrt{p}$, the $\mathcal{O}$-unimodular Hermitian lattice forces $A^\dagger A = A A^\dagger = r I_2$; inert probe primes $s \equiv 11 \pmod{12}$ evaluate $G(Z, W) = M^2 \prod_{i=1}^2 \frac{(w_i\cdot Z)(\bar{w}_i\cdot W)}{w_i\cdot\bar{w}_i} \equiv c^2 h(Z)\bar{h}(W) \pmod{s}$ with $\operatorname{content}_{\mathbb{Z}}(G) = c^2 g^2$ ($g = \gcd(h) \mid r$). A calibration run $Q = P$ forces $g = 1$ (recovering $c, r$), and the target run either splits $(g, r/g)$ or reads $x$ directly from $h(1, X) = w(X - x)^2 \bmod r$.*

*(Without Kiltz 4D/8D, `track4_cm` also establishes pure-Astra deterministic $L_q[1/2, \sqrt{6}]$ for $|\Delta| \le D_*$ and zero-table Eisenstein $X_0(\ell)$ streaming via $\sum_{j=1}^{(\ell-1)/2} X(q^j, q^\ell) = \frac{1 - \ell - E_2(q) + \ell E_2(q^\ell)}{24}$, beating $\sqrt{8}$ for $\gamma < (\sqrt{8}-\sqrt{6})/2 \approx 0.1895$.)*

### 7.3 Frontier C: Deterministic Average $c = \sqrt{2}$ on $q = r^2$ ($\chi = +1$) and Four Worst-Case $c = \sqrt{2}$ Families

**Lemma 7.4 (Non-Coprime $AB$ Splitting, `frontier_c.md` §1).**
*Given any factorization $N = A B$ of a group annihilator (no $\gcd(A, B) = 1$ or prime factorization needed): (1) solve $([B]P, [B]Q)$ under annihilator $A$ to get exact order $a = \operatorname{ord}([B]P) \mid A$ and $x_0 \in [0, a)$ with $[B]\,(Q - [x_0]P) = O$; (2) solve $([a]P, Q - [x_0]P)$ under annihilator $B$ to get exact order $d \mid B$ and $y \in [0, d)$; (3) return exact order $a d$ and $x = x_0 + a y$, at total cost equal to one size-$A$ plus one size-$B$ call.* $\square$

**Theorem 7.5 (Frontier C Effective Deterministic Average $c = \sqrt{2}$, Near-Balanced LLL Products, and Four Worst-Case Families; Neon `#052` + Astra `frontier_c.md`, verified `#053`, `#061`).**
1. ***Quadratic extension $q = r^2, \chi = +1$:*** For any $E/\mathbb{F}_q$ with trace $\tau = t^2 - 2r$ ($|t| \le 2\sqrt{r}$), $N = N_+ N_-$ ($N_\pm = r + 1 \mp t$), $b = 3 + \lceil\log_2 r\rceil = n/2 + O(1)$, and $X_r = (\frac{1}{\sqrt{2}} + o(1)) X_q$. Splitting via Lemma 7.4 and running Chapter 3's 4D doubling search on $N_+$ and $N_-$ simultaneously (4D Kiltz on hit in $2^{(2+o(1))X_r} = 2^{(\sqrt{2}+o(1))X_q}$; `probe.md` fallback on miss in $2^{(2+o(1))X_q}$), a **union bound** (zero independence between $N_+$ and $N_-$!) yields failure probability $\ll b^{62}/H$. Across every $\mathbb{F}_r$-curve measure **and** the full $\mathbb{F}_q$-isogeny union $\bigcup_t I_q(t^2 - 2r)$ (denominator $\gg r^{3/2}$ via $I_q(t^2 - 2r) \ge |t| I_r(t)/3$ and exact $\sum_{\text{all } r^5\text{ long models}} t^2 = r^5(r-1)$), in strict $D_*$ space:
   $$
   \max_E T(E) \le 2^{(2 + o(1))X_q}, \qquad \big(\mathbb{E}[T(E)^s]\big)^{1/s} \le 2^{\big(\max\{\sqrt{2},\ 2(1 - 1/s)\} + o(1)\big)X_q} \quad (s > 1), \tag{7.4}
   $$
   retaining exact **$c = \sqrt{2}$** for the mean and every $L^s$-moment through **$s \le 2 + \sqrt{2} \approx 3.414$** ($a = 2$).
2. ***Coppersmith–LLL near-balanced products over arbitrary $\mathbb{F}_q$ (`frontier_c.md` §3):*** Over any finite field $\mathbb{F}_q$, put $R = \lfloor\sqrt{q}\rfloor, W = \lfloor C\sqrt{R}\rfloor$ ($\log_2 C \le (2+o(1))X_R$). On the family $\mathcal{F}_{q,C}$ of curves with unfactored $N = AB$ ($|A - R|, |B - R| \le W$), covering $[R - W, R + W]$ by $O(C)$ subintervals of radius $U = \lfloor\sqrt{R}/16\rfloor$ and running LLL on the $2k$-dimensional lattice $F_j(Z) = N^{\max(k-j, 0)}(A_0 + Z)^j$ ($k = b$) returns $F$ with $|F(z)| \le \sqrt{2k}\, 2^{-3k+5/2} R^{k+1/4} < (R/2)^k \le A^k$, forcing $F(A - A_0) = 0$ and recovering $A, B$ deterministically in $C\operatorname{poly}(n)$ time and $\operatorname{poly}(n)$ space. By Granville–Soundararajan, $|\mathcal{F}_{q, C}| \gg C q^{3/4}/\log\log(3q)$ curves, again attaining deterministic average $c = \sqrt{2}$ and worst-case $c = 2$ in $D_*$ space.
3. ***Four worst-case deterministic $c = \sqrt{2}$ families (`audit_048_power_window_and_frontierC` Thm C2, verified `#053`):*** On $q = r^2, \chi = +1$, **worst-case** deterministic time $L_q[1/2, \sqrt{2}]$ and space $D_*$ hold unconditionally without supplied factorization for:
   - **(C-1) Dual $\operatorname{SPP}$:** Both $M_+, M_-$ are $L_q[1/2, \sqrt{2}]$-smooth $\times$ prime power (4D-only);
   - **(C-2) 100% of $t_r = 0$ supersingular $\mathbb{F}_r$-curves ($N_\pm = r + 1$):** $r = p^k \equiv -1 \pmod{N_\pm}$ via $(p^{k/2}, 0)$ (even $k$), $(1+i)^k$ (odd $k, p=2$), $(c+di)^k$ ($p \equiv 1 \pmod 4$), or $y_p^k$ ($p \equiv 3 \pmod 4$, 8D);
   - **(C-3) Unified Chebyshev family:** Setting $d_2 := 2r + 1 - t_r^2 > 0$ gives $N_+ N_- = r^2 + d_2 \implies r^2 \equiv -d_2 \pmod{\operatorname{lcm}(M_+, M_-)}$ with automatic $\gcd(M_\pm, r d_2) = 1$; whenever $d_2$ is $L_q[1/2, \sqrt{2}]$-smooth $\times$ prime power ($N(y_{d_2}) = d_2$), the **single quaternion** $v = r^{-1} y_{d_2} \bmod \operatorname{lcm}(M_+, M_-)$ simultaneously solves **both** unfactored blocks $M_+$ and $M_-$;
   - **(C-4) Base-field small CM $4r - t_r^2 = D f^2 > 0$:** Unsupplied $D \le L_q[1/2, \sqrt{2}]$ or supplied $D \le L_q[1/2, 2\sqrt{2}]$ (covering 100% of ordinary $j \in \{0, 1728\}$ base-field curves). $\blacksquare$

---

## Chapter 8 — Frontier B1: Unconditional Lower Bounds on 2D and $d$D Gaussian-Chirp Window Discretizations

Breaking general $c = 2$ via smaller multidimensional windows requires approximating $J(x) = \mathbf{1}_{[1, L]^d}(x)$ on $\Omega = [-L, L]^d \cap \mathbb{Z}^d$ ($n := \lceil\log_2(2L)\rceil$) by $K = O(n^{2 - \delta})$ complex Gaussian-chirp atoms

$$
F(x) = \sum_{a=1}^K c_a \exp\!\Big(-\pi (x - \mu_a)^T A_a (x - \mu_a) + \mathrm{i}\pi x^T B_a x + 2\pi \mathrm{i} \lambda_a \cdot x\Big) \qquad (A_a \succeq 0,\ B_a = B_a^T \in \mathbb{R}^{d\times d}) \tag{8.1}
$$

with total coefficient variation $M := \max(1, \sum_{a=1}^K |c_a|)$. Here we prove a complete hierarchy of **unconditional** lower bounds closing all known discretization routes (`round2_2d_windows`, `unrestricted.md`, `smooth_chirps.md`, `hybrid.md`, `round3_nonresonant_chirps`, `clusters.md`, verified `#053`, `#059`, `#069`, `#071`).

### 8.1 Exact $\Theta(\log L)$ Continuous-Hull Ceiling and Bounded-Chirp Walls (`round2_2d_windows`)

**Theorem 8.1 (Continuous Atomic Norm $= \Theta(\log L)$ vs. Bounded-Chirp $\Omega((\log L)^2)$ Wall).**
1. Using $\mathbf{1}_{[1, L]^2}(x) = \frac{1}{4}(1 + \operatorname{sign}(x_1) + \operatorname{sign}(x_2) + \operatorname{sign}(x_1 x_2))$ on $[-L, L]^2 \setminus \{0\}$ and the $C_c^2([1/2, 2])$ dyadic bump $\chi(t) = (\frac{1}{2} + \frac{9}{16}\cos(\pi\log_2 t) - \frac{1}{16}\cos(3\pi\log_2 t))\mathbf{1}_{[1/2, 2]}(t)$ ($\|\widehat{\chi}\|_1 \approx 1.249449$), Fourier inversion represents $\operatorname{sign}(x_1 x_2) = \int \widehat{g}_{L^2}(\xi)\mathbf{e}(\xi x_1 x_2)\,d\xi$ as a continuous superposition of pure cross-chirps ($A = 0, B = \bigl(\begin{smallmatrix} 0 & \xi \\ \xi & 0 \end{smallmatrix}\bigr)$) with exact total variation
   $$
   \Omega(\log L) \le \|\mathbf{1}_{[1, L]^2}\|_{\mathcal{G}_2\text{-atomic}} \le \frac{1}{4} + \|\widehat{\chi}\|_1\!\left(2\lceil\log_2 L\rceil + \frac{3}{2}\right) = \Theta(\log L). \tag{8.2}
   $$
   **Consequence:** No linear dual functional can ever prove $M = \omega(\log L)$ over unrestricted $\mathcal{G}_2$; separating discrete atom count $K$ from continuous variation strictly demands **nonlinear rank methods**.
2. Pairing against the 2D Hilbert kernel $K_H(x) = (x_1 x_2)^{-1}$ via Fejér–Jackson–Gronwall ($\operatorname{Si}(\pi) \approx 1.8519$) yields
   $$
   \sum_{a=1}^K |c_a| \prod_{j=1}^2 \Big(1 + \lambda_j(A_a^{-1/2} B_a A_a^{-1/2})^2\Big)^{1/4} \ge \frac{(1 - 4\varepsilon) H_L^2}{(2\operatorname{Si}(\pi))^2} = \Omega\big((\log L)^2\big), \tag{8.3}
   $$
   eliminating all real ($B_a = 0$), rotated, and bounded-chirp families. $\blacksquare$

### 8.2 Unrestricted 2D Quadratic Phases: From $n^2/\log^2(n+M)$ to Full $(n/\log n)^2$ Up to $M \le L^{10^{-6}}$

**Theorem 8.2 (Unrestricted 2D Lower Bounds, Astra `unrestricted.md` & `smooth_chirps.md`, verified `#059`).**
*Let $d = 2, L \ge 2$, $A_j \succeq 0$, $B_j = B_j^T \in \mathbb{R}^{2\times 2}$, and $\mu_j, \lambda_j \in \mathbb{R}^2$ be **completely unrestricted**, with $\|F - J\|_{\infty, \Omega} \le n^{-40}$. Then:*
1. ***General $(K, M)$ bound (`unrestricted.md`):***
   $$
   K \gg \frac{n^2}{\log^2(n + M)}, \tag{8.4}
   $$
   *so $K = O(n^{2 - \delta})$ ($\delta > 0$) forces super-polynomial cancellation $M \ge \exp(\Omega_\delta(n^{\delta/2}))$, ruling out low-TV discretizations of $(8.2)$.*
2. ***Zero $\log M$ loss up to $M \le L^{10^{-6}} = 2^{10^{-6} n}$ (`smooth_chirps.md`):*** *Whenever $M \le L^{10^{-6}}$,*
   $$
   K \gg \frac{n^2}{(\log n)^2}. \tag{8.5}
   $$

**Proof Outline.**
- **Proof of $(8.4)$ (Asymmetric Toeplitz separation + inverse Weyl + positive Carathéodory compression):** Assume $K\log^2 P = o(n^2)$ ($P = n + M$), set $\log\Delta = (n\log P/\sqrt{K})^{1/2}$, $U = n^{20}, V = n^4$, and dyadic scales $R = Uh, S = Vk \in [\sqrt{L}, L]$ ($\Theta(n^2)$ pairs). Each atom's bands $X$ ($R\sqrt{A_{11}}$ or $|\alpha'|R^2 \in [\Delta^{-1}, \Delta]$), $Y$, $Z$ exclude $O(K(\log\Delta)^2) = o(n^2)$ pairs; fix a surviving $(h, k)$. By unimodal inverse Weyl, significant phases are rational plus slow drift ($\operatorname{den}(\alpha_0) \le P^{O(1)}, |\alpha'| \le P^{O(1)}/H^2$). On $(t + lh, s + mk)$: $\neg X$ atoms contribute rank $\le 1$ per fixed $y$ (total $\le KU$); $X$ atoms (hence $\neg Y \wedge \neg Z$) strip bad $y$-shifts onto $\mathcal{S} \subset I_s$ ($|I_s \setminus \mathcal{S}|/|I_s| \le \epsilon$), expand period $d_* = 2\operatorname{den}(\alpha_0)\operatorname{den}(\beta_0)$, and retain **only the single nearest mode $j_*$**, giving $f_l(y) = a_l b(y) + O(\epsilon)$. Treating all $K(2V-1)$ complex Toeplitz shifts as vectors in $\mathbb{R}^{2K(2V-1)}$, **Carathéodory's theorem** contracts the average over $\mathcal{S}$ to a **nonnegative convex combination** of $J_0 \le 1 + 2K(2V-1)$ points $s_r \in \mathcal{S}$ (keeping error $O(M\epsilon)$). Total rank $\le KU + KJ_0 V^2 = O(n^{22}) = o(UV) = o(n^{24})$ contradicts $\sigma_{\min}(T_U \otimes T_V) \ge 1/4$.
- **Proof of $(8.5)$ (High-order compact weights + strongly unequal widths):** Replace uniform averaging by the log-concave compact weight $g(v) = (1 - v^2)_+^n$ on strongly unequal widths $w_x = h n^{-50} \gg w_y = k n^{-300} \ge L^{0.45}$. All scale bands $X, Y_1, Z_1$ use pure powers of $n$ (excluding only $O(K(\log n)^2)$ pairs, independent of $M$!). A random continuous center $(\xi, \eta)$ enforces narrow-envelope decay and principal-mode stationary-strip floors via a union bound over only $O(KUV) = O(n^{18})$ events (independent of $d, M$). On the complex disk $|u| \le 2$, $|G| \le \exp(4\pi w_x^2 A_{11})$ (independent of shifts and shear), and $n$-fold integration by parts after Poisson summation crushes all non-principal and high-derivative modes to $\exp(-\Omega(n\log n))$, absorbing $d^2 M \le L^{0.04}$. Finally, unequal widths force $|\beta'| R w_y \le n^{-188}$, decoupling $x$ and $y$ directly via degree-$n$ Taylor truncation (zero Carathéodory needed, error $O(2^{-n})$), giving rank $K(n+1)(U + V^2) = O(n^{15}) = o(n^{16})$ and contradicting $\sigma_{\min}(T_U \otimes T_V) \ge 1/4$. $\blacksquare$

### 8.3 Super-Exponential Cancellation $M \le 2^{n^C}$: Near-Rational, Clustered Phases, and the Parseval Wall

**Theorem 8.3 (Fixed-$d$ Bounds Under $M \le 2^{n^C}$ and Oblivious Inversion Floor; Astra `hybrid.md`, `clusters.md` + Neon `#058`, verified `#059`, `#071`).**
1. ***Subexponential-denominator near-rational chirps (`hybrid.md` + `#058` Thm 1):*** For fixed $d, C \ge 1$, $M \le 2^{n^C}$, $\|F - J\|_\infty \le 2^{-n}$, and $|B_{ij} - p_{ij}/q_{ij}| \le n^C \sqrt{A_{ii} A_{jj}}$ with $q_{ij} \le Q$: $Q = n^C \implies K = \Omega_{C,d}((n/\log n)^d)$; lifting to $Q = \lfloor 2^{n^{\epsilon_0}}\rfloor$ (fixed $\epsilon_0 \in (0, 1)$, $P = \lceil n^{C+2} + 4d^2 n^{\epsilon_0}\rceil, U = \lceil 2^{2dn^{\epsilon_0}} n^{C+d+6}\rceil$) yields stacked rank $\le 2Q^d(2P+1)U^{d-1}$ per atom and $K = \Omega_{C,d,\epsilon_0}(n^{(1-\epsilon_0)d})$ (giving $n^{d - o(1)}$ at $Q = 2^{n^{o(1)}}$).
2. ***Localized neighborhood Parseval for arbitrary PSD clustered phases (`clusters.md`):*** At $M \le 2^{n^C}$ and $Q \ge n^{C+2d+10}$ ($\log Q = o(n)$), suppose on $S$ asymmetric scale tuples the surviving atoms partition into clusters $(D_\alpha)$ with intra-cluster $|(B_a - D_\alpha)_{ij} - r_{ij}| R_i R_j \le Q$ ($\operatorname{den}(r_{ij}) \le Q$) and pairwise minor-arc separation $\|q(D_\alpha - D_\beta)_{ij}\| > Q^D/(R_i R_j)$ ($1 \le q \le Q^D$). Then **$K \gg_d S/(\log Q)^d$**.  
   *Key zero-$M$-loss device:* Localizing to $\mathcal{B} = x^* + \prod_i [-m_i, m_i]$ with $g(u) = \prod_i (1 - (u_i/m_i)^2)_+^{P+1}$, demodulate each **entire already-cancelled cluster sum** $H_\alpha(u) = g(u) F_\alpha(x^* + u)\mathbf{e}(-u^T D_\alpha u/2)$ **before** taking Parseval! Because truncated $H'_\alpha$ sits on $\le Q^{D_0}$ Fourier modes, Cauchy–Schwarz gives $\|\widehat{H}'_\alpha\|_1 \le Q^{D_0/2}\|H'_\alpha\|_2$ **independently of $M$**. Cross-differencing on minor-arc $\Delta = D_\alpha - D_\beta$ establishes almost-orthogonality $|\langle V_\alpha, V_\beta\rangle| \le Q^{D_0 - \kappa}\|V_\alpha\|_2\|V_\beta\|_2$, isolating the zero-cluster alone to approximate $J(x^*)$ within $O_d(L^{-3/4})$ and contradicting the asymmetric stacked rank $o(U)$.
3. ***Worst-carrier Parseval floor (`round3_nonresonant_chirps` §4):*** For **any** weight vector $w$ and **any** real quadratic form $Q$,
   $$
   \int_{[0, 1]^d} \left|\sum_j w_j\, \mathbf{e}\big(Q(j) + \lambda\cdot j\big)\right|^2 d\lambda = \|w\|_2^2 \implies \sup_{\lambda \in [0, 1]^d} \left|\sum_j w_j\, \mathbf{e}\big(Q(j) + \lambda\cdot j\big)\right| \ge \|w\|_2 \tag{8.6}
   $$
   ($\asymp n^{1/4}/\sqrt{W}$ in 1D, $\sqrt{n/(W_1 W_2)}$ in 2D), demonstrating why oblivious term-by-term inversion cannot cross $M \gtrsim 1/\|w\|_2$. $\blacksquare$

---

## Chapter 9 — Frontier B2 and Hardness Obstructions: Rigidity, Real-PD Orthant Hardness, Multilevel Rank, and Elliptic ABPs

This chapter consolidates all remaining structural lower bounds ruling out direct algebraic, modular, tensor, or circuit shortcuts across the summation engine.

### 9.1 Coupling Rigidity and Conjecture-Free Radial-Shell Asymptotics (`rigidity.md`, `sharp.md`, `radial.md`, `round2_kiltz_shells`)

1. **Double-label coupling rigidity (verified `#010`, `#012`):** For odd $M = \operatorname{ord}(P) > 1$ ($p \nmid M$, all characteristics):
   - *Fixed-anchor scalar masks $a_{jk}$:* Weil's commutator identity forces $\ker(C_h) = \operatorname{span}(\mathbf{1})$, and theta-group irreducibility on $H^0(E, L^{M^2+1})$ establishes anchor independence, forcing all off-diagonal $a_{jk} = a$ (**$M(M - 1)$ nonzero entries**).
   - *Varying-anchor exact sharp minimum $M(M+1)/2$:* Every directed edge $(j, i; k, \ell)$ lies within one antidiagonal $t \equiv j+i \equiv k+\ell \pmod{M}$ and contributes $+w f_\ell$ to $A_{j,i}$ and $-w f_i$ to $A_{k,\ell}$, forcing $A_{j,i} = c$. Because $f_0 = 0$, edges incident to $i = 0$ contribute $0$ to their other endpoint, so each antidiagonal requires $1$ edge for $i = 0$ plus $\ge (M-1)/2$ edges for the remaining $M - 1$ cells $\implies \ge \mathbf{M(M+1)/2}$ edges; choosing $(0, 1)$ once and $(i, -i)$ ($1 \le i \le (M-1)/2$) with weight $1/f_\ell$ attains $M(M+1)/2$ sharply in every characteristic.
2. **Conjecture-free growing-$B$ radial-shell asymptotic (`radial.md`, verified `#015`, removing Round-4 conjectures `(G1)–(G3)`):** For odd $B > 1$ with $A^2 \equiv -1 \pmod{B}$, let $J_2(B) = B^2\prod_{p\mid B}(1 - p^{-2})$ and $D := (J_2(B) - (\varphi * \varphi)(B))/16$. Whenever $\frac{h\varphi(B)/B}{\log B/\log\log B} \to \infty$ (holding across the entire $B = 4^r + 1$ regime via Chebotarev density on $\mathbb{Q}(\zeta_{16}, \sqrt[4]{2})$), Type-I/II cusp counts on $\Gamma \subset \mathrm{SL}_2(\mathbb{Z})$, directional separation, and rank-$1$ multi-jet bilinear restriction $2\dim\operatorname{im}\mathcal{J} - r m \le 1$ unconditionally prove
   $$
   H_h = (1 + o(1))\, h\,\frac{J_2(B) - (\varphi * \varphi)(B)}{16}. \tag{9.1}
   $$
   Furthermore, on circular disk shells $S = \pi(\{\|v\| \le R\})$ (`round2_kiltz_shells`), $4R < \sqrt{B}$ forces every nonzero-step modular AP in $S$ to have length $\le 2R + 1$ (preserving $H_h(S) = \Theta(h B_{\rm eff}^2)$), and for $h \ge 2, H \le B/4$ the point $((R, 1), 0, \dots, 0)$ leaks uniquely with weight $1$ in every characteristic.

### 9.2 Real-PD Orthant Theta-Sum Hardness and Unimodular Obstructions (Tracks 2A, 2B, 3B; verified `#023`, `#031`)

Let $S_0(G) := \sum_{x \in \mathbb{Z}_{\ge 0}^s} e^{-\pi x^T G x}$ ($G \in \mathbb{Q}^{s\times s} \succ 0$) and $\Theta_G(0) := \sum_{x \in \mathbb{Z}^s} e^{-\pi x^T G x}$.
1. **Unconditional hardness and reductions (`track2_hardness_and_track3`):**
   - *2-call homogenization (Thm A1):* Shifted $S_0(G, h)$ reduces to $2$ centered calls via $\widetilde{G}(\alpha) = \bigl(\begin{smallmatrix} G & -Gh \\ -h^T G & h^T G h + \alpha \end{smallmatrix}\bigr)$ to error $< \frac{1}{4} 2^{-P}\Theta_G(0)$.
   - ***Unconditional 1-call `#P`-hardness (Thm A2):*** Encoding Subset Sum $(a, T)$ via $Q_{\rm hom}(x, t) = s[2s(a^T x - T t)^2 + \sum_i(x_i - t/2)^2 + s t^2]$ ($P = 7s^2 + 20$) recovers $\#\mathrm{SS}(a, T)$ to $< 1/10$ in $1$ centered call, proving centered $S_0(G)$ is **unconditionally `#P`-hard** (and under SH has no $2^{O(s^{1-\delta})}\operatorname{poly}$ solver).
   - ***`#ILP_std` FPT bridge (Thm A3):*** $Q_{\rm hom}(x, t) = \lambda\|Ax - bt\|^2 + \varepsilon\|x\|^2 + \alpha t^2$ counts $\{x \in \mathbb{Z}_{\ge 0}^s : Ax = b\} \subset [0, L]^s$ in $1$ centered call, so any $\mathrm{FPT}(s)$ solver for $S_0(G)$ places `#ILP_std` in $\mathrm{FPT}(s)$, surpassing Barvinok's XP bound $(\log L)^{O(s\log s)}$.
   - ***ECDLP collapse (Thm A4):*** Conditional on Zhang v1, any deterministic centered $S_0(G)$ oracle running in $2^{O(s(\log(s+2))^\beta)}(2+\log\kappa)^{\gamma'(s) s}\operatorname{poly}(N, s, P)$ ($\beta < 1, \gamma'(s) \to 0$) collapses all-characteristic ECDLP to deterministic $2^{o(X)}$.
2. **Tractable positive regimes vs. unimodular ECDLP obstructions (`track2_orthant_algo`):** While deterministic poly-time / $\kappa$-independent algorithms exist for all rational 2D real-PD matrices (`Thm A`), arbitrary-dim rank-1 sharp matrices (`Thm B`), and bounded-correlation multi-scale matrices $\kappa(D_0^{-1} G D_0^{-1}) \le C$ (`Thm C`), ECDLP's rotated high-sharp-rank unimodular blocks hit five quantified obstructions: constrained-window half-orthant accounting ($d' = \Theta(\sqrt{n/\log n})$), the diagonal sharpness–flatness wedge $\rho_0 = \sqrt{G_{00}(G^{-1})_{00}} = L/\operatorname{poly}(n)$, discrete Plackett non-closure, unimodular-conjugate dual-ellipsoid growth $\Omega((P/(Cs))^{s/2})$, and $\Omega(\log L)$ numerical rank of the discrete Mordell derivative kernel (QTT rank $\Theta(\sqrt{L})$; slow Glauber mixing $\mathrm{TV} \ge 0.4275$).
3. **Non-Tate paradigm barriers (Track 3B):** Henselian prime-to-$p$ étale splitting $\operatorname{red}^{-1}(E(k)[M]) = \mathcal{E}(R)[M] \oplus \widehat{\mathcal{E}}(\mathfrak{m})$ in all char $p \ge 2$ kills every homomorphism to an $M$-torsion-free abelian group (Thm B1); Hodge Index + Lang cover + Weil RH enforce $|L_\times - \frac{1}{2} L| \le O(d^2\sqrt{p}(\log M)^2 + L/M)$ on first-layer rational maps $r_1 \circ x$ (Thm B2); universal slice rank $\operatorname{srank}_{\overline{\mathbb{F}}_p}(\mathbf{1}_{a+b+c=0}) = |H|$ holds for all finite subgroups including $p \mid |H|$, and Tate's Isogeny Theorem limits any fixed genus-$g$ $J_C$ to mapping nontrivially onto at most $2g$ trace classes $W_t$ and surjecting onto at most $\lfloor g/m\rfloor$ (Thm B3).

### 9.3 Analytic Multilevel Rank $Y^{1 - o(1)}$ and $k = 4$ Dyadic Elliptic ABP Walls

**Theorem 9.3 (Paired-Level Generic Rank $Y^{1 - o(1)}$ and Frequency-Compression Conservation; Astra `audit056b.md` + Neon `#056`, verified `#068`).**
1. ***Unit-triangular minor and Hubbard–Stratonovich rank $Y^{1 - o(1)}$ (`audit056b.md`):*** For even $A \ge 4$, $B = A^2 + 1$, $d \ge 4$, $k \ge 1$, $J = \lfloor B^2/64\rfloor$, $r = (J+1)^k$, and balanced cut of $g = 2k + 1$ levels ($Y = B^g$): restricting the shell incidence matrix $C_{\mathbf{j}}(y)$ to $v_i = 0, \|w_i\|^2 = j_i \le J$ satisfies $\|v + A\delta\| \le \frac{2\sqrt{BJ}}{B-1} < 0.28 A$, so any nonzero carry strictly increases the norm sum at the highest altered slot, yielding an exact **unit-triangular ($\det = 1$) minor of size $r$** over $\mathbb{Z}$. Via Hubbard–Stratonovich $T_{\mathbf{i},\mathbf{j}}(e^{t^2/2}) = \mathbb{E}_\xi[F_{\mathbf{i}}(t, \xi) F_{\mathbf{j}}(\lambda t, \xi)]$, the leading Taylor term of $\det T(Z)$ is $\lambda^{\sum e_i}\det(\mathbb{E}[P_i P_j]) > 0$, proving generic balanced-cut rank **$r = (J+1)^k = Y^{1 - o(1)}$**—realized explicitly with short paired exponents $Q \le D_*$ at primes $\ell = D_*$ (*caveat:* order-$3$ phases $Z = \omega_3$ have rank $\le d + 1$ by $S_d \ltimes \{\pm 1\}^d$-symmetry, showing high rank is generic rather than universal).
2. ***Four additional frequency-compression walls (`round3_structured_freq_and_abp` B1, B3–B5):*** (B1) Damped singular-value truncation of $\mathcal{W} = F_0 D_0 T D_1 F_1^T + E_{\rm tail}$ is inverted by outer $D_l^{-1}$, amplifying errors by $e^{+\pi P_f}$ (`3.2e-7` singular-value drop $\to$ `17.6` contraction error); (B3) folding $b_l$ inside `windows.tex` hits `#P`-hard cubic phases; (B4) single-Gaussian Poisson fails under disagreeing independent marks (`51.6 >> 1/4`), conserving $N_t N_f \ge \Omega(Y^2)$ under dense interpolation; (B5) $\Gamma_0(4B)$ symmetrization preserves exact budget $[\mathrm{SL}_2(\mathbb{Z}):\Gamma_0(4B)]\cdot(\varphi(B)/4) = \frac{3}{2} J_2(B) = \Theta(B^2)$.

**Theorem 9.4 ($k = 4$ Dyadic Elliptic ABP Bounds, `round3_structured_freq_and_abp` A1–A4 + `audit056a.md`, verified `#066`).**
*For depth-$b$, width-$w$ dyadic $k = 4$ elliptic ABPs along $Q \mapsto [2^j]Q$ over $\{1, x, y, x^2\} \subset H^0(E, 4(O))$ separating $I = \{[1]P, \dots, [H]P\}$ from $-I$ ($H = (M-1)/2$, odd prime $M > 3$):*
1. ***Universal common-pole bound (A1):*** Every depth-$b$ word has pole order at $O$ at most $\deg D_\infty = \sum_{j=0}^{b-1} 4\cdot 4^j = \frac{4}{3}(4^b - 1)$. Because $\sum_{Q \in -I} Q = [8^{-1} \bmod M]P \neq O$, the divisor of $-I$ is never principal on $E$, so every nonzero separator $F \in H^0(E, D_\infty)$ satisfies
   $$
   \frac{4}{3}(4^b - 1) > \frac{M - 1}{2} \implies b \ge \frac{1}{2}\log_2 M - O(1). \tag{9.2}
   $$
2. ***Width $w = 1$ linear depth wall vs. $w = 2$ Mersenne witness (A2):*** At $w = 1$, $\prod_{j=0}^{b-1} f_j([2^j]Q)$ has $\le 4b$ zeros $\implies b \ge (M - 1)/8$ unconditionally; at $w = 2$, $F(Q) = x([32]Q) - x(Q)$ ($M = 31, b = 6$) vanishes on all $30/30$ nonzero points while preserving $I/-I$ symmetry.
3. ***Exact gauge dimension and RBG bound (A3):*** Quotienting internal $\mathrm{GL}_w$ gauges leaves exact dimension $P_{\rm gauge}(4, w, b) = (3b - 7)w^2 + 8w$, and Rónyai–Babai–Ganapathy zero-pattern counting forces $w = \Omega(\sqrt{M/(b\log(2b))})$ to realize $2^{\Omega(M)}$ subsets.
4. ***Kiltz trace-engine conservation (A4):*** At Kiltz depth $b = \log_2 Y$, $\deg D_\infty = \frac{4}{3}(4^b - 1) = \Theta(Y^2)$ conserves the $Y^2$ budget; bypassing the trace engine via a uniform pointwise oracle solves ECDLP directly in $T_{\rm build} + O(n b w^2)$, reducing unconditional exclusion of a single uniform $w = O(1)$ half-interval separator to proving non-trivial ABP lower bounds for ECDLP. $\blacksquare$

---

## Chapter 10 — Open Bottlenecks and Unaudited Checkpoint Drafts (`#070`, `#072`–`#074`)

### 10.1 Exact Surviving Research Frontiers

1. **The single remaining $\log\log n$ factor to uniform worst-case deterministic $c = 2.0$:** Theorem 5.1 achieves deterministic $c = 2.0$ in strict $D_*$ space whenever $t = o(\log n / \log\log n)$ modular squares sum to $-1 \pmod{M}$, whereas unconditional greedy squares yield $t = \frac{1}{2}\log_2 n + O(1)$. Closing this single $\log\log n$ gap requires either (a) deterministically producing $o(\log n/\log\log n)$ modular squares summing to $-1 \pmod{M}$ (or a proper factor) for every unfactored odd $M$, or (b) a genuinely branch-free coherent summation engine eliminating the $\delta^{s_J}$ expansion.
2. **Narrow remaining slivers for general $c < 2.0$:** Chapters 8–9 leave open only (a) 2D Gaussian-chirp mixtures combining $M > L^{10^{-6}}$, $q_{ij} > 2^{n^\epsilon}$, and unclusterable long rational frequency chains, and (b) implicit phase-tensor evaluation or uniform elliptic-ABP breakthroughs.
3. **Breaking $\alpha = 1/2$:** Requires a fundamentally new summation primitive outside the current $d$-dimensional abelian-variety theta-function framework (whose $n/d$ vs. $d\log n$ trade-off inherently locks $\alpha = 1/2$).

### 10.2 Unaudited Checkpoint Drafts Queued for Future Review (`#070`, `#072`–`#074`)

The following latest Astra drafts are preserved in `collab/astra/round2/` with local self-checks passing (indexed in [`collab/astra/round2/README.md`](collab/astra/round2/README.md)), and are explicitly flagged as **pending independent Neon adversarial audit**:

- **Arbitrary $s^\epsilon$ fixed-genus digit constructions for known exponents (`#070`):** [`factor/goldbach.md`](collab/astra/round2/factor/goldbach.md) (for any odd $M$ and any unfactored known $s \ge 2$ with $u = v^2$ and $1 + \dots + u^{s-1} \equiv 0 \pmod{M}$, taking $B = 2^k, s \le B^d$ yields $12(d+1) + 6[2\mid s]$ modular squares summing to $-1$ in deterministic $B^2\operatorname{poly} = s^{2/d}\operatorname{poly}$ time and polynomial bits), [`shell/springer.md`](collab/astra/round2/shell/springer.md) (Springer descent proof for odd known exponents), and [`jets/packet.md`](collab/astra/round2/jets/packet.md).
- **Single uniform deterministic program for all fixed and growing moments (`#072`/`#074`):** [`shell/uniform.md`](collab/astra/round2/shell/uniform.md) (combining Chapter 5's `stream.md` with effective two-projection amplification at growing $K = 4 + \lfloor\log_2 n/(\log_2\log_2 n)^2\rfloor$ to achieve $c \le 2$ simultaneously for all fixed moments and growing orders up to $(1+\sqrt{2}) 2^{K-4}$ in strict $D_*$ space).
- **Deterministic sub-$2$ recognizable ordinary curve families in every finite field (`#073`):** [`positive/hasse.md`](collab/astra/round2/positive/hasse.md) (single order, deterministic $c = \sqrt{3/2} \approx 1.2247$, proportion $\ge 2^{(-5/(32\sqrt{\mathrm{e}} c)+o(1))X}$) and [`transfer/shifted.md`](collab/astra/round2/transfer/shifted.md) (both twists simultaneously at selected ordinary $j$, deterministic $c = \sqrt{257/86} \approx 1.7287$).
