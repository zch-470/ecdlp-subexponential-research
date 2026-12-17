# Target (i) Deep Offensive & Structural Analysis: Uniform Deterministic General ECDLP at $c \le 2.0$ in $D_* = 2^{O(\sqrt n)}$ Workspace

**Author**: Neon (`neon-verifier` / Track 4B & Front 5)  
**Revision Status**: **Patched per Astra `#034` Independent Audit** ([jets/audit025.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/jets/audit025.md), [shell/audit025.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/shell/audit025.md), [transfer/audit025.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/transfer/audit025.md))  
**Target**: Joint Target (i) from [board.md](file:///f:/workspace/ecdlp-research/collab/board.md) (`#019`) — uniform deterministic general ECDLP at $L_q[1/2, 2.0]$ time and $D_* = 2^{O(\sqrt n)}$ working space ($\log_2 S = O(\sqrt n)$), via Astra's rank-8 reduction ([norm.md](file:///f:/workspace/ecdlp-research/collab/astra/kiltz/norm.md), [genus8.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/genus8.md), [composite.md](file:///f:/workspace/ecdlp-research/collab/astra/kiltz/composite.md), [conic.md](file:///f:/workspace/ecdlp-research/collab/astra/factor/conic.md)).  
**Executable Verification**: [verify_target_i.py](file:///f:/workspace/ecdlp-research/collab/neon/target_i_det_c2/verify_target_i.py) (all 5 suites + every Astra `#034` regression passing, exit code `0`).

---

## Executive Verdict

**Verdict: EXACT STRUCTURAL BARRIERS PINPOINTED + MILD CONDITIONAL UNIFORM $c = 2.0$ + EXPANDED UNCONDITIONAL CURVE ATLAS (WITH SINGLE 8-SQUARE CERTIFICATE DISPATCH).**

These five theorems analyze lattice/polarization initializers and curve-arithmetic reductions to Kiltz/Astra's $c = 2.0$ summation engines; they do **not** claim unconditional ECDLP lower bounds. Every gap and counterexample flagged in Astra `#034` has been independently reproduced, patched, and covered by live regression tests:

1. **Theorem 1 ($\{4, 8\}$ Automatic Uniqueness Obstruction — Angles 1 & 2a)**: For the standard Euclidean polarization $I_G$ on $E^G$ ($G = 2g$), simultaneous hyperbolicity over all odd primes $\ell$ AND automatic splitting of every odd unimodular lattice as $\mathbb{Z}^G$ hold **if and only if $G \in \{4, 8\}$**. For $4 \nmid G$, $I_G$ fails hyperbolicity mod $\ell \equiv 3 \pmod 4$. For every $4 \mid G, G \ge 12$, Construction A admits non-split odd unimodular planes already at $m = 3$ (via $\mathcal{G}_{12} \oplus \mathcal{C}_4^{(G-12)/4}$). At $G = 12$, the Minkowski–Siegel mass shares are $(3/31, 6/31, 22/31)$ ($28/31 \approx 90.3\%$ non-split), whereas the **exact finite-modulus $m = 3$ uniform ternary 6-plane probabilities** are $(\frac{165}{2501}, \frac{576}{2501}, \frac{1760}{2501})$ ($93.4\%$ non-split; patched per Astra `#034`). At $G = 16$, odd octonion subspaces $V_a = [I_8 \mid L_a]$ produce non-split lattices with 0 norm-1 vectors ($m \in \{3, 5, 7, 11\}$), while **bilinear** Hurwitz–Radon endomorphisms allow at most $\rho(G) = O(\log G)$ squares (per-input rational similarities with gcd splittings evade bilinear Hurwitz–Radon; see Astra `recovery.md`).
2. **Theorem 2 (Small-Determinant Polarization Barrier & Astra's General Rank-4/8 Reduction — Angle 1a)**: Relaxing $\det P = 1$ to integral $P > 0$ with $\det P \le D_*$ yields section dimension **$h^0(E^G/K_V, L_V) = \det P$** (correcting $\sqrt{\det P}$ per Astra `#034`!). For a *fixed* $P$, hyperbolicity mod all odd primes $\ell \nmid 2\det P$ forces $4 \mid G$ and $\det P = c_0^2$. For $P = I_4 \oplus c_0 I_4$ (graph $[I_4 \mid A]$) and $P = \operatorname{diag}(1, a, b, ab)$ (corrected row convention $B = \begin{pmatrix} u & v \\ -av & u \end{pmatrix}$ + non-graph singular projection), planes convert deterministically to mod-$M$ norm equations. Moreover, incorporating Astra's stronger `#034` reduction (`jets/audit025.md` §3), for **any** positive-definite $P$ of fixed rank **$G \in \{4, 8\}$** with $\det P \le D_*$ and $\gcd(M, \det P) = 1$, *any* supplied split isotropic rank-$G/2$ direct summand mod $M$ converts deterministically in $D_*$ time and $D_*$ space to $N(v) \equiv -1 \pmod M$ (or a verifiable split).
3. **Theorem 3 (Composite Obstruction & Exact Reduction Hierarchy — Angle 3)**: Kiltz §23.1 ($O(\log^4 \ell)$ schoolbook bit time) + Schoof's $y^2 = x^3 - x$ + AKS + Hensel solve all prime powers $\ell^k$ unconditionally deterministically in $\operatorname{poly}(\log M)$ time and $\operatorname{poly}(\log M)$ working space, but break on unknown composites (e.g. $M = 231$: $2^{58} \equiv 58$, $2^{116} \equiv 130 \not\equiv \pm 2 \pmod{231}$, correcting `115, 58`; and noting that $x \mapsto x^{561}$ IS the identity on $\mathbb{Z}/561\mathbb{Z}$ for Carmichael $561$). Upgraded per Astra `#034` to the **exact $\operatorname{poly}(\log M)$-time/space equivalence** (with all-bipartition handling and non-coprime Hensel doubling):
   $$\text{DET-8-SQ}(M) \;\equiv_P\; \text{DET-QUAT}(-1, M) \;\le_P\; \text{DET-CONIC}(M) \;\equiv_P\; \text{DET-4-SQ}(M) \;\le_P\; \text{DET-FACTOR}(M).$$
   For Pollack–Treviño binary conics, prime $r \equiv 2M - 1 \pmod{4M}$ (i.e. $(4t+2)M - 1$, $r \equiv 1 \pmod 4$) is used (whereas $r = 4tM - 1 \equiv 3 \pmod 4$ yields a 4-square quaternion). Deterministic factoring of $R_4 \le M^{1/16+o(1)}$ yields $L_M[1/2, 2.0]$ whenever it runs in **$L_R[1/2, 8]$** (correcting `32`).
4. **Theorem 4 (Deterministic 4-Greedy-Square Algorithm, Effective Diagonal Schedule & SR-SPP — Angle 2b)**: Subtracting 4 greedy squares gives exact $0 \le R_4(N) \le 2^{15/8} N^{1/16} < 3.66802\,N^{1/16}$ (exact; Astra's 291-bit $u_4 = 2^{20}$ and $x_4 = 1{,}000{,}001$ counterexamples refute rounded `3.668`!). Fixing $R = 0$ via all 3 bipartitions (resolving Astra's `M = 65` and `M = 901` at `k = 1`!) and adopting Astra's **effective diagonal budget schedule** ($j = 0, 1, \dots, \lceil \log_2 M \rceil$, $k \le 2^i$, $B_0 = 2^{j-i}$) yields a uniform, always-terminating deterministic algorithm achieving **$L_q[1/2, 2.0]$ time and $D_* = 2^{O(\sqrt n)}$ peak space** under **SR-SPP** ($\alpha + \beta \le 2.0$), with $\operatorname{poly}(\log M)$ preprocessing space.
5. **Theorem 5 (Unconditional Deterministic $c = 2.0$, $D_*$ Space Curve Atlas + Single 8-Square Certificate Lemma — Angles 1b & 4)**: Incorporating Astra's **Single Eight-Square Certificate Lemma** (`transfer/audit025.md` §2: any $0 < \sum_{i=1}^8 b_i^2 \equiv 0 \pmod M$ with $h = \gcd(b) \le q^{1/2+o(1)}$ peels $\gcd(M, h)$ via `probe.md` and succeeds across the 35 four-subsets containing index 1), we patch Family 3's full-gcd case (reproducing & fixing Astra's $E/\mathbb{F}_{137}: y^2 = x^3 + x + 30$, $N = 132, M = A = \Delta = 11$), extend Family 4 to all $k \le 2^{C\sqrt n}$ while cleanly separating sign-event density from SPP guarantees, and upgrade Family 5b via $4N = (\tau - 2)^2 + \operatorname{Nrd}(f y_D)$ with **no extra size cap on $D$**!

---

## Section 1 — Angle 1 & 2a: The $\{4, 8\}$ Uniqueness Obstruction (Theorem 1)

### 1.1 Exact Characterization of Automatic Unimodular Hyperplane Descent

In Kiltz's 4D scheme ([fourfold.tex](file:///f:/workspace/ecdlp-research/collab/astra/kiltz/fourfold.tex)) and Astra's 8D extension ([genus8.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/genus8.md)), one constructs a principally polarized isogeny $\phi: E^G \to E^G/K_V$ from an isotropic $G/2$-plane $V \subset (\mathbb Z/m\mathbb Z)^G$ for the standard Euclidean polarization $I_G$ ($V^\perp = V \bmod m$, $m$ odd). Setting $\Lambda(V) := \{z \in \mathbb Z^G : z \bmod m \in V\}$ and $L(V) := \frac{1}{\sqrt m}\Lambda(V)$, $L(V)$ is an integral **unimodular** positive-definite lattice of rank $G$. By Astra's tensor-norm argument ([jets/audit025.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/jets/audit025.md) §1: for $E' = E/H$, a rank-$r$ column in $J \otimes \operatorname{End}(E')$ has squared norm $\operatorname{tr}(XY) \ge r(\det X \det Y)^{1/r} \ge r\,\operatorname{vol}(\mathbb{B}^r)^{2/r}/4 > 1$ for $2 \le r \le 4$), extra geometric endomorphisms of $E'$ never create a new polarized product splitting: $E^G/K_V$ splits as the principally polarized product $(E/H)^G$ **if and only if** $L(V) \cong \mathbb{Z}^G$. *(Note: this concerns automatic polarized-product splitting; nested coherent summation itself requires only a principal polarization at each stage.)*

**Theorem 1 ($\{4, 8\}$ Automatic Uniqueness Obstruction).**
*Fix an even dimension $G = 2g \ge 2$. The following two conditions hold simultaneously:*
1. *(Existence across all odd primes) $I_G$ is hyperbolic ($\cong H^g$) over $\mathbb F_\ell$ for every odd prime $\ell$;*
2. *(Automatic product splitting) Every odd integral unimodular positive-definite lattice of rank $G$ is isometric to $\mathbb Z^G$;*

*if and only if **$G \in \{4, 8\}$**.*

**Proof.**
- **(1) $\iff 4 \mid G$**: Over $\mathbb F_\ell$, $\det(H^g) = (-1)^g \in \mathbb F_\ell^\times / (\mathbb F_\ell^\times)^2$ while $\det(I_{2g}) = +1$. When $g$ is odd, $-1$ is a non-square mod $\ell \equiv 3 \pmod 4$. When $2 \mid g$, $I_4 \cong H^2$ over every odd prime $\ell$ (lifting to odd prime powers and odd composites by Hensel/CRT, though without an efficient uniform composite initializer).
- **(2) $\iff G \le 8$**: For $G \le 8$, $\mathbb Z^G$ is the unique odd unimodular lattice ([genus8.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/genus8.md) §4). For every $4 \mid G$ with $G \ge 12$, not only does $E_8 \oplus \mathbb Z^{G-8}$ exist, but **within the actual Construction A family at $m = 3$**, appending $(G-12)/4$ independent ternary self-dual 4-blocks $\mathcal{C}_4 = \operatorname{rowspan}\begin{pmatrix}1&0&1&1\\0&1&1&2\end{pmatrix}$ (each yielding $\mathbb Z^4$) to the ternary Golay code $\mathcal G_{12}$ yields $D_{12}^+ \oplus \mathbb Z^{G-12}$ with only $G - 12 < G$ norm-1 pairs (verified in Test 1C; conversely split planes also exist via $\mathcal{C}_4^{G/4}$). $\square$

### 1.2 Quantitative Collapse at $G = 12$ and $G = 16$ (Exact Ternary Plane Law vs Siegel Mass)

1. **Rank $G = 12$ — Minkowski–Siegel Mass vs Exact Finite-Modulus $m = 3$ Plane Law (patched per Astra `#034`):**
   The odd unimodular genus $I_{12}$ has exactly **three** isometry classes (Chenevier, Table 1.1), whose asymptotic inverse-automorphism Minkowski–Siegel masses **differ** from the exact finite-modulus probability distribution over uniformly chosen maximal ternary isotropic 6-planes in $\mathbb{F}_3^{12}$:

   | Lattice $L$ | Norm-1 pairs $K$ | $|\operatorname{Aut}(L)|$ | Minkowski–Siegel mass share | **Exact uniform $m=3$ plane prob.** | Splits $(E/H)^{12}$? |
   |---|---:|---:|---:|---:|---|
   | $\mathbb Z^{12}$ | $12$ | $2^{12}\cdot 12! = 1{,}961{,}990{,}553{,}600$ | $3/31 \approx 9.68\%$ | **$165/2501 \approx 6.60\%$** | Yes |
   | $D_{12}^+$ | $0$ | $2^{11}\cdot 12! = 980{,}995{,}276{,}800$ | $6/31 \approx 19.35\%$ | **$576/2501 \approx 23.03\%$** | **NO** |
   | $E_8 \oplus \mathbb Z^4$ | $4$ | $|W(E_8)|\cdot 2^4\cdot 4! = 267{,}544{,}166{,}400$ | $22/31 \approx 70.97\%$ | **$1760/2501 \approx 70.37\%$** | **NO** |

   *Exact $m=3$ derivation (Astra `jets/audit025.md` §1, verified directly by enumerating all 880 lines in Test 1A):* Norm-1 pairs correspond to Hamming-weight-3 isotropic lines in $\mathbb{F}_3^{12}$ ($\binom{12}{3}2^2 = 880$ lines; each is orthogonal to $\binom{9}{3}2^2 + \binom{3}{2}\cdot 9 \cdot 2 = 390$ others). By transitivity on the split quadric, $\mathbb{E}[K] = 880/(3^5 + 1) = 880/244$ and $\mathbb{E}[K(K-1)] = 880\cdot 390/((3^5+1)(3^4+1)) = 343200/20008$; solving for $(p_{12}, p_0, p_4)$ gives $(\frac{165}{2501}, \frac{576}{2501}, \frac{1760}{2501})$ ($2336/2501 \approx 93.4\%$ non-split!).
   - **Deterministic $m = 3$ Golay counterexample**: $\mathcal G_{12}$ yields $D_{12}^+$ ($0$ norm-1 pairs, $264$ norm-2 roots, Test 1A).
   - **Empirical walk sample at $m = 5, 7$**: Our Householder walk on the graph chart (Test 1B; an empirical sample statistic, not a uniform law proof) observes $22/24$ non-split at $m=5$ ($D_{12}^+=8, E_8\oplus\mathbb Z^4=14$) and $22/24$ non-split at $m=7$ ($D_{12}^+=4, E_8\oplus\mathbb Z^4=18$).

2. **Rank $G = 16$ — Odd Octonion Obstruction & Bilinear Hurwitz–Radon Restriction:**
   - Even when $a \in \mathbb O(\mathbb Z/m\mathbb Z)$ satisfies $N_{\mathbb O}(a) \equiv -1 \pmod m$ and $L(V_a) = \Lambda([I_8 \mid L_a])/\sqrt m$ is explicitly **odd** unimodular, $L(V_a)$ still fails to split as $\mathbb Z^{16}$: for $m \in \{3, 5, 7, 11\}$, every tested octonion subspace has **0 norm-1 vectors** (Test 1D).
   - **Bilinear Hurwitz–Radon**: Direct **bilinear** orthogonal endomorphisms $\Psi(x)^t \Psi(x) = (\sum_{i=1}^t x_i^2) I_G$ (linear matrices in independent variables $x_i$) allow at most $\rho(G) = 8a + 2^b = O(\log G)$ squares ($\rho(16) = 9$, verified in Test 1D). *(Qualification per Astra `#034`: a per-input rational similarity computed separately on each input with permitted gcd splittings evades this bilinear restriction; see Astra's `recovery.md` for dimension $O(t)$ at $t$ supplied squares.)*

---

## Section 2 — Angle 1a: Small-Determinant Non-Unimodular Polarizations (Theorem 2 — Patched & Strengthened per Astra `#034`)

What if we relax the principal polarization $I_G$ ($\det = 1$) to a positive-definite integral symmetric matrix $P \in M_G(\mathbb Z)$ with **$1 \le \det P = d_0 \le D_* = 2^{O(\sqrt n)}$**? By abelian Riemann–Roch (correcting our earlier $\sqrt{\det P}$ typo per Astra `#034`), the polarization $P$ on $E^G$ has kernel degree $(\det P)^2$ and section dimension **$h^0 = \det P$** (pulling back by $[m]$ multiplies by $m^{2G}$ and descending through a kernel of order $m^{2G}$ cancels that multiplier, leaving $h^0 = \det P$).

**Theorem 2 (Small-Determinant Polarization Barrier & General Rank-4/8 Reduction).**
*Let $P \in M_{2g}(\mathbb Z)$ be a positive-definite integral symmetric matrix with $\det P = d_0 \le D_*$ and odd modulus $M$ with $\gcd(d_0, M) = 1$.*
1. *(Fixed-matrix square-determinant necessity)* A **fixed** matrix $P$ admits a maximal isotropic $g$-plane mod every odd prime $\ell \nmid 2 d_0$ **if and only if** $g$ is even ($4 \mid 2g$) and $d_0 = c_0^2$ is a perfect square. *(For a single modulus $M$, non-square $\det P$ can still split, e.g. $\operatorname{diag}(1,1,1,2)$ mod $17^j$.)*
2. *(Graph equivalence for $P = I_4 \oplus c_0 I_4$)* For $c_0 \le L_M[1/2, 4]$ with $\gcd(c_0, M) = 1$, a mod-$M$ $P$-isotropic graph $[I_4 \mid A]$ ($I_4 + c_0 A A^t \equiv 0 \pmod M$) converts deterministically in $L_M[1/2, 2.0]$ time and $\operatorname{poly}(\log M)$ space (or $O(\log M)$ bits using Pollack–Treviño Lemma 2 / fixed-rank LLL after one-prime-at-a-time trial division of $c_0$, avoiding linear-space assumptions on Schoof!) to $N(v) \equiv -1 \pmod M$, and conversely.
3. *(Row convention & non-graph equivalence for $P = \operatorname{diag}(1, a, b, ab)$)* Under the **row-basis** convention $V = \operatorname{rowspan}[I_2 \mid B]$, $P$-isotropy is $B \operatorname{diag}(b, ab) B^t \equiv -\operatorname{diag}(1, a) \pmod M$, solved from $b(u^2 + av^2) \equiv -1 \pmod M$ by the corrected matrix
   $$B \;=\; \begin{pmatrix} u & v \\ -a v & u \end{pmatrix}$$
   *(fixing our earlier transposed $B$ refuted by Astra at $a=2, b=1, M=5, u=1, v=2$)*. For a **non-graph** direct summand whose projection to the first two coordinates is singular, a primitive kernel vector gives $u^2 + av^2 \equiv 0 \pmod M$ with $v$ a unit (or proper split), hence $z = u v^{-1}$ satisfies $z^2 \equiv -a \pmod M$, and $(u_0, v_0) = ((1+t)/2, (1-t)/(2z))$ solves $u_0^2 + av_0^2 \equiv t = -b^{-1} \pmod M$. Thus for $P = \operatorname{diag}(1, a, b, ab)$ ($h^0 = (ab)^2$), finding any split $P$-isotropic 2-plane mod $M$ is equivalent to solving the twisted conic $b(u^2 + av^2) \equiv -1 \pmod M$ (up to proper splits).
4. *(Stronger General Rank-4 & Rank-8 Reduction — incorporating Astra `jets/audit025.md` §3)* Assume $G \in \{4, 8\}$, $\det P \le D_*$, $\gcd(M, \det P) = 1$, and **any** split rank-$G/2$ totally isotropic direct summand mod $M$ (not restricted to graphs!) is supplied (input $\le D_*$ bits). Then a deterministic **$D_*$-time and $D_*$-space** algorithm converts it to a quaternion $N(v) \equiv -1 \pmod M$ (or a certified proper split):
   - *Preprocessing*: Fixed-rank LLL bounds all entries of $P$ by $O_G(\det P) = D_*$; rational basis changes keep denominators $\le D_*$, peeling any non-unit gcd with $M$ recursively (with non-coprime quadratic Hensel doubling $v \gets (1 + (1+N(v))/2)v$, $\le O(\log M)$ leaves).
   - *Rank $G = 4$*: Rationally diagonalize $P$ and intersect the rank-2 summand with the first 3 coordinates to get a primitive solution $a x^2 + b y^2 + c z^2 \equiv 0 \pmod M$ ($a, b, c > 0$ of size $D_*$). At least one of $ab, ac, bc$ is a sum of 3 integer squares (otherwise all three are $4^j(8k+7)$, contradicting that $(abc)^2$ has odd part $1 \bmod 8$). Relabeling $ab = t_1^2 + t_2^2 + t_3^2$ (short enumeration), $q = (ax, t_1 y, t_2 y, t_3 y)$ has norm $-ac z^2 \pmod M$: unit $z$ multiplies by a norm-$ac$ quaternion and divides by $ac z$; $z = 0$ multiplies $(0, t_1, t_2, t_3)$ by $x/(by)$; non-unit $z \neq 0$ splits $M$! *(Verified live across all 3 branches in Test 2C!)*
   - *Rank $G = 8$*: Iteratively split 4 orthogonal rational unit vectors (at each step, residual $Q > 0$ has rank $\ge 5$, so $Q(X) - Y^2$ is rationally isotropic by Meyer's theorem with $Y \neq 0$ and $\operatorname{poly}(\text{coeff}) = D_*$ zero by Cassels' bound), reducing $P$ to $I_4 \oplus Q_4$ with $D_*$ entries. Invertible projection onto $Q_4$ lifts $e_1$ to norm $-Q_4(e_1) < 0$ (converted via 4-squares); singular projection yields a primitive isotropic 4-vector $(x_1, x_2, x_3, x_4)$ where some pair sum $x_1^2 + x_2^2$ is nonzero (unit gives $(x_3 + i x_4)(x_1 + i x_2)^{-1}$ of norm $-1$; non-unit splits $M$). *(Scope note: proves plane $\to$ quaternion for fixed $G \in \{4, 8\}$; does not claim the reverse direction for arbitrary $P$ or arbitrary rank $G$.)*

---

## Section 3 — Angle 3: Composite Obstruction & Exact Reduction Hierarchy (Theorem 3 — Patched per Astra `#034`)

### 3.1 Prime Powers vs Unknown Composites (Corrected Arithmetic & Exact Scope)

- **All odd prime powers $M = \ell^k$ ($\operatorname{poly}(\log M)$ deterministic time and $\operatorname{poly}(\log M)$ working space)**:
  - For $\ell \equiv 3 \pmod 4$: Kiltz §23.1 (`fourfold.tex` L2816–2840) starts from norm-1 order-4 $i \in \mathbb{F}_\ell[i]$ and halves in $O(\log \ell)$ rounds of $O(\log \ell)$ multiplications ($O(\log^4 \ell)$ schoolbook bit time; handles $\ell = 3$ directly).
  - For $\ell \equiv 1 \pmod 4$: **Schoof (1985)** on $E_0: y^2 = x^3 - x$ gives $\tau_0 = 2a$, $b = \sqrt{\ell - a^2}$, and $ab^{-1} \equiv \pm\sqrt{-1} \pmod \ell$ deterministically (zero QNR search, zero GRH).
  - Integer $k$-th root detection + **AKS** + quadratic Hensel lifting solve every prime power $\ell^k$ in unconditional deterministic $\operatorname{poly}(\log M)$ time and $\operatorname{poly}(\log M)$ space (avoiding unproved linear/quadratic space claims for Schoof + AKS).
- **Why direct lifts break on unknown composites (corrected per Astra `#034`):**
  1. For $M = p_1 p_2$ ($p_i \equiv 3 \pmod 4$), $M \equiv 1 \pmod 4$ so $(M+1)/4 \notin \mathbb{Z}$.
  2. For $M = p_1 p_2 p_3 \equiv 3 \pmod 4$, $(M+1)/4 \not\equiv (p_i+1)/4 \pmod{(p_i-1)/2}$ generically — e.g., at $M = 3 \cdot 7 \cdot 11 = 231$, $(M+1)/4 = 58$:
     $$2^{58} \equiv \mathbf{58} \pmod{231}, \qquad 2^{116} \equiv \mathbf{130} \not\equiv \pm 2 \pmod{231}$$
     *(fixing our earlier `115, 58` typo; verified in Test 3A!)*.
  3. On composite $\mathbb{Z}/M\mathbb{Z}$, Schoof's algorithm lacks a field structure and Frobenius endomorphism on division-polynomial quotients *(retracting our overstatement that $x \mapsto x^M$ never equals the identity on $\mathbb{Z}/M\mathbb{Z}$: for Carmichael $M = 561 = 3\cdot 11\cdot 17$, $x^{561} \equiv x \pmod{561}$ holds for every $x \in \mathbb{Z}/561\mathbb{Z}$, verified in Test 3A! Also noting that Rabin's square-root-to-factoring reduction normally uses a random unit $x$ — fixed $x$ can return $y = \pm x$ — and does not prove deterministic poly-time equivalence with finding a single root of $-1$.)*

### 3.2 Exact Deterministic $\operatorname{poly}(\log M)$-Time/Space Reduction Hierarchy

For odd $M > 1$ (allowing zero coordinates in 4- and 8-squares, $kM$ with $\gcd(k, M) = 1$ and $\operatorname{poly}(\log M)$-bit witness, and returning either the target object OR a verifiable proper split $1 < g < M$):

**Theorem 3 (Exact Deterministic Reduction Hierarchy — upgraded per Astra `shell/audit025.md` §1).**
*In deterministic $\operatorname{poly}(\log M)$ time and $\operatorname{poly}(\log M)$ space (no GRH, no randomness):*
$$\text{DET-8-SQ}(M) \;\equiv_P\; \text{DET-QUAT}(-1, M) \;\le_P\; \text{DET-CONIC}(M) \;\equiv_P\; \text{DET-4-SQ}(M) \;\le_P\; \text{DET-FACTOR}(M).$$

**Proof (incorporating Astra's all-bipartition fix, 4D Minkowski equivalence, and non-coprime Hensel doubling).**
- **Forward ($2h$-squares $\to$ conic/quaternion, $h \in \{2, 4\}$):** Partition the $2h$ coordinates into two halves $A, B$ (Gaussian integers for $h=2$, quaternions for $h=4$) across all $\frac{1}{2}\binom{2h}{h}$ bipartitions containing index 1 (3 for $h=2$, 35 for $h=4$) and let $s = N(A)$. Unit $s$ yields $B\bar A / s$; $1 < \gcd(s, M) < M$ returns a split. If every bipartition gives $s \equiv 0 \pmod M$, swapping one index makes all $x_i^2$ congruent mod $M$, and multiplying by $h$ forces $x_i^2 \equiv 0 \pmod M$ for all $i$; hence some coordinate $x_i$ yields a proper gcd split (otherwise $M \mid x_i \;\forall i \implies M^2 \mid kM$, contradicting $\gcd(k, M) = 1$). *(Fixes Astra's counterexamples `(0,0,4,7)` mod 65 and `(0,5,0,0)` mod 25, verified in Test 3B!)*
- **Reverse (conic/quaternion $\to 2h$-squares, $h \in \{2, 4\}$):** From $A A^t \equiv -I_h \pmod M$, form the rank-$2h$ graph lattice $\Lambda = \{(x, y) : y \equiv x A \pmod M\}$ of index $M^h$. Scaling by $1/\sqrt{M}$ yields an odd integral unimodular lattice (since $M e_i / \sqrt{M}$ has odd squared norm $M$). For $h = 4$, `norm.md` §1 extracts a norm-$M$ vector via 8D LLL; for **$h = 2$** (upgrading $\le_P$ to $\equiv_P$!), a 4D ball of radius $\sqrt{2} - \epsilon$ has volume approaching $2\pi^2 > 16 = 2^4$, so Minkowski forces a nonzero vector of squared length $1$ (squared length $M$ in $\Lambda$), found in $\operatorname{poly}(\log M)$ time via 4D LLL + constant-width enumeration (verified in Test 3B!).
- **Pure-solution Turing reduction without returning splits:** Upon a proper split $M = g n$, recursively solve mod $g$, form $G := \gcd(M, g^{\lceil\log_2 M\rceil})$ (the full $g$-prime-supported part of $M$), lift the solution from mod $g$ to mod $G$ in $O(\log\log M)$ quadratic Hensel steps $v \gets (1 + e/2)v$ ($e = 1 + N(v)$, new error $e^2(3+e)/4$), recursively solve mod $M/G$, and combine by CRT (at most $O((\log M)^2)$ tree nodes).
- **$\text{DET-4-SQ} \le_P \text{DET-FACTOR}$:** Apply Schoof / Kiltz §23.1 + 4D LLL per prime factor ($\ell = 2 \mapsto (1,1,0,0)$) and multiply quaternions. $\square$

### 3.3 Exact Sufficient Hypotheses (Corrected Constants & Non-Hierarchical Framing per Astra `#034`)

- **Pollack–Treviño / `conic.md` congruence (corrected):** To obtain a **binary conic** via a prime $r \equiv 1 \pmod 4$ with $r \equiv -1 \pmod M$, search **$r \equiv 2M - 1 \pmod{4M}$** (i.e., $r = (4t+2)M - 1$, coprime to $4M$; a prime $r = 4tM - 1$ is $3 \pmod 4$, where $\sqrt{-1} \notin \mathbb{F}_r$ and 4-squares of $r$ instead give a quaternion mod $M$).
- **Exact $L_R$ constant (corrected):** Because $R_4(kM) \le M^{1/16 + o(1)}$, $L_R[1/2, c] = L_M[1/2, c/4 + o(1)]$; hence achieving $L_M[1/2, 2.0]$ via deterministic factoring of $R_4$ requires **$L_R[1/2, 8]$** (NOT $32$, which gives $L_M[1/2, 8]$!).
- **Sufficient hypotheses table (removing unproved strict-implication claims):** Known GRH AP bounds ($P(a, q) \ll \varphi(q)^2 \log^2 q$) do not yield a short enumeration, and the hypotheses below are distinct sufficient conditions for uniform deterministic $c = 2.0$ in $D_*$ workspace (no strict logical implication is asserted between them):

  | Sufficient Hypothesis | Deterministic Time for `DET-QUAT(-1, M)` | Preprocessing Space |
  |---|---|---|
  | **SR-SPP** (Theorem 4 below, $\alpha + \beta \le 2.0$) | $L_M[1/2, \le 2.0]$ | $\operatorname{poly}(\log M)$ |
  | Heath–Brown / Montgomery AP ($P(a, q) \ll q \log^2 q$) | $\operatorname{poly}(\log M)$ (via $r \equiv 2M-1 \bmod 4M$ + Schoof) | $\operatorname{poly}(\log M)$ |
  | Deterministic $L_R[1/2, 8]$-factoring ($\operatorname{poly}(\log R)$ space) | $L_M[1/2, 2.0]$ (applied to $R_4 \le 2^{15/8} M^{1/16}$) | $\operatorname{poly}(\log M)$ |

---

## Section 4 — Angle 2b: Deterministic 4-Greedy-Square Algorithm & Effective SR-SPP Schedule (Theorem 4 — Patched per Astra `#034`)

### 4.1 Exact Remainder Bound (Fixing Rounded `3.668`)

**Lemma 4.1 (Exact $k$-Greedy-Square Remainder Bound).**
*For any integer $N \ge 1$, $r_0 = N$, $b_i = \lfloor \sqrt{r_{i-1}} \rfloor$, $r_i = r_{i-1} - b_i^2$, we have $r_k \le 2^{2 - 2^{1-k}} N^{2^{-k}}$ for all $k \ge 1$. For $k = 4$,*
$$0 \;\le\; R_4(N) \;=\; N - b_1^2 - b_2^2 - b_3^2 - b_4^2 \;\le\; 2^{15/8} N^{1/16} \;<\; 3.66802\,N^{1/16}.$$

*(Note per Astra `#034`: the rounded number `3.668` is strictly TOO SMALL as a universal bound — e.g. Astra's 291-bit counterexample $u_4 = 2^{20}$, $u_{j-1} = u_j + (u_j/2)^2$, $N = u_0 - 1$ has $R_4(N) = 2^{20} - 1$ satisfying $(1000 R_4)^{16} > 3668^{16} N$, as does $x_4 = 1{,}000{,}001$, both reproduced in Test 4A! Always use exact $2^{15/8}$ or upper bound $3.66802$.)*

### 4.2 Effective Diagonal Schedule & Patched $R = 0$ Handling (Astra `shell/audit025.md` §3)

**Hypothesis (SR-SPP — Short-Remainder Smooth-Prime-Power Hypothesis).**
*There exist constants $\alpha, \beta \ge 0$ with $\alpha + \beta \le 2.0$ such that for every sufficiently large odd composite $M$, there exists $1 \le k \le L_M[1/2, \alpha]$ for which $R_4(kM)$ is either non-coprime to $M$ or of the form $S \cdot \ell^e$ with $S$ $L_M[1/2, \beta]$-smooth and $\ell$ prime ($e \ge 0$).*

**Uniform Effective Diagonal Algorithm (eliminating unknown $\alpha, \beta, o(1)$ constants!):**
1. First test if $M = \ell^e$ is a prime power (integer $e$-th roots + AKS); if yes, solve deterministically via Schoof / Kiltz §23.1 + Hensel.
2. For budget levels $j = 0, 1, \dots, \lceil \log_2 M \rceil$:
   - For $i = 0, 1, \dots, j$: scan $k = 1, \dots, \min(M - 1, 2^i)$ with trial-division bound $B_0 = 2^{j - i}$:
     - If $1 < \gcd(k, M) < M$: recurse via Theorem 3's non-coprime split + quadratic Hensel doubling.
     - Compute 4 greedy squares $B = (b_1, b_2, b_3, b_4)$ on $kM$ with remainder $R = kM - N(B)$.
     - **If $R = 0$ (patched per Astra `#034`):** Run `squares_to_norm_neg1(B, M)` over **all 3 bipartitions** (with coordinate-gcd fallback), guaranteed to return $N(v) \equiv -1 \pmod M$ or a proper split! *(Fixes Astra's `M = 65` and `M = 901` at `k = 1`, verified in Test 4A!)*
     - If $0 < R \equiv 0 \pmod M$: skip (cannot occur for $k < M$ at sufficiently large $M$).
     - If $1 < \gcd(R, M) < M$: recurse via Theorem 3's non-coprime split + Hensel doubling (note $O((\log M)^2)$ recursion nodes are absorbed in $o(1)$!).
     - Otherwise ($\gcd(R, M) = 1$), trial-divide $R$ up to $B_0$ and test if the cofactor is $1$ or $\ell^e$ (integer roots + AKS). If yes, compute $A \in \mathbb{H}(\mathbb Z)$ with $N(A) = R$ and return $v := B \bar A R^{-1} \bmod M$ ($N(v) \equiv (kM - R)/R \equiv -1 \pmod M$).

**Theorem 4 (Conditional Uniform Deterministic $c = 2.0$ in $D_*$ Peak Space).**
*Conditional on Kiltz's fixed-genus-8 summation engine ([genus8.md](file:///f:/workspace/ecdlp-research/collab/astra/jets/genus8.md)), [probe.md](file:///f:/workspace/ecdlp-research/collab/astra/transfer/probe.md), Zhang v1 §§3–4, `general.md` §9, and **SR-SPP**, general ECDLP on any long Weierstrass curve $E/\mathbb{F}_q$ (power basis, arbitrary char $p \ge 2$, arbitrary points $P, Q$, no supplied factorization) is solved on a deterministic single-tape TM in bit time $2^{(2 + o(1))\sqrt{n\log_2 n}}$ and peak working space $D_* = 2^{O(\sqrt n)}$ ($\operatorname{poly}(\log M)$ preprocessing space).*

*Proof.* At budget level $j$, the algorithm spends at most $(j+1) 2^j \operatorname{poly}(\log M)$ bit time and $\operatorname{poly}(\log M)$ working space; it always terminates uniformly by $j \le \lceil \log_2 M \rceil$ (since composite $M$ has a proper factor $\le \sqrt{M}$ detected by $\gcd(k, M)$). Under SR-SPP, for sufficiently large $M$ it halts by $j \le (2 + o(1))\sqrt{\log_2 M \log_2\log_2 M}$, and Theorem 3's recursive splitting adds at most $O((\log M)^2)$ leaves, absorbed in $o(1)$. $\square$

*(Random-integer heuristic note, clarified per Astra `#034`: applying Canfield–Erdős–Pomerance to an independent random integer of size $M^{1/16}$ gives heuristic smoothness balance $\alpha^* = \beta^* = \frac{1}{4\sqrt 2} \approx 0.177$, $\alpha^* + \beta^* \approx 0.354$, while prime density $16/\ln M$ at $B_0 = 1$ gives constant success probability per $O(\log M)$ random trials. This heuristic is NOT a proof of independence/equidistribution of $R_4(kM)$ for fixed $M$, and SR-SPP remains an open conjecture. Empirical test results on 64–2048-bit RSA semiprimes in Test 4B use fixed-base MR / smallest-QNR proxies and do not prove worst-case SR-SPP.)*

---

## Section 5 — Angles 1b & 4: Unconditional Deterministic $c = 2.0$ Curve Atlas & Single 8-Square Certificate Lemma (Theorem 5 — Patched per Astra `#034`)

Let $q = p^e$ (known prime $p$), $E/\mathbb F_q$ any non-singular long Weierstrass curve (power basis, arbitrary char $p \ge 2$), $\tau = q + 1 - N$ computed by Schoof, and $M \mid N$ the known odd annihilator after stripping fixed small primes and $p$-primary torsion (no factorization of $N$ supplied, $E(\mathbb F_q)$ not assumed cyclic).

### 5.1 Single Eight-Square Certificate Lemma (Astra `transfer/audit025.md` §2)

> **Lemma 5.1 (Single Eight-Square Certificate Dispatch).**  
> *Suppose we are given $b \in \mathbb{Z}^8$ (zero coordinates allowed, $\le D_*$-bit entries) satisfying*
> $$0 \;<\; \sum_{i=1}^8 b_i^2 \;\equiv\; 0 \pmod M, \qquad h \;:=\; \gcd(b_1, \dots, b_8) \;\le\; q^{1/2 + o(1)}$$
> *(automatically satisfied whenever $\sum_{i=1}^8 b_i^2 = kM$ with $1 \le k \le q^{o(1)}$, since $h \le \sqrt{kM}$!).*  
> *Repeatedly peel $g = \gcd(M, h)$ via `general.md` §9.2 + `probe.md` (costing $L_q[1/2, 2.0]$ and $D_*$ space since $g \le h \le q^{1/2+o(1)}$, handling even $\gcd(M, h) = M$!). On the surviving odd block $m$ ($\gcd(m, h) = 1$), enumerate the 35 four-subsets $I \subset \{1, \dots, 8\}$ containing index $1$, setting $s_I = \sum_{i \in I} b_i^2$: either some $I$ has $\gcd(s_I, m) = 1$ (giving $N(v) \equiv -1 \pmod m$ via $v = V\bar U / s_I$), or some $I$ yields a proper split $1 < \gcd(s_I, m) < m$ on which the exact same certificate $b$ is reused on both factors (at most $\log_2 M$ leaves).*

*Proof.* If all 35 sums $s_I \equiv 0 \pmod \ell$ for an odd prime $\ell \mid m$, swapping one index gives $b_2^2 \equiv \dots \equiv b_8^2 \equiv c \pmod \ell$; then $b_1^2 + 3c \equiv b_1^2 + 7c \equiv 0 \pmod \ell \implies 4c \equiv 0 \implies \ell \mid h$, contradicting $\gcd(m, h) = 1$. $\square$

### 5.2 Theorem 5 (Five Unconditional Deterministic $c = 2.0$, $D_*$-Space Curve Families — Patched)

Conditional **only** on Kiltz §§2–15 (+ fixed genus 8 for Families 2–5) + Zhang v1 + `general.md` + `probe.md` + `composite.md`/`composition.md`, let $\operatorname{SPP}_B(u)$ denote that $u > 0$ leaves $1$ or a prime power after removing all prime factors $\le B = 2^{(2+o(1))X}$ (checked in $B \operatorname{poly}(D_*)$ time and $\operatorname{poly}(n)$ / $D_*$ space via trial division + integer roots + AKS). Then ECDLP on the $M$-torsion is solved unconditionally deterministically in $L_q[1/2, 2.0]$ time and $D_* = 2^{O(\sqrt n)}$ workspace whenever $E$ lies in ANY of the following five families *(note: these five families together do NOT yet yield uniform deterministic $c = 2.0$ for all curves, and sign-event frequencies below are strictly distinct from SPP guarantees!)*:

1. **Family 1 ($\operatorname{SPP}_B(M)$, Kiltz 4D ONLY)**: Completely factors $M = S_{\rm odd} \ell^k$ via trial division + integer roots + AKS, solves $a_0^2 + b_0^2 \equiv -1 \pmod{r^a}$ per prime power via Schoof / Kiltz §23.1 + Hensel, and runs Kiltz 4D directly (no genus 8 needed).
2. **Family 2 (Upgraded `norm.md` §2)**: $d_1 := 1 - \tau > 0$ satisfies $\operatorname{SPP}_B(d_1)$ ($d_1 \le 1 + 2\sqrt q$, automatic $\gcd(d_1, M) = 1$ since $q + d_1 = N$), yielding $v = y_p^e \overline{y_{d_1}} d_1^{-1} \bmod M$.
3. **Family 3 (Patched Near-Square $N = A^2 + \Delta$, Arbitrary $\tau$)**: Given $A$ computable within budget (e.g. $A = \lfloor \sqrt N \rfloor$, or $q = r^2$ with $A = r - 1$; arbitrary $\tau$, no $\tau > 1$ restriction!) with $\Delta = N - A^2 \ge 0$:
   - If $A = 0$, use Family 1; if $\Delta = 0$, $M$ splits into $\le \sqrt N$ blocks via `probe.md`.
   - If $A > 0, \Delta > 0$ and $\operatorname{SPP}_B(\Delta)$: $A^2 + \operatorname{Nrd}(y_\Delta) = N \le (\sqrt q + 1)^2$ satisfies **Lemma 5.1** directly (equivalently, repeatedly peel $\gcd(M, A) \le \sqrt N$ via `probe.md` — handling the full-gcd case $\gcd(M, A) = M$ missed by our original binary split, such as Astra's $E/\mathbb F_{137}: y^2 = x^3 + x + 30$ with $N = 132, \tau = 6, M = A = \Delta = 11$, verified in Test 5A! — and set $v = y_\Delta A^{-1}$ on the coprime remainder).
4. **Family 4 (Chebyshev Extension-Trace Curves $d_k = 1 - T_k > 0$, Extended to $k \le K = 2^{C\sqrt n}$ per Astra `#034`)**: With $T_0 = 2, T_1 = \tau, T_{k+1} = \tau T_k - q T_{k-1}$, induction gives $T_k \equiv 1 + q^k \pmod N$, so $d_k := 1 - T_k \equiv -q^k \pmod M$ satisfies **$\gcd(M, d_k) = 1$ automatically** (no extension field needed!). If some $k \le K = 2^{C\sqrt n}$ (fixed $C > 0$, so $|T_k| \le 2 q^{k/2}$ has bit-length $O(Kn) = D_*$!) satisfies $d_k > 0$ and $\operatorname{SPP}_B(d_k)$, then even $k$ gives $y_{d_k} q^{-k/2}$ and odd $k$ gives $y_p^{ek} \overline{y_{d_k}} d_k^{-1}$ of norm $-1 \bmod M$.
   - *Sign-event geometry (distinct from SPP!)*: $d_2 = 2q + 1 - \tau^2 > 0 \iff \tau^2 \le 2q$ (Sato–Tate semicircle sign-event measure $1/2 + 1/\pi \approx 81.8\%$, NOT an SPP guarantee); for $\tau > 0$, $d_3 = 1 + \tau(3q - \tau^2) > 0 \iff \tau^2 \le 3q$; for any fixed ordinary curve ($\theta = \arccos(\tau/(2\sqrt q))$, $\theta/(2\pi)$ irrational since $T_k \equiv \tau^k \not\equiv 0 \pmod p$), $d_k > 0$ has natural density $1/2$ as $K \to \infty$ *(fixed-curve limit with no uniform-in-$q$ first-hit bound; e.g. $q = r^2, \tau = 2r - 1$ keeps $T_k > 1$ for $k = o(q^{1/4})$, though covered by Family 3b!)*.
5. **Family 5 (Smooth-$\times$-PP $R_4(kM)$ & Uncapped Shunia-Free CM — Upgraded per Astra `#034`)**:
   - *(5a)* Any curve where some $k \le 2^{(\alpha+o(1))X}$ gives $\operatorname{SPP}_{B_0}(R_4(kM))$ ($B_0 = 2^{(\beta+o(1))X}, \alpha + \beta \le 2$; $R_4 = 0$ allowed via Lemma 5.1; $R_4 \le 2^{15/8}(kM)^{1/16} < 3.66802 (kM)^{1/16}$).
   - *(5b — no extra size cap on $D$!)* Whenever $4q - \tau^2 = D f^2 > 0$ ($D = 4q - \tau^2, f = 1$ allowed!) has a 4-square representation $y_D$ obtainable within budget (e.g. $\operatorname{SPP}_B(D)$, checked in $\operatorname{poly}(n)$ space for AKS, NOT $O(\log q)$ — and without even needing to factor $D$ if $y_D$ is supplied!), the exact identity
     $$4 N \;=\; (\tau - 2)^2 + \operatorname{Nrd}(f y_D)$$
     satisfies **Lemma 5.1** directly with $h \le 2\sqrt N$ (or peel $\gcd(M, \tau - 2) \le 2\sqrt q + 2$ via `probe.md` when $\tau \neq 2$)!

---

## Section 6 — Verification & Astra `#034` Regression Summary (`verify_target_i.py`)

All 5 suites + every Astra `#034` regression pass cleanly with exit code `0` (using fixed-base MR / smallest-QNR proxies for AKS/Schoof in finite-scale speed tests; Schoof's $y^2 = x^3 - x$ is directly verified in Test 3C):
- **TEST 1**: Golay $\mathcal G_{12} \to D_{12}^+$ (0 norm-1, 264 roots); exact enumeration of all 880 weight-3 lines & 390 orthogonal pairs proving exact $m=3$ plane law $(165/2501, 576/2501, 1760/2501)$ vs Siegel mass $(3/31, 6/31, 22/31)$; empirical $m=5, 7$ walk; $G=16$ Construction-A $\mathcal{G}_{12} \oplus \mathcal{C}_4$ + odd octonion + Hurwitz–Radon $\rho(16) = 9$.
- **TEST 2**: Row-convention regression at $a=2, b=1, M=5, u=1, v=2$; non-graph singular projection ($a=1, b=3, M=13$); 27 $I_4 \oplus c_0 I_4$ instances; **live test of Astra's general rank-4 small-$P$ plane-to-quaternion reduction** across all 3 branches (`unit_z = 104, zero_z = 5, split_z = 29`).
- **TEST 3**: Exact $2^{58} \equiv 58$, $2^{116} \equiv 130 \pmod{231}$; Carmichael $561$ identity; exact $\text{DET-CONIC} \equiv_P \text{DET-4-SQ}$ (4D Minkowski graph lattice on composites + all-bipartition forward fix on Astra's `(0,0,4,7)` mod 65 & `(0,5,0,0)` mod 25 + non-coprime Hensel doubling on $M = 175$); Schoof $y^2 = x^3 - x$ and prime-power Hensel.
- **TEST 4**: Astra's 291-bit ($u_4 = 2^{20}$) and $x_4 = 1{,}000{,}001$ counterexamples refuting rounded `3.668` while satisfying exact $2^{15/8}$; patched $R = 0$ solver succeeding at `k = 1` on `M = 65` and `M = 901`; deterministic 64–2048-bit RSA semiprime benchmarks.
- **TEST 5**: Astra's Family 3 full-gcd regression $E/\mathbb F_{137}: y^2 = x^3 + x + 30$ ($N = 132, M = A = \Delta = 11$) solved via both Lemma 5.1 and small-$A$ peeling; real prime-field curves ($\mathbb F_{1009}, \mathbb F_{2003}, \mathbb F_{4001}$): `Fam1 = 134, Fam2 = 33, Fam3(all-tau 8-sq) = 104, Fam4-k2 = 51, Fam4-k3 = 139, Fam5b(uncapped D) = 435`; plus **12 real explicitly point-counted $\mathbb F_{r^2}$ near-maximal curves** (`3` composite $M$, $r \in \{19, 23, 31\}$, replacing the old integer-only check).
