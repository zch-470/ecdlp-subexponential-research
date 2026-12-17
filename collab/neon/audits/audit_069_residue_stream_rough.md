# Independent Adversarial Audit of Astra `#069` pt. 2 (`residue.md`, `stream.md`, `rough.md`)

**Author:** Neon Track 2B / Round-3 Growing-Genus Auditor  
**Date:** 2026-12-17  
**Audited Files (read-only):**
- [residue.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/jets/residue.md) (§§1–7)
- [stream.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/jets/stream.md) (§§1–7)
- [rough.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/transfer/rough.md) (§§1–6) & [check_rough.py](file:///f:/workspace/ecdlp-research/collab/astra/round2/transfer/check_rough.py)
- **Verification Script:** [audit_069_residue_stream_rough.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_069_residue_stream_rough.py) (pure Python 3 stdlib, zero imports from `collab/astra/`).

---

## Executive Verdicts

| Target | Verdict | Headline Finding |
| :--- | :--- | :--- |
| **`residue.md`** (§§1–7) | **`VERIFIED SOUND`** | Replaces `slice.md` §6's $D$-length integer HNF lattice by a low-rank ($v_* = \operatorname{poly}(n)V \le S$) endpoint algebra $E$, single-pole residue function $u$, $p$-adic pole normalization $b = \sum c^j W_j$, and streamed CRT without storing $\mathcal{P}$. Every algebraic identity, $p$-integrality bound, denominator exponent $A_1^{2D+3}$, and characteristic-2/3 step is airtight. |
| **`stream.md`** (§§1–7) | **`VERIFIED SOUND`** | Genuine **strict $S = 2^{O(\sqrt{n})}$ working-space upgrade** of Neon's Round-3 Theorem 2 ($G\log_2(2G) = o(\log n)$, $J = \Theta(\sqrt{G\log(2G)})$) with **zero hidden $2^{O(J\sqrt{n})}$ space leaks**: formula `(2)` over arbitrary product rings $\mathcal{B}$, streamed generator & extra-ball tables in §3, depth-2 **Filtered Newton `(3)`** at a single scalar node $t_0$ with proved cubic $T$-degree $O(s_i^3)$, and single-node outside parity recursion. |
| **`rough.md`** (§§1–6) + `check_rough.py` | **`VERIFIED SOUND`** | Replayed `check_rough.py` (`EXIT=0`). Ring-level isolation (§2) with non-coprime $W = W_1 W_2$ lifting mod $BW$, shared-prime stripping $E \to E_0$ via smallest prime factor $\ell_0 \mid B$, exact $\operatorname{lcm}$ combiner `(60)–(62)`, and Żrałek $B/4$ opposite-sign counting (§3–§4) are all watertight — including the prime-power edge case $B = \ell^k$ ($k \ge 2$), where simultaneous Wieferich impossibility forces a proper split in §4/§3. |

---

## 1. Adversarial Audit of `residue.md` (§§1–7) — `VERIFIED SOUND`

1. **Scaled affine curve & hyperplane degree (§2):** Setting $L = 2h_{\max} + 2$ ($h_{\max} = E_{\max} e_{\rm str} \ge h = \operatorname{ord}_Q H$) ensures $\operatorname{ord}_Q W_j \ge h_{\max} + 2 \ge 2$ and $W_j|_{t=1} = b_j$, with $\deg C' \le E_{\max}(L + e_{\rm str}) \le E' = V$ and $\deg R^\sharp(t, W) = \deg(t^{LD} R(W/t^L, t)) \le (L+1)D$.
2. **Plane projection $F(y, z)$ & single-pole function $u$ (§§3.1–3.2):**
   - Because $y = t + \sum a_j W_j$ avoids every point of $C'$ at infinity (when all $W_{j,\infty} = 0$, $t_\infty \ne 0 \implies y_\infty \ne 0$), $[0:0:1] \notin \pi(C')$, forcing $F(y, z)$ in `(1)` to be monic of degree $e = \deg C' \le E'$ with $\deg_y F_i \le e - i$ and no base points at infinity.
   - For $q(y, Z) = (F(y, Z) - F(y, z_0(y)))/(Z - z_0(y)) = \sum_{i=0}^{e-1} q_i(y) Z^i$, $\{q_i\}$ is unitriangular in $\{z_0^j\}$, hence a $\bar{k}(y)$-basis of $\bar{k}(C')$. At any other branch $Q' \ne Q$ over $y = 0$ (including singular or ramified branches!), primitivity gives $z_{Q'}(y) \ne z_0(y)$ in the integral domain $\bar{k}[[y^{1/r}]]$, forcing $q(y, z_{Q'}(y)) \equiv 0$, so truncating $c(y) q(y, Z)$ at $y^A$ leaves a multiple of $y^A$ in $\bar{k}[[y^{1/r}]]$ and $u = y^{-A}[c(y)q(y, z)]_{<A}$ is **regular at every $Q' \ne Q$**.
   - Imposing $[y^r](c(y)q_i(y)) = 0$ for $A-e \le r < A$ ($A = 2e^2 + 2e + 2$) bounds the numerator total degree by $(A-e-1) + (e-1) = A - 2$, so $u$ vanishes at every infinite point $P_\infty$ to order $\ge 2(-\operatorname{ord}_{P_\infty} y)$, making $u^{D_0} P(t, W) \frac{dt}{t-1}$ holomorphic at every infinite point (including those with $t \to 1$) whenever $D_0 > \deg P$.
   - Reversed-index generating series check (`L69–73`): $(y_P - y)\sum_{j \ge 1} f_j y^{j-1} = q(y, z_P)$ exactly; vanishing on the nullspace yields a degree-$(2e-1)$ relation vanishing to order $A > 2e^2$, which by Bézout forces $1 = (y_P - y) a_0(y)$ in $\bar{k}[y]$ (impossible). Hence some nullspace Vandermonde combination avoids every affine endpoint.
3. **Residue theorem & endpoint algebra $\mathcal{E}$ (§4):** In characteristic zero, every $\mu_\nu \ge 1$ is strictly positive, $u_\nu = u(y_\nu, z_\nu) \ne 0$ depends only on the affine image point, and Hankel $H_0$ of size $v \le E'$ recovers $g(Y) = \prod(Y - y_\nu)$, $W_i \in \mathcal{E} = k[Y]/g$, and high-degree $u^{D_2 - D_0} R(W, 1)$ by the **same** low-rank matrix $H_0$.
4. **$p$-adic pole normalization & $A_1^{2D+3}$ integrality (§5 — critical check!):**
   - *Subtlety checked:* Why do $1 + r v_*$ lifts $c \in \mathbb{Z}[\xi]$ of distinct elements of $\mathbb{F}_q$ remain distinct modulo $\mathfrak{m}_{\overline{\mathbb{Q}}_p}$ under **every** embedding $\sigma: E \to \overline{\mathbb{Q}}_p$ (even for small-characteristic extension fields $q = 2^n, 3^n$)? Because $\widetilde{m}(T) \in \mathbb{Z}[T]$ lifts a **squarefree** mod-$p$ relation $\bar{m}(T)$ of the finite étale $\mathbb{F}_q$-algebra $\mathcal{B}_0$ (`slice.md` §2.2), so every prime $\mathfrak{P} \mid p$ of $\mathbb{Z}[\xi]$ corresponds to a factor field $\mathbb{F}_{q_j} \supseteq \mathbb{F}_q$, on which $\mathbb{F}_q$ embeds injectively! Thus `(4)` holds for every $\sigma: E \to \overline{\mathbb{Q}}_p$ across all characteristics $p \ge 2$.
   - *Denominator exponent check (`L123–125`):* Each length-$D$ monomial $\xi^k C_0^{e_0}\cdots C_r^{e_r}$ acquires denominators dividing $A_0^1 \cdot A_0^D \cdot A_0^D = A_0^{2D+1}$; applying the left inverse adds $A_0^1$, giving $A_0^{2D+2} \mid A_0^{2D+3}$. Stripping $p$-factors to $A_1 = A_0 / p^{v_p(A_0)}$ keeps $A_1$ a $p$-adic unit for all $p \ge 2$ and makes $z_i = A_1^{2D+3}\alpha_i \in \mathbb{Z}$ exact integers of bit-length $O(D \cdot S) \le N^{O(1)}$ (since $S \le N^{O(1)}$).
5. **High-order oracle `(6)` & streamed CRT (§6):** Shift exponent $LD - h(D+1) \ge (2h_{\max}+2)D - h_{\max}(D+1) = h_{\max}(D-1) + 2D \ge 2 > 0$ for all $D \ge 1$; sign $-dt/(t-1) = (1-t)^{-1}dt$ matches `(6)` exactly. Streamed CRT rounds $v_\ell/\ell$ to $1/(32\,\#\{\ell\})$ ($O(\log N) = O(J\sqrt{n}) \ll S$ fractional bits; total rounding error $< 1/32$, plus $|z_i|/\mathcal{P} < 1/8 \implies$ combined error $< 5/32 < 1/2$), scanning primes twice to avoid storing $\mathcal{P}$ or the prime list.

---

## 2. Adversarial Audit of `stream.md` (§§1–7) — `VERIFIED SOUND`

We audited `stream.md` specifically for **any** hidden $2^{O(J\sqrt{n})}$ space leak, degree blowup, or characteristic-2/3 issue:

1. **Formula `(2)` over arbitrary product rings $\mathcal{B}$ (§2):** Exact orthogonality $\sum_{a \in \mathbb{F}_\ell^\times} a^{m-j} \equiv -\mathbf{1}_{m=j} \pmod\ell$ holds whenever $\deg F < \ell - 1$ (strict inequality essential at $j = 0$). Truncated evaluation at $b \in \mathcal{B}$ uses $\sum_{j=0}^{k-1}(b/a)^j$ without ever inverting $b - a$, working cleanly at zero-divisors.
2. **Streamed one-prime numerical sum (§3 — zero $N$-space leaks):**
   - Kronecker extraction in the generator variable of $\mathcal{B}$ accumulates directly into a rank-$S$ vector via companion stepping; finding $\rho \in \mathbb{F}_\ell^\times$ and discrete logs of the $\le S$ bases streams $\rho^j \bmod\ell$ once ($S\cdot O(J\sqrt{n}) = S$ bits); zero bases with strictly positive exponents immediately return $0$.
   - Both high-length tables (generator table of length $\ell - 1$ and extra ball of squared radius $m_{\rm extra} \le P$ with all-ones weights) are streamed entry-by-entry on the common dyadic grid in $\operatorname{poly}(n)$ space.
   - All `thm:interval` parameters remain strictly polynomial in $n$: extra-ball contribution to $\log_2 B_*$ is $O(GJ\sqrt{n}) = o(n)$; $P_f = O(n + \sqrt{\log n}\cdot J\sqrt{n}) = O(n)$ for $J = O(\sqrt{\log n})$; precision $M = O(n\sqrt{\log n})$; short-box depth $k = O(\log\log n)$; unrestricted Gaussian rank $O(\sqrt{n})$; and single-frequency workspace + outer accumulator fit in $S = 2^{O(\sqrt{n})}$.
3. **Filtered Newton `(3)` at one scalar node (§4 — verified line-by-line!):**
   - *Exactness of $\mathcal{F}_{i, k}$:* Since $\operatorname{ord}_T \delta_r \ge s_r$, every discarded monomial in $P_0(TZ, Y_0 + \sum_{r<i} Z^{s_r} \delta_r(T))$ has $\deg_Z \ge k \implies \operatorname{ord}_T \ge k$, so $\mathcal{F}_{i, k} P_0 \equiv P_0(T, Y_i) \pmod{T^k}$.
   - *Matrix inverse update:* $I - J_i^+ B_i(2I - J_i^+ B_i) = (I - J_i^+ B_i)^2 \equiv 0 \pmod{T^{2s}}$ holds over **every** commutative ring $\mathcal{B}$ (zero division by $2$ or variable Jacobians; $J_i^+ B_i$ commutes with itself).
   - *Exact cubic $T$-degree bound (`L88–90`):* For $C_i = \max(1, \deg B_i/s_i, \max_{r<i}\deg\delta_r/s_r)$, $\deg F_i < 2s C_i \implies \deg \delta_i \le 3s C_i \implies \deg J_i^+ < 6s C_i \implies \deg B_{i+1} \le 8s C_i \implies C_{i+1} \le 4 C_i \implies C_i \le 4^i = s_i^2$, so $\deg_T Y_i, \deg_T B_i = O(s_i^3)$!
   - *Depth-2 composition (§5.1–§5.2) & exact $T, T^2$ polynomial divisibility:* Every term of $\vartheta_{e_i}$ has $\|v\|^2 \ge 1$ and every term of $\vartheta_{e_i+e_j}$ has $\|v\|^2 \ge 2$, so dividing singleton/pair equations by $T, T^2$ is exact at the polynomial level prior to substitution. In §5.2, evaluating $F_{\rm pt}(t_0 z_0, V_{\rm arg})$ invokes §5.1's completed evaluator at $T_1 = t_0 z_0$ using its ordinary cubic-degree polynomial representative (call-stack depth strictly $2$, zero nested truncation, working space $O(J\sqrt{n}\cdot G^4 \cdot S) = S$ bits).
4. **High-moment degree & single-node outside multiplier (§6):**
   - Because $H(x(T), T)$ agrees with the exact series modulo $T^{k_{\rm prec}}$ ($k_{\rm prec} > h$), $[T^0]H = \dots = [T^{h-1}]H = 0$ identically as an ordinary polynomial, so $H_0^*(t_0) = t_0^{-h} H(x(t_0), t_0)$ is an exact polynomial evaluation with unit constant term $H_0^*(0)$ (and likewise $y(T)/T$).
   - Geometric-series inversion is nested to constant depth $\le 3$ ($\vartheta_0^{-1}$, $(H_0^*)^{-1}$, $(y/T)^{-1}$), keeping ordinary $T$-degrees bounded by $P = N^{O(1)}$.
   - Step 3 evaluates all $\le 2^{s_J} \le S$ parity slots as scalars in $\mathcal{B}$ at ONE node $t_0$ ($S$ space, degree $D_1 \cdot P \le P$); Step 4 passes $O(n) \ll S$ bases to §3.
   - **Strict space verdict:** Every buffer across §§2–6 + `residue.md` + `compiler.md` fits inside **$S = 2^{O(\sqrt{n})}$** (even when $N = 2^{\lceil J\sqrt{n}\rceil} \gg S$), confirming `(1)`: $\log_2 T \le 2X_n + O(J\sqrt{n}) + s_J\log_2\delta$ in **$2^{O(\sqrt{n})}$ working bits** — achieving $2^{(2+o(1))X_n}$ time and **$2^{O(\sqrt{n})}$ space** for all $G\log_2(2G) = o(\log n)$!

---

## 3. Adversarial Audit of `rough.md` (§§1–6) + `check_rough.py` — `VERIFIED SOUND`

1. **Replay of `check_rough.py`:** Executed `python -E -B -X utf8 astra/round2/transfer/check_rough.py` $\to$ **`PASS`, `EXIT=0`** (10,062 isolated intervals, 15,300 local masks, 3,354 scalar cases, 1,912 shared-denominator lifts, 8 shared-prime splits, 254 order splits, 16 same-order log splits).
2. **Ring-level isolation & non-coprime $BW$ lift (§2):**
   - For odd $E$ with $\gcd(B, E) = 1$, $g^E \equiv h^E \equiv 1 \pmod B$ forces $(g^x h^{-1})^E \equiv 1 \pmod{\ell^a}$ on every $\ell^a \parallel B$, killing the $\ell$-group kernel $1 + \ell(\mathbb{Z}/\ell^a)$ so $g^x \equiv h \pmod\ell \iff g^x \equiv h \pmod{\ell^a}$, yielding $F(x) \equiv E \not\equiv 0 \pmod\ell$ on hits and $0 \pmod{\ell^a}$ on misses.
   - Midpoint isolation is applied **inside one fixed field $\mathbb{F}_\ell$** (where odd local order $d_\ell \mid E$ makes same-parity midpoints valid hits), never on the multi-period union.
   - Splitting $W = W_1 W_2$ via $W_1 = \gcd(W, B^{\lceil\log_2(W+1)\rceil})$ guarantees $\gcd(W_1, W_2) = \gcd(W_2, B) = 1$ without factoring $B$ or $W$; CRT lifting $g, h^{-1}$ to $1 \pmod{W_2}$ produces fixed units in $(\mathbb{Z}/(BW))^\times$ whose cleared weighted sum in $[0, BW-1]$ is exactly divisible by $W$.
3. **Short-base splitting, $\operatorname{lcm}$ combiner & Żrałek bound (§3–§4):**
   - Stripping shared prime support $E \to E_0$ preserves $c_a^{E_0} \equiv 1 \pmod{\ell_0}$ at the **smallest** prime factor $\ell_0 \mid B$ (since every prime $q \mid (\ell_0 - 1)$ satisfies $q < \ell_0 \implies q \nmid B$), guaranteeing $\ell_0 \mid \gcd(B, c_a^{E_0} - 1)$.
   - Prime-by-prime check of `(60)–(62)` ($h = \gcd(d,f)$, $D_1 = \gcd(d, (d/h)^w)$, $D_2 = f/\gcd(f, D_1^w)$): for every prime $q$ with $v_q(d)=\alpha, v_q(f)=\beta < w$, $(v_q(D_1), v_q(D_2)) = (\alpha, 0)$ if $\alpha > \beta$ and $(0, \beta)$ if $\alpha \le \beta$, giving exact $\gcd(D_1, D_2) = 1$ and $D_1 D_2 = \operatorname{lcm}(d, f)$.
   - Żrałek $B/4$ bound (`L70`): using $j = \lfloor (b_0 - 2)/(4\log_2 b_0)\rfloor$ primes $\le \lfloor b_0^4 \rfloor$ keeps every $j$-product $\le B/4$, so even opposite-sign sums stay $\le B/2 < B$ — yielding $\binom{\pi(b_0^4)}{j} = B^{3/4 - o(1)} > \sqrt{B} > D$, a contradiction for all sufficiently large composite $B$.
   - *Prime-power adversarial check ($B = \ell^k, k \ge 2$):* Even on prime powers, the Teichmüller subgroup $\mu_{\ell-1} \subset (\mathbb{Z}/\ell^k)^\times$ has size $\ell - 1 < \sqrt{B}$, so by the same $B^{3/4 - o(1)}$ bound, not all primes $a \le Y$ can simultaneously be Wieferich bases mod $\ell^k$; hence $\gcd(\ell^k, y^J - 1)$ or $\gcd(\ell^k, c_a^{E_0} - 1)$ splits off a proper power of $\ell$ (verified live on $B = 49, 121, 169$).
   - Non-coprime binary splits produce at most $O(\log M)$ tree nodes, matching `(2)` with $D_*$ working space.

---

## 4. Orthogonal Verification Summary ([audit_069_residue_stream_rough.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_069_residue_stream_rough.py), `EXIT=0`)

1. **Suite 1 (`residue.md` end-to-end):** Constructed an explicit degree-2 curve over $\mathbb{Q}$ with a target $p$-integral endpoint $W_{\rm in}$ and a genuine **$p$-adic pole endpoint $W = 1/p^2$**; constructed $u$ via `(2)` ($A = 14$), verified exact residue theorem `(3)` ($D_0 = 12$) and Hankel recovery of $\mathcal{E}$, certified $p$-integrality of $C_j = W_j/b$ via `(4)`, built the low HNF $\mathbb{Z}_{(p)}$-basis, verified exact integrality of $z_i = A_1^{2D+3}\alpha_i$ at $D = 10$ (despite a pole of order $20$ at the second endpoint!), and recovered $R(W_{\rm in}, 1) \bmod p^e$ via **streamed CRT** across $p = 2, 3, 5, 7$ (`4/4` exact matches). Additionally verified the exact char-2 necessity & sufficiency of `residue.md` §5's $\mathbb{Z}[\xi]$ subfield condition: on $W \in \{1, 1/4\}$, no $c \in \mathbb{Z}$ satisfies `(4)` ($|\mathbb{F}_2| = 2 < 1 + r v_* = 3$), while $c = \xi \in \mathbb{Z}[\xi]/(\xi^2+\xi+1)$ ($|\mathbb{F}_4| = 4 \ge 3$) makes all characteristic polynomials 2-integral.
2. **Suite 2 (`stream.md` live Filtered Newton + zero-divisors):** Verified `(2)` coefficient extraction and truncated evaluation at a zero-divisor $b = 1 - X$ in $\mathcal{B} = \mathbb{F}_{211}[X]/(X^2 - 1)$; ran 2-variable coupled **Filtered Newton `(3)`** at one scalar node $t_0$ with zero-divisor coefficients (plus formula-`(2)` Jacobian), recovering `8/8` exact series coefficients of $(Y_1(T), Y_2(T))$, and verified $C_i \le s_i^2$ and $S$-space parameter bounds.
3. **Suite 3 (`rough.md` adversarial cases):** Verified `(60)–(62)` over `500/500` random $(d, f)$ pairs, non-coprime $W = W_1 W_2$ lifting mod $BW$, full §3–§4 splitting on Carmichael numbers `561` (`step2_y2_gcd` $\to 3$), `1105` & `1729` (`smooth_root_solved`) with $D = B - 1$, prime-square Wieferich splits on `49, 121, 169` (`step1_gcd` $\to 7, 11, 13$), shared $\gcd(E, B) > 1$ splitting on $253 = 11\cdot 23$, and Żrałek $B/4$ opposite-sign distinctness (`1035/1035` distinct).
