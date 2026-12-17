# Direction 6 Round-2 Report (`new-paradigms`): General Extension Fields $\mathbb{F}_{p^m}$, Higher-Degree Phase Lattice Sums & Non-Tate Prime-Field Paradigms

**Honest Verdict:**
- **No general breakthrough on arbitrary prime-field curves $E/\mathbb{F}_p$ OR arbitrary non-subfield extension-field curves $E/\mathbb{F}_{p^m}$ ($j(E) \notin \mathbb{F}_r$):** Every outside-v1 moonshot hits a sharp algebraic, birational, or complexity-theoretic obstruction.
- **One new constructive deterministic $c < \sqrt{12}$ extension (complementing `analysis_and_improvements.md` §5):** For **large-$r$ subfield-$j$ curves** ($j(E) \in \mathbb{F}_r$, $q = r^{m'}$, $m' \ge 2$, even when $r \gg D_*$ so §5 does not apply!), a deterministic **root-free twisted Frobenius endomorphism** $\phi_r \in \operatorname{End}_{\mathbb{F}_q}(E)$ (valid in **all** characteristics $p > 3, p = 3, p = 2$) splits $E(\mathbb{F}_q)$ via $\Phi_k(\phi_r)$ into subgroups of order $\le (1+o(1)) q^{\theta(m',\chi)}$, achieving deterministic worst-case time $L_q[1/2, \sqrt{12\theta(m',\chi)}] < \sqrt{12}$ whenever $\chi = +1$ or $m'$ is not a power of $2$.

Verification scripts (all passing, pure Python 3 stdlib, $< 2\text{ s}$):
- [round2_extension_fields.py](file:///f:/workspace/ecdlp-research/swarm_work/new-paradigms/round2_extension_fields.py)
- [round2_cubic_phases_and_non_tate.py](file:///f:/workspace/ecdlp-research/swarm_work/new-paradigms/round2_cubic_phases_and_non_tate.py)

---

## 1. Arbitrary Extension Fields $\mathbb{F}_{p^m}$ ($m \ge 2$) with $j(E) \notin \mathbb{F}_r$

Let $E/\mathbb{F}_{p^m}$ ($q = p^m, m \ge 2$) be a general elliptic curve whose $j$-invariant lies in **no proper subfield** $\mathbb{F}_r \subsetneq \mathbb{F}_{p^m}$. Let $E^{(k)} = \pi_p^k(E)$ and $\mathcal{P}^{(k)} = \pi_p^k(\mathcal{P})$ ($0 \le k < m$) be its $m$ Galois conjugates.

### 1.1 Exact Galois-Conjugate Elliptic Net Identity & Ordinate Branch Independence
Because Stange's elliptic net $W_v(\mathcal{P}; E)$ is a rational function over $\mathbb{Z}$ (`nets.tex` eq. 40),
$$\big(W_v(\mathcal{P}; E)\big)^{p^k} = W_v\big(\mathcal{P}^{(k)};\, E^{(k)}\big), \qquad 1 - W_v(\mathcal{P}; E)^{q-1} = 1 - \prod_{j=0}^{d-1} W_v\big(\mathcal{P}^{(k_j)};\, E^{(k_j)}\big)^{p^{\Delta_j}-1}$$
(verified on non-subfield curves over $\mathbb{F}_{11^2}, \mathbb{F}_{5^3}, \mathbb{F}_{2^6}$ in `TEST 1A`).
However, coupling $E_S^{(k)} = \pi_p^k(E_S)$ faces a sharp branch-vs-degree dichotomy:
- **Fixing $S$ ($\sigma(S)=S$):** Each $E_S^{(k)}$ has $\deg_S = O(1)$, **but** the discriminant polynomials $E_i^{(k)}(S) = \pi_p^k(E_i)(S)$ (degree 4 in `tate.tex` eq. 14) are squarefree and pairwise coprime over $\mathbb{F}_q[S]$ when $j(E)$ generates $\mathbb{F}_{p^m}$ (verified in `TEST 1B`). By Kummer theory (odd $p$; Artin–Schreier poles in char 2), $\sqrt{E_i^{(0)}(S)}, \dots, \sqrt{E_i^{(m-1)}(S)}$ generate a degree-$2^m$ extension per point, forcing **$2^{ma}$ ordinate branches**.
- **Applying $\pi_p^k$ to $S$ as well ($S \mapsto S^{p^k}$):** Eliminates extra branches ($Z_i^{(k)}(S^{p^k}) = Z_i^{(0)}(S)^{p^k}$), **but** inflates $\deg_S$ by $p^k$.

### 1.2 Exact Phase Diagram by $m$ for General $j(E) \notin \mathbb{F}_r$
1. **Small $m$ ($2 \le m \ll \sqrt{n/\log n}$, e.g. $q = p^2, p^3$):**
   Here $2^{ma} = D_*$ is harmless, **but** each Frobenius step $\pi_p : E^{(k)} \to E^{(k+1)}$ has prime degree $p = q^{1/m} = 2^{n/m} \gg L_q[1/2]$ (indecomposable!). Neither $W_v^{p-1}$ nor $\pi_p$ has $L_q[1/2]$ $S$-degree. Moreover, because $j(E) \notin \mathbb{F}_{p^{m'}}$, $\pi_p \notin \operatorname{End}(E)$, $\#E(\mathbb{F}_{p^m})$ can be **prime** (no subgroup split; verified `#E = 131` on non-subfield $E/\mathbb{F}_{11^2}$ in `TEST 1C`), and $|D_0| = \Theta(q)$ (no low-degree non-integer endomorphism; for $q = p^2$, Gauss genus theory shows the order-2 ideal $\mathfrak{p} \in \operatorname{Cl}(\mathcal{O})[2]$ satisfies $(\pi_{p^2} \pm p) = \mathfrak{p}\mathfrak{a}_\pm$ with $N(\mathfrak{a}_\pm) = 2p \pm t_2 = \Theta(\sqrt{q})$ generically).
2. **Large $m$ ($m \ge \Omega(\sqrt{n/\log n})$, e.g. $\mathbb{F}_{2^n}$, medium-char $\mathbb{F}_{p^m}$ with $p \le L_q[1/2]$):**
   Grouping $\Delta$ steps gives $Y = p^\Delta = L_q[1/2]$ with $\Theta(Z,t)^Y / \Theta(Z,t) = \Theta(Z^Y, t^Y)/\Theta(Z,t)$ ($\lambda = 1$ per factor), **but** the $d = m/\Delta$ curves $E^{(j\Delta)}$ are distinct. Partitioning the $m$-cycle into $k_{\mathrm{blk}}$ blocks ($S \mapsto S^{p^u}$ inside blocks $\implies K \ge 2^{n/k_{\mathrm{blk}}}$; independent across blocks $\implies 2^{a(k_{\mathrm{blk}}-1)}$ relative-sign branches, even with $W_{2u}^{\mathrm{sym}}$) hits an **unconditional $L_q[2/3]$ wall**:
   $$\min_{a, k_{\mathrm{blk}}} \max\!\left(\frac{n}{a},\; a(k_{\mathrm{blk}}-1),\; \frac{n}{k_{\mathrm{blk}}}\right) = \Theta(n^{2/3}) \gg X_n$$
   (and forcing $B, K \le L_q[1/2]$ forces $a k_{\mathrm{blk}} = \Omega(n/\log n)$; verified numerically in `TEST 1C`).
3. **Weil Restriction $A = \operatorname{Res}_{\mathbb{F}_{p^m}/\mathbb{F}_p}(E)$ & Diem Index Calculus:**
   Over $\mathbb{F}_p$, $\pi_p \in \operatorname{End}_{\mathbb{F}_p}(A)$ has polarization degree $p = q^{1/m}$ (exponential for small $m$), and $A_{\overline{\mathbb{F}}_p} \cong \prod_{k=0}^{m-1} E^{(k)}$ restores $2^{ma}$ branches for large $m$. Classical Gaudry/Diem index calculus gives $\tilde O(q^{\frac{2}{m}(1-1/m)})$ for fixed $m$ (exponential) and Diem (2013, Thm 2) achieves $L_q[2/3]$ / $L_q[3/4]$ expected time (not $L_q[1/2]$; only heuristic Semaev 2015 reaches $L_{2^b}[1/2]$ under the unproven first-fall-degree assumption).

### 1.3 Constructive Extension (Large-$r$ Subfield-$j$ Curves in ALL Characteristics $p \ge 2$)
Complementing `analysis_and_improvements.md` §5 (which required $r \le D_*$ for Berlekamp twist finding and degree-$r$ Frobenius steps), let $E/\mathbb{F}_q$ ($q = r^{m'}$, $m' \ge 2$) be **any** ordinary curve with $j(E) \in \mathbb{F}_r \setminus \{0, 1728\}$ (even for **arbitrarily large $r \gg D_*$**, e.g. $q = p^2$; note $j \in \{0, 1728\}$ is already covered by §4 CM $\sqrt{6}$ when ordinary, or supersingular with embedding degree $\le 6$):
- **Deterministic root-free twisted Frobenius $\phi_r \in \operatorname{End}_{\mathbb{F}_q}(E)$ (zero root-finding, $O(n^3)$ bit time):**
  - $\mathrm{char}\; p > 3$ (short form $y^2 = x^3 + ax + b$, $v = b/a$): $\phi_r(x,y) = \big(v^{1-r} x^r,\, v^{\frac{3(1-r)}{2}} y^r\big)$, $\chi = v^{(q-1)/2} \in \{\pm 1\}$.
  - $\mathrm{char}\; p = 3$ (ordinary form $y^2 = x^3 + a_2 x^2 + a_6$, $v = a_2$): $\phi_r(x,y) = \big(v^{1-r} x^r,\, v^{\frac{3(1-r)}{2}} y^r\big)$, $\chi = v^{(q-1)/2} \in \{\pm 1\}$.
  - $\mathrm{char}\; p = 2$ (ordinary form $y^2 + xy = x^3 + a_2 x^2 + a_6$, $r = 2^{m_0}$, $\tau = \sum_{i=0}^{m_0-1} a_2^{2^i}$): $\phi_r(x,y) = (x^r,\, y^r + \tau x^r)$, $\chi = (-1)^{\operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(a_2)} \in \{\pm 1\}$.
- **Deterministic Cyclotomic Splitting & Exact Complexity:**
  1. On $E(\mathbb{F}_q)$, $\phi_r^{m'} = [\chi]$, so $F(\phi_r) = 0$ where $F(X) = X^{m'} - \chi = \prod_k \Phi_k(X)$.
  2. Run Schoof's algorithm on the explicit endomorphism $\phi_r$ ($\phi_r^2(R) + [r]R = [j]\phi_r(R)$ on $E[\ell]$ for $\prod \ell > 4\sqrt{r}$) to compute $t_1 = \operatorname{Tr}(\phi_r)$ deterministically in $\operatorname{poly}(n)$ time. Since $\phi_r^* \omega = 0$ and $\Phi_k(0) = \pm 1 \not\equiv 0 \pmod p$, every $\Phi_k(\phi_r)$ is **separable** with exact kernel order $N_k = \operatorname{Res}_X(X^2 - t_1 X + r,\, \Phi_k(X)) \le (\sqrt{r}+1)^{2\phi(k)} = (1+o(1)) q^{\phi(k)/m'}$ (verified in `TEST 1D`).
  3. Strip all prime components $\ell \mid 2 m' p$ deterministically via Pohlig–Hellman + BSGS (all $\ell \le n$ except $p$, handled by Semaev). On the remaining block $M'$, $\operatorname{Res}(\Phi_{k_1}, \Phi_{k_2}) \mid (2m')^{\phi(k_1)\phi(k_2)}$ is invertible mod $M'$, giving an exact direct sum $E(\mathbb{F}_q)[M'] = \bigoplus_k \ker(\Phi_k(\phi_r))[M']$. Run v1 on each projected pair $(P_k, Q_k)$ with exact annihilator $N_k$, and recombine via generalized CRT modulo $\operatorname{lcm}_k \ord(P_k)$ (handling non-cyclic shared primes $\ell \nmid 2m'$ cleanly).
  4. **Deterministic Worst-Case Time:** $L_q\big[1/2, \sqrt{12\,\theta(m',\chi)}\big]$, where $\theta(m', +1) = \phi(m')/m' < 1$ for **all** $m' \ge 2$ (e.g. $m'=2 \implies \sqrt{6}$, $m'=3 \implies \sqrt{8}$, $m'=6 \implies 2$), and $\theta(m', -1) = \phi(2m')/m' < 1$ iff $m'$ is **not a power of 2** (e.g. $m'=3 \implies \sqrt{8}$; for $m'=2^e, \chi=-1$, $X^{2^e}+1 = \Phi_{2^{e+1}}$ is irreducible and `#E = 257` prime at $r=17, m'=2$ confirms no split!).

---

## 2. Higher-Degree (Cubic / Quartic) Phase Lattice Sums

Consider evaluating degree-3 phase lattice Gaussian sums $\mathcal{S}_3 = \sum_{z\in\mathbb{Z}^s} e^{-\pi \|z-a\|_A^2} \ee(Q_3(z))$ to absolute error $2^{-P}$ in time $2^{O(s)} \operatorname{poly}(N, P)$ (where $N$ is the input bit length of $A, a, Q_3$).

### 2.1 Complexity-Theoretic Obstruction: NP-Hardness & Poly-Time Factoring at Fixed Dimension $s = 2$
- **Theorem (2D Cubic-Phase Hardness):** Any deterministic (resp. randomized) algorithm evaluating **2-dimensional ($s = 2$)** cubic-phase lattice Gaussian sums to error $2^{-P}$ in $\operatorname{poly}(N, P)$ time (hence any $2^{O(s)}\operatorname{poly}(N, P)$ algorithm) solves the **NP-complete** Manders–Adleman (1978, JCSS 16:168–184) `QUADRATIC CONGRUENCE` problem ($\exists x \in [0, c]$ with $x^2 \equiv a \pmod b$) in polynomial time—implying **$\mathbf{P = NP}$** (resp. **$\mathbf{NP \subseteq BPP}$**)—and **factors arbitrary $N$-bit integers in polynomial time**.
- **Proof & End-to-End Verification (`TEST 2A`):**
  We write the exact count as a 2-interval box sum with **cubic** phase $Q_3(x, t) = \frac{t(x^2 - a)}{b}$:
  $$\#\{x \in [lo, hi) : x^2 \equiv a \pmod b\} = \frac{1}{b} \sum_{x \in [lo, hi)} \sum_{t \in [0, b)} \ee\!\left(\frac{t(x^2 - a)}{b}\right).$$
  Applying `windows.tex` §7.2–7.3 ($d = 2$ with $G_0 \equiv 0$, since $|E_\sigma(u) - \mathbf{1}_{[0,L)}(u)|$ has total $\mathbb{Z}$-tail $\le (L+4)e^{-\pi A_0^2}$ and $|f_i(x_i)| \le 2^5 e^{-\pi x_i^2/4}$ guarantees absolute convergence for $\Re\epsilon > -1/8$ with mass bound $O(b^2)$) and directly enumerating $(j_1, j_2) \in [-J, J)^2$ ($O(N^4)$ pairs, avoiding `lemma:short` completely) reduces the exact count to $O(N^7)$ queries to a **2-dimensional ($s = 2$)** diagonal-Gaussian cubic-phase sum with bit length $O(N)$ and precision $P = O(N)$!
  - In `TEST 2A`, direct 784-call Fourier expansion of the 2D cubic oracle matches the spatial dyadic sum to `3.44e-08`; exact counts on $b = 15, 21$ match to `< 8e-5`; and binary search on $x^2 \equiv 1 \pmod{35}$ in $[2, 34)$ **factors $b = 35 = 5 \cdot 7$ in 5 queries** ($x^* = 6, \gcd(5, 35) = 5$).
  - (Also note: a $s = 5$ cubic-phase sum counts points on arbitrary genus-1 curves via $t_1(u - x^2)/p + t_2(xu + Ax + B - y^2)/p$, and general MQ over $\mathbb{F}_p$ embeds at degree 3.)

### 2.2 Algebraic Obstruction: Breakdown of `gaussian.tex` Doubling & Weil Metaplectic Closure
In `gaussian.tex` §A.4, substituting $x = (u+v)/2, y = (u-v)/2$ into $Q_2(x) - Q_2(y)$ cancels $v^2$ (even degree!), leaving a phase **linear** in $v$ whose Fourier transform is again a Gaussian (self-duality under the Weil / Segal–Shale–Weil metaplectic representation of $\operatorname{Sp}_{2s}(\mathbb{R})$, the maximal polynomial degree closed under Gaussian Fourier transforms). At degree 3:
1. $Q_3((u+v)/2) - Q_3((u-v)/2)$ retains a **nonzero cubic $v$-term** (e.g. $\frac{1}{4} v_t v_x^2$ for $t x^2$; verified in `TEST 2B`).
2. The Fourier transform of $e^{-\pi B v^2}\ee(\alpha v^3)$ is an **asymmetric oscillatory Airy integral** (verified `|hat_g3(+0.4)|` vs `|hat_g3(-0.4)|` differs by `0.2845`, vs `3.33e-16` symmetry for degree 2 in `TEST 2B`), destroying Gaussian self-duality and lattice closure.

---

## 3. Audit of Non-Tate-Deformation Prime-Field Paradigms

1. **$p$-adic Cohomology (Monsky–Washnitzer / Kedlaya / Harvey / Smart–Semaev–Satoh-Araki):**
   In $0 \to E_1(\mathbb{Q}_p) \to \widetilde E(\mathbb{Q}_p) \to E(\mathbb{F}_p) \to 0$, $E_1(\mathbb{Q}_p) \cong p\mathbb{Z}_p$ is pro-$p$. When $\gcd(M, p) = 1$ (non-anomalous), $M \in \mathbb{Z}_p^\times$ is a unit, so arbitrary lifts $\widetilde Q \in E_1 + \widetilde Q_0$ shift $\log_{\widetilde E}([M]\widetilde Q)/\log_{\widetilde E}([M]\widetilde P) \bmod p$ uniformly across **all $p$ residues** (verified $101/101$ residues on $E/\mathbb{F}_{101}$, $M=96$ in `TEST 2C`, leaking **0 bits** of $\mathrm{dlog}_P(Q)$); on the Serre–Tate canonical lift, Teichmüller lifts satisfy $[M]\tau(P) = O$ identically (and Coleman integrals vanish on torsion). Computing $H^1_{\mathrm{MW}}$ Frobenius takes $\Omega(p^{1/2})$ for large $p$ and sees only curve invariants ($\#E$), not $\mathrm{dlog}_P(Q)$.
2. **Algebraic-Geometry (Goppa) Codes:** Code length $M = 2^n$ is exponential; on any subexponential subset $\mathcal{S} \subset E(\mathbb{F}_p)$ of size $F = L_p[1/2, \beta]$, finding a function $f \in \mathcal{L}(k[O])$ splitting over $\mathcal{S}$ is identical to $k$-point index calculus ($R_1 + \dots + R_k = O$, Semaev $S_k = 0$), obstructed over $\mathbb{F}_p$.
3. **Additive Combinatorics / Tensor-Contraction / Polynomial Methods:** Pure group-level methods hit Shoup's $\Omega(2^{n/2})$ generic lower bound; coordinate-polynomial / tensor methods (Akshima et al., Liu–Zhang–Ren, Kaarelson) face $2^{\Theta(h)}$ degree/dimension explosion in block count $h$, stalling at $L_p[1 - o(1)] \gg L_p[1/2]$.
4. **$L$-Functions & Modular Symbols:** Determine only isogeny invariants ($\#E(\mathbb{F}_p)$), blind to points $P, Q \in E(\mathbb{F}_p)$.
5. **Uniqueness of Zhang's Mechanism:** Tate uniformization is currently the sole known classical bridge turning elliptic-curve addition (quadratic degree growth) into linear/quadratic exponentials ($U_j^{v_j}, t^{T_l}$) inside the maximal degree-2 metaplectic closure (`theorem:gaussian`).
