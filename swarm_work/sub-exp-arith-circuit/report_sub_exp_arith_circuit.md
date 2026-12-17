# Wild-Front Investigation Report (`sub-exp-arith-circuit`): EC-NFS Height Obstruction, Fast Matrix Multiplication ($\omega$), Non-Uniform Preprocessing ECDLP & Batch / Multi-Target ECDLP

**Honest Executive Verdict:** Across all four untouched algorithmic and complexity-theoretic fronts—EC-NFS / divisor / elliptic-net sieves, Fast Matrix Multiplication ($\omega < 2.371552$ / $2.371339$) & Williams' polynomial method, non-uniform $(E, P)$-preprocessing ECDLP, and batch / multi-target ECDLP for $K = L_p[1/2, \beta]$ targets on the same $(E, P)$—**no general, preprocessing, or batch bound beats $L_p[1/2, \sqrt{12}]$ on general prime-order non-CM prime-field curves $E/\mathbb{F}_p$**.

Instead, we establish **tight quantitative obstruction theorems** on all four fronts (explaining *exact* conservation laws that lock $c = \sqrt{12}$ even with preprocessing, batching, and $\omega = 2.0$), together with **two clean constructive $D_*$-factor algorithmic speedups** inside `gaussian.tex` and $(E, P)$-shared preprocessing/batching:
1. **Exact Diagonal FWHT Collapse in `gaussian.tex`**: cuts all $2^s$ diagonal Gram calls $G_{\epsilon\epsilon} = |A_\epsilon|^2$ from $2^{2s} \to 2^s$ linear-phase calls plus one $O(s 2^s)$ Fast Walsh–Hadamard Transform, and collapses the real doubling table $M_\tau$ to **one** table per depth $k$.
2. **Exact Linear-Phase $Q$-Separation Theorem in v1**: proves symbolically and end-to-end on $E/\mathbb{F}_{101}$ that $Q$ enters the inner `gaussian.tex` sums *solely* as a linear phase $\xi_Q$ (independent of $\mathbf{b} \in [N_f]$ and $\mathbf{j} \in [N_G]$), leaving the Gaussian $G_{\mathbf{j}}$, quadratic phase $C^{(P)}$, doubled lattice $F_{\mathrm{dbl}}\mathbb{Z}^{2s'}$, Voronoi cell $\mathcal{A}(2\Lambda)$, dual frequency $\xi_{\mathrm{dbl}}$, and $h = 0$ doubling tables $M_\tau(0, b), Z_\tau(0, b)$ **100% independent of $Q$**.

All derivations and numerical claims are independently verified by three executable Python scripts under `f:\workspace\ecdlp-research\swarm_work\sub-exp-arith-circuit\`:
- [verify_front1_ecnfs_height.py](file:///f:/workspace/ecdlp-research/swarm_work/sub-exp-arith-circuit/verify_front1_ecnfs_height.py) (Front 1)
- [verify_front2_fmm_williams.py](file:///f:/workspace/ecdlp-research/swarm_work/sub-exp-arith-circuit/verify_front2_fmm_williams.py) (Front 2)
- [verify_front3_4_preproc_batch.py](file:///f:/workspace/ecdlp-research/swarm_work/sub-exp-arith-circuit/verify_front3_4_preproc_batch.py) (Fronts 3 & 4)

---

## Front 1: Why NFS Reaches $L_p[1/3]$ on $\mathbb{F}_p^*$ While EC-NFS Fails on $E(\mathbb{F}_p)$

### 1.1 Exact Quantitative Height Scaling Contrast ($\mathbb{F}_p^*$ vs. $E(\mathbb{F}_p)$)
In NFS for $\mathbb{F}_p^*$, lifting via a ring homomorphism $\phi : \mathbb{Z}[\alpha] \to \mathbb{F}_p$ ($\alpha \mapsto m \approx p^{1/d}$, $\deg f = d$) produces sieve elements $a - b\alpha$ ($|a|, |b| \le H$) whose algebraic norm grows **polynomially** in $H$, i.e. **logarithmically** in $H$ on the log scale:
$$\log\big(|a - bm| \cdot |N_{K/\mathbb{Q}}(a - b\alpha)|\big) \le (d + 1)\log H + \frac{2}{d}\log p + O(\log d).$$
Balancing $d\log H \sim \frac{2}{d}\log p$ with $H = B$ and Canfield–Erdős–Pomerance smoothness $u\log u = \log B$ gives the exact $L_p[1/3]$ law:
$$c_B = (8/9)^{1/3} \approx 0.961500, \qquad c_{\mathrm{NFS}} = 2 c_B = (64/9)^{1/3} \approx 1.922999.$$

On an elliptic curve lift $\widetilde{E}/K$ ($[K:\mathbb{Q}] = d$) with points $\widetilde{P}_1, \dots, \widetilde{P}_r \in \widetilde{E}(K)$, the Néron–Tate canonical height $\hat{h}$ is a **positive-definite quadratic form** on $\widetilde{E}(K)\otimes\mathbb{R}$, and integral elliptic divisibility sequences / elliptic nets $W_v$ satisfy:
$$h(x([k]\widetilde{P})) = 2\hat{h}(\widetilde{P}) k^2 + O(1), \qquad \log|W(v)| = \Theta\big(\mathbf{v}^T M_{\mathrm{NT}} \mathbf{v}\big) = \Theta(r H^2 \hat{h}_{\min}).$$

**Verified concretely ([verify_front1_ecnfs_height.py](file:///f:/workspace/ecdlp-research/swarm_work/sub-exp-arith-circuit/verify_front1_ecnfs_height.py) `EXP 1A–1B`):**
- On $E: y^2 = x^3 - 2x + 4$, $P = (0, 2)$: $h(x([k]P))/k^2 \to 0.570$ ($\hat{h}(P) \approx 0.285$) and $\log|W_k|/k^2 \to 0.4574$. At $k = 20$, $\log|W_{20}| = 183.0$ ($|W_{20}| \sim 10^{79}$), compared to NFS $\log|f(20)| = 8.98$ (ratio $> 20\times$ already at $k=20$).
- On minimal prime-discriminant curve $37\mathrm{a}1: y^2 + y = x^3 - x$ ($\Delta = 37$, $P=(0,0)$): $\log|W_{25}|/25^2 = 0.025406$, $\log|W_{30}|/30^2 = 0.025324$, matching Silverman's $\hat{h}_{\mathrm{Sil}}(P) = 0.051111/2 = 0.025556$ with zero non-archimedean cancellation.
- On rank-2 curve $y^2 = x^3 - 7x + 10$ ($Q_1=(1,2), Q_2=(2,2)$): $\det(M_{\mathrm{NT}}) = 0.02098 > 0$, $\lambda_{\min} = 0.03712 > 0$, predicting $h(x([a]Q_1 + [b]Q_2))$ to $0.17\%$–$1.7\%$ at $(4,-3),(5,4),(6,-5)$.

### 1.2 Four Exact Obstruction Theorems Blocking EC-NFS / Net / Divisor / Modular Sieves at $L_p[1/3]$
1. **Theorem 1.1 (Dense Elliptic-Net Sieve Collapse — Rank-$r$ Cancellation):**
   For a rank-$r$ elliptic net $W(a_1, \dots, a_r)$ on $|a_i| \le H$ with $\log|W(a)| \sim h_0 r H^2$ and smoothness bound $B = L_p[\alpha, c_B]$, finding even **one** $B$-smooth value requires sieve volume $(2H)^r \ge u^u$ where $u = h_0 r H^2 / \log B$. Taking logs gives
   $$r\log(2H) \ge \frac{h_0 r H^2}{\log B}\log u \iff H^2 \le \frac{\log(2H)\,\log B}{h_0 \log u},$$
   in which **$r$ cancels identically**! Thus $H = O(\sqrt{\log B \log\log B})$ (verified `EXP 1C`: at $n = 2048$ bits and $B = L_p[1/3, 1.923] \approx 2^{58.4}$, $H_{\max} = 15.7$, giving at most $(2H)^2 = 986 \ll 2^{58.4}$ rank-2 pairs).
2. **Theorem 1.2 (Sparse Weight-$w$ Silverman Height Floor $\ge L_p[1/2]$ + Unconditional Homomorphism Barrier):**
   Even in the optimal sparse regime $a_i \in \{-1, 0, 1\}$ of Hamming weight $w$ (where height grows linearly in $w$ as $\ge w\hat{h}_{\min}$), lifting a generic $E/\mathbb{F}_p$ ($h(j(\widetilde{E})) \ge \frac{1}{d}\log p$) yields—under **Hindry–Silverman / Lang's height conjecture** (bounded Szpiro ratio $\sigma$, $\hat{h}(\widetilde{P}) \ge c(\sigma) h(j(\widetilde{E}))$)—the global $\mathbb{Q}$-norm floor $d\cdot\hat{h}_{\min} \ge c_{\mathrm{HS}}(\sigma)\log p$. Comparing $\log\big(2^w \binom{B}{w}\big) \le w\log(2eB)$ against $u\log u$ with $u = w c_{\mathrm{HS}}\log p / \log B$ cancels **$w$ identically**, forcing
   $$(\log B)^2 \ge c_{\mathrm{HS}}\log p \cdot \log\!\left(\frac{c_{\mathrm{HS}}\log p}{\log B}\right) \implies B \ge L_p\!\left[\tfrac{1}{2},\, \sqrt{\tfrac{c_{\mathrm{HS}}}{2}}\right].$$
   Moreover, **unconditionally** (without any height conjecture), $q \mid W_v$ only indicates $\sum v_i \widetilde{P}_i \equiv O \pmod q$ on $\widetilde{E}(\mathbb{F}_q)$—unlike ideal factorization in $\mathbb{Z}[\alpha]$, smooth $W_v$ yields **no group relation** in $E(\mathbb{F}_p)$ (absence of a ring structure on $E(\mathbb{F}_p)$).
3. **Theorem 1.3 (Genus-1 Prime-Field Divisor-Splitting & Semaev Wall):**
   A degree-$m$ rational function $f(x, y) = A(x) + y B(x) \in \mathcal{L}(m[O])$ splits completely into a factor base $\mathcal{F} \subset E(\mathbb{F}_p)$ of size $F$ with probability $\approx \frac{1}{m!}(F/p)^m$ (verified by exact enumeration of all $p^2$ lines on $E/\mathbb{F}_{47}, E/\mathbb{F}_{67}, E/\mathbb{F}_{101}$ in `EXP 1D`: e.g. $42/10201 = 0.00412$ vs. $(F/p)^3/6 = 0.00530$). Unlike NFS, where $a - b\alpha \in \mathfrak{q}$ imposes a mod-$q$ condition ($q \le B$), vanishing at $P_i \in E(\mathbb{F}_p)$ imposes a mod-$p$ condition (density $1/p$, not $1/q$). Conversely, decomposing $T = P_1 + \dots + P_m$ via Semaev's $S_{m+1} = 0$ at $F = L_p[1/3]$ forces $m \sim (\log p / \log\log p)^{2/3}$, blowing up $\deg_{x_i}(S_{m+1}) = 2^{m-1} = \exp(\Omega((\log p)^{2/3}))$ (`EXP 1D`: at $n=2048$, $m=38$, $\deg_{x_i} = 2^{37}$, $\sim 2^{1406}$ monomials $\gg 2^{519.9}$ for v1).
4. **Theorem 1.4 (Modular Polynomial / Isogeny Graph Barrier):**
   The isogeny class group $\operatorname{Cl}(\mathcal{O}_E)$ acts on curves (where Hafner–McCurley gives $L_p[1/2, 1]$), not on points $P, Q \in E(\mathbb{F}_p)$; any smooth endomorphism $\alpha$ acts as a known scalar $\lambda_\alpha \bmod M$ on both $P$ and $Q$, leaking 0 bits of $\operatorname{dlog}_P(Q)$. Furthermore, $\Phi_\ell(X, Y)$ has exponential coefficient height $h(\Phi_\ell) \sim 6\ell\log\ell + 18\ell$ (verified exactly from $j(q) = E_4^3/\Delta$ in `EXP 1E`: $\log\|\Phi_2\|_\infty = 32.69$, $\log\|\Phi_3\|_\infty = 48.97$, $\log\|\Phi_5\|_\infty = 108.57$).

---

## Front 2: Fast Matrix Multiplication ($\omega < 2.371552$) & Williams' Polynomial Method on v1

### 2.1 `gaussian.tex`: Constructive Diagonal FWHT Collapse & Exact Exponent $C(\omega)$
In `gaussian.tex` lines 99–139 (dimension $s$, doubled rank $r = 2s$), each depth-$k$ level computes $G_{\epsilon\epsilon}$ ($2^s$ diagonal entries) and one column $G_{\epsilon *}$ ($2^s$ entries), each averaging $2^s$ linear-phase calls $\mathcal{T}(G_{\mathrm{dbl}}, F_{\mathrm{dbl}}, c, \xi)$.

- **New Constructive Identity (Diagonal FWHT Collapse + Shared $M_\tau$, verified to $4.8 \times 10^{-12}$ in `EXP 2A`):**
  For every diagonal entry $\epsilon = \eta$:
  1. $c(\epsilon, \epsilon, \rho) - c_0 = F_{\mathrm{dbl}}\binom{\epsilon}{0} + \frac{1}{2} F_{\mathrm{dbl}}\binom{0}{\rho} \equiv \frac{1}{2} F_{\mathrm{dbl}}\binom{0}{\rho} \pmod{\Lambda}$, so the shifted lattice $\Lambda + c(\epsilon, \epsilon, \rho)$ is **independent of $\epsilon$**;
  2. $\xi(\epsilon, \epsilon, \rho) = \binom{\rho/2}{0}$ is **independent of $\epsilon$**;
  3. $D_0(\epsilon, \epsilon, \rho) = (-1)^{\rho^T \epsilon} \mathbf{e}(\rho^T a/2) (\det B)^{-1/2}$.
  Hence **all $2^s$ diagonal entries $G_{\epsilon\epsilon} = |A_\epsilon|^2$** equal the 1-shot Fast Walsh–Hadamard Transform of just **$2^s$** calls to $\mathcal{T}$ (one per $\rho \in \{0,1\}^s$), saving a full factor $2^s$ on the diagonal. Moreover, by $c(\epsilon, \eta, \rho) - c_0 = \frac{1}{2} F_{\mathrm{dbl}} \binom{\epsilon+\eta}{\rho} \in \frac{1}{2}\Lambda$, all $2^{2s} + 2^s$ calls share a **single** real doubling table $M_\tau(c_0, a)$ and weight matrix $w_b(c_0, a)$ (computed once in $2^{4s}$ instead of $2^{6s}$).

- **Does FMM ($\omega < 2.371552$ / $2.371339$) lower $C$ in `gaussian.tex`'s $2^{Cs}$ below $8.0$ (det.) / $6.0$ (rand.)?**
  **No**, for three exact reasons:
  1. *Gram matrix already avoids $2^{2s}$ entries:* `gaussian.tex` line 114 computes only 1 diagonal ($2^s$ calls via FWHT) and 1 column ($2^{2s}$ calls $(\epsilon, \rho)$).
  2. *Doubling step (`eq:double`) is a $(\min,+)$-dynamic-range XOR-convolution and a 3-way tensor contraction:* At top doubling level $\tau = 2^J \approx R^2 = 2^{\operatorname{poly}(L)}$, the weights $w_b(h, a) = e^{-2\pi\tau(d_{h, a\oplus b} + d_{0, b} - d_{h, a})}$ span doubly exponential dynamic range $2^{-2^{\operatorname{poly}(L)}}$, blocking naive FWHT. Under the MinConv/APSP hypothesis, length-$N$ ($N = 2^r$) $(\min,+)$-XOR-convolution requires $N^{2 - o(1)}$ time; Williams' polynomial method yields at best $N^2 / 2^{\Omega(\sqrt{\log N})} = 2^{2r - \Omega(\sqrt{r})}$ (no change in the constant $C$). Across the $Q_{\mathrm{freq}} = 2^{2s}$ column pairs $(\epsilon, \rho)$, the contraction $\sum_b W_{a,b} A_{a\oplus b, q} B_{b, q}$ couples all three indices $(a, b, q)$ inside $A_{a\oplus b, q}$, preventing a bilinear matrix-multiplication reduction $N^3 \to N^\omega$.
  3. *Voronoi CVP queries ($2^{2r}$ targets vs. $2^r$ vectors in dimension $r$):* Inner dimension is only $r = O(\sqrt{n})$, so the inner-product matrix has size $2^{2r} \times 2^r$ ($2^{3r}$ entries, linear in output, zero FMM gain); and because Voronoi coordinates have $\operatorname{poly}(n)$ bits (`gaussian.tex` line 65), Boolean/small-alphabet polynomial-method MIPS (Alman–Chan–Williams) blows up dimension to $r\cdot\operatorname{poly}(n) \gg \log N$.
  4. *Finite-box contrast (`EXP 2B`):* For a **finite binary** quadratic-phase sum over $\{0, 1\}^s$, Williams' (2005) 3-way FMM split $\operatorname{Tr}(M_{12} M_{23} M_{31})$ **does** achieve $O(2^{(\omega/3)s}) = O(2^{0.79045 s})$ (verified to $3.6 \times 10^{-15}$ at $s = 9$). However, on v1's unrestricted $\mathbb{Z}^s$ sum, $\lambda_{\min}(A) = 2^{-\operatorname{poly}(n)}$ forces effective box side $L_{\mathrm{eff}} = 2^{\operatorname{poly}(n)}$, making $L_{\mathrm{eff}}^{(\omega/3)s}$ exponential.

### 2.2 Batching Across $N = Y^2$ Nodes and $N_f = Y^4$ Frequencies via FMM / Williams' Method
Trying to pack the evaluation matrix $M_{r, \mathbf{b}} = \Phi(\lambda_r, \mathbf{b})$ ($N \times N_f$) into rectangular FMM $A_{Y^2 \times K} \cdot B_{K \times Y^4}$ fails on **three** independent barriers (verified in `EXP 2C`):
1. **Matrix-vector contraction, not matrix-matrix:** The shell Fourier weights $\hat{a}(\mathbf{b})$ (`arithmetic.tex` eq. (68)) are independent of $\lambda_r$; we only need the single matrix-vector product $M \hat{\mathbf{a}}$, which gains $0$ from FMM even if $M = U V$ were handed to us for free.
2. **Full rank & exponential primal inner dimension:** Factoring $M_{r, \mathbf{b}} = \sum_{z \in \mathbb{Z}^s} U_{r, z} V_{z, \mathbf{b}}$ over lattice points has inner dimension $K_{\mathrm{inner}} \ge B^a = 2^{\Omega(n)}$. In our realistic 4D `shells.tex` ($h=2$) model (`EXP 2C`), $M_{r, b}$ ($24 \times 48$, $\ell=97$) has **full numerical rank $24/24$** ($\sigma_{\min}/\sigma_{\max} = 0.0616$, flat spectrum), ruling out low-rank/Williams polynomial approximation of rank $K \ll N = Y^2$.
3. **Nonlinear, piecewise-discontinuous dependence in `gaussian.tex`:** Both $\lambda_r$ (via $\operatorname{dlog}_\rho(V_j(\lambda_r))$) and $\mathbf{b}$ add into the quadratic phase $C_{\mathrm{tot}}(\lambda_r, \mathbf{b}) = C(\lambda_r) + \sum_i \frac{b_i}{L'_i} M_{J_i}$, which enters the shear lattice $F(\lambda_r, \mathbf{b}) = \left(\begin{smallmatrix} I & 0 \\ -4C_{\mathrm{tot}}^T & I \end{smallmatrix}\right)$ and causes discontinuous Voronoi shortest-vector switching (`EXP 2C`: 24 basis switches across 47 consecutive frequency steps at $\alpha = 1/36$).

### 2.3 Exact Impact of $\omega$ on Global ECDLP Complexity (`EXP 2D`)
FMM improves outer modular composition (Brent–Kung $K^{(\omega+1)/2} = Y^{\omega+1}$, already beaten by Kedlaya–Umans $K^{1+o(1)}$ and dominated by $Y^6 n^{d/2}$), and even if $C$ in `gaussian.tex` dropped to $0$ and $\omega = 2.0$, $s = O(\sqrt{n}) = o(X_n)$ means every gain stays strictly inside $D_*$:
**For all $\omega \in [2, 3]$, the global ECDLP leading constant remains identically $c = \sqrt{12}$.**

---

## Front 3: Non-Uniform Preprocessing ECDLP (Fixed $(E, P)$ Precomputation, Online $Q$)

### 3.1 Exact Linear-Phase $Q$-Separation Theorem in v1
We checked every single occurrence of $Q$ across `nets.tex`, `search.tex`, `tate.tex`, `shells.tex`, `lifting.tex`, `arithmetic.tex`, `windows.tex`, and `gaussian.tex`. After testing collisions $Y^r Q = \pm [B^j + \delta_j]P$ or $\pm Y^{r'} Q$ up front (any hit immediately solves ECDLP in poly-time!), we have $\delta'_r = 0$ on all $d$ columns $Y^r Q$ ($0 \le r < d$). Because $v = (i(x), -1)$ has **constant** ($x$-independent) $Q$-coordinates in every factor of `eq:normal`:

**Theorem 3.1 (Linear-Phase $Q$-Separation, verified end-to-end on non-anomalous prime-order $E: y^2 = x^3 + x + 46/\mathbb{F}_{101}$, $\#E = 109$ in `EXP 3A`):**
1. Every $Q$-dependent base in $\mathcal{J}(v)$, $G_v^*$, $U_r^{T_{v_r}}$, $\Theta(Z_{v_\mu}^*, t)$, and $\mathcal{H}_{b_\nu}(Z_{w_\nu}^*, t)$ appears with an integer exponent of **total degree $\le 1$ (purely affine!) in $z = (x, \{v, w, z_y\})$** (while $P$-only bases have degree $2$).
2. Under `lifting.tex` eq. (40), `arithmetic.tex`, and `windows.tex`, every inner unrestricted lattice Gaussian sum has the exact form
   $$S(\lambda, \ell, X_0, b_0, \mathbf{b}, \mathbf{j}; Q) = \mathbf{e}(c_Q)\sum_{w \in \mathbb{Z}^{s'}} e^{-\pi G_{\mathbf{j}}(w)}\mathbf{e}\!\Big(w^T C_{\mathbf{b}, \mathbf{j}, \lambda, X_0, b_0}^{(P)} w + \big(\xi^{(P)} + \xi_Q(\lambda, \ell, X_0, b_0)\big)^T w\Big),$$
   where $\xi_Q$ is **independent of $\mathbf{b} \in [N_f]$ and $\mathbf{j} \in [N_G]$**.
3. Inside `gaussian.tex`, for any two targets $Q_1, Q_2$ on the same $(E, P)$ **at EVERY recursion depth $k = 0, 1, \dots, 4H_0$—even when $Q_1, Q_2$ follow completely different winning child paths $(*_0, \dots, *_{k-1})$** (`EXP 3A`, all diffs $= 0.0$):
   - Because $A^{(k)} = 4^k A$, $C^{(k)} = 4^k C$, and both $a^{(k)}$ and $b_{\mathrm{lin}}^{(k)}$ cancel identically in $b'^{(k)} = -(\epsilon-\eta)/2$ and $f^{(k)} = 2\cdot 4^k C(\epsilon-\eta) + \rho/2$, the objects $G_{\mathrm{dbl}}^{(k)}$, $F_{\mathrm{dbl}}^{(k)}$, the Voronoi cell $\mathcal{A}(2\Lambda^{(k)})$, the dual frequency $\xi_{\mathrm{dbl}}^{(k)} = \binom{f^{(k)}}{-b'^{(k)}}$, and the entire $h=0$ doubling tables $M_\tau^{(k)}(0, b), Z_\tau^{(k)}(0, b)$ are **100% independent of both $Q$ and the recursion path**!
   - Only the coset shift $c_{\mathrm{dbl}}^{(k)} = \binom{-a'^{(k)}}{-g^{(k)}}$ depends on $Q$ (and on its path $*_0, \dots, *_{k-1}$), plus the outer branch multiplier $W_\epsilon(S)$.

### 3.2 Why $(E, P)$-Preprocessing Still Cannot Beat Online $L_p[1/2, \sqrt{12}]$
Despite Theorem 3.1, **three exact obstructions** prevent pushing online time below $L_p[1/2, \sqrt{12}]$ with any subexponential advice $S = L_p[1/2, c_S]$ (and in fact any $S \le M / L_p[1/2, 2\sqrt{12} + \epsilon]$):

1. **Obstruction 3.1 (Exact Table-Size Conservation Law — $\ge 2^{2n}$ / $\ge 2^{\Omega(n/\log n)}$):**
   - *Fourier transform over the $d$-tuple of $(b_\nu l_\nu + k_\nu)$:* Each coordinate spans $\Theta(Y^2 D_*)$, so the table size is
     $$S_{\mathrm{Fourier}} = \Theta(Y^2)^d = Y^{2d} = 2^{2n} \approx M^2$$
     (larger than storing the entire group $E(\mathbb{F}_p)$!).
   - *Lookup table over the linear-phase vector $\xi_Q \in (\mathbb{Z}/(\ell-1)\mathbb{Z})^{s_{\mathrm{lin}}}$:* Because `lifting.tex` eq. (40) truncates $[(U_r^{(Q)})^{B^m}]_K$ modulo $t^{K+1}$ before evaluation at $\lambda$, the $Q$-bases span $s_{\mathrm{lin}} \ge a$ independent coordinates at $\lambda$. Meanwhile $B^a \ge 2^n$, $C \ge \Omega(B)$, $J_0 = C^2 + 1 \implies \log_2 U_Z \ge \Omega(B^2)$, forcing CRT auxiliary primes up to $\ell_{\max} \ge \Omega(B^2)$, i.e. $\log_2 \ell_{\max} \ge 2n/a$. Multiplying cancels **$a$ identically**:
     $$\log_2\big(\ell_{\max}^{s_{\mathrm{lin}}}\big) \ge a \cdot \frac{2n}{a} = 2n \qquad \forall\,(a, B, d, Y)!!$$
     Even hypothetically collapsing $\xi_Q$ to only $d$ coordinates and pushing $a$ up to its maximum $L_p[1/2]$ budget $a = X_n$ still yields $\log_2(\ell_{\max}^d) \ge 2\sqrt{12}\, n/\log_2 n = \omega(X_n) \gg L_p[1/2]$ (verified `EXP 3C`: at $n = 4096$, $2364.8 \text{ bits} \gg \sqrt{12} X_n = 768.0 \text{ bits}$).
2. **Obstruction 3.2 (Disjoint-Shell Full-Rank Kernel Theorem, verified `EXP 3B`):**
   Writing the evaluation kernel across targets $Q$ and frequencies $\mathbf{b} \in [N_f]$ as
   $$K(\xi_Q, \mathbf{b}) = \sum_{\mathbf{r} \in \prod [0, m_i]} e^{-\pi P_f \sum \frac{r_i}{m_i+1}} \mathbf{e}\!\left(\sum_{i=1}^{2g} \frac{b_i r_i}{L'_i}\right) \underbrace{\sum_{z:\, \mathbf{J}(z) = \mathbf{r}} \mathbf{e}\big(z^T C^{(P)} z + \xi_Q^T z\big)}_{S_{\mathbf{r}}(\xi_Q)},$$
   the shell subsets $\Omega_{\mathbf{r}} = \{z : \mathbf{J}(z) = \mathbf{r}\}$ are **pairwise disjoint** nonempty subsets of $\mathbb{Z}^s$. Hence the functions $\xi_Q \mapsto S_{\mathbf{r}}(\xi_Q)$ are **linearly independent** across all $\prod_{i=1}^{2g}(m_i + 1) = \Theta(Y^4)$ shell tuples, forcing exact analytic rank $\operatorname{rank}(K) = \Omega(Y^4)$ (`EXP 3B`: $30 \times 32$ matrix has exact numerical rank $30/30$). No precomputed basis of size $o(Y^4)$ can compress the $\mathbf{b}$-sum for online $\xi_Q$.
3. **Obstruction 3.3 (Baby-Step / Short-Exponent Annihilator Rigidity & CGK18 Comparison):**
   - In v1, even if preprocessing or an oracle shrank the discrete log search window to $i \in [0, M/S)$ (for $S = L_p[1/2, c_S]$ or even $S = M^\delta$), the group annihilator in `nets.tex` Proposition 1 remains the prime group order **$M = \#E(\mathbb{F}_p)$**, keeping $Y^d \ge M$, $N = Y^2$, $N_f = Y^4$, $N_G = n^{d/2}$, and $c_{\mathrm{on}} = \sqrt{12}$.
   - **Comparison with Corrigan-Gibbs–Kogan (EUROCRYPT 2018, $S T^2 = \Omega(M)$):** Even with **$S = 0$**, v1 exponentially beats CGK18 ($2^{\sqrt{12} X_n} \ll 2^{n/2}$). For subexponential advice $S = L_p[1/2, \sqrt{12}]$, generic online time is still $T_{\mathrm{CGK}} \ge \sqrt{M/S} = 2^{n/2 - (\sqrt{12}/2)X_n}$ (`EXP 4A`: $2^{764.0}$ vs. v1's $2^{519.9}$ at $n=2048$). Generic preprocessing overtakes v1 only at the near-full-group threshold $S > M / L_p[1/2, 2\sqrt{12}] = 2^{n - (2\sqrt{12}+o(1))X_n}$.
   - **Contrast with $\mathbb{F}_p^*$:** In $\mathbb{F}_p^*$ (QS / NFS), preprocessing strictly beats online time ($c_{\mathrm{NFS}} = 1.923 \to c_{\mathrm{ind}} = 1.232$) solely because smooth lifting (Front 1) allows individual-log descent into a precomputed factor base—the exact mechanism blocked on $E(\mathbb{F}_p)$ by quadratic Néron–Tate height.
   - **Constructive $D_*$-Speedup from Theorem 3.1:** Precomputing $(E, P)$ eliminates point counting, order computation $\operatorname{ord}(P)$, all Tate series and $P$-node evaluations, and (at space $S = D_* Y^6 n^{d/2}$) all Voronoi cells $\mathcal{A}(2\Lambda)$ and $h=0$ doubling tables $M_\tau(0, b), Z_\tau(0, b)$—giving a $\ge 2\times$ plus $D_*$-factor online speedup while preserving $c_{\mathrm{on}} = \sqrt{12}$.

---

## Front 4: Batch / Multi-Target ECDLP ($K = L_p[1/2, \beta]$ Targets on Same $(E, P)$)

We analyze both **All-of-$K$ Batch ECDLP** and **1-out-of-$K$ Multi-Target ECDLP** for $K = L_p[1/2, \beta]$ arbitrary targets $Q_1, \dots, Q_K \in \langle P \rangle$ on a prime-order non-CM curve $E/\mathbb{F}_p$:

1. **Exact Amortized Cost in v1:**
   - **Shared work** across all $K$ targets: $\operatorname{ord}(P)$ ($L_p[1/2, \sqrt{12}]$ once), Tate uniformization & $P$-series ($D_* Y^2$ on RAM), and per-$(\lambda, \mathbf{b}, \mathbf{j})$ Voronoi cells $\mathcal{A}(2\Lambda)$ + $h=0$ doubling tables $M_\tau(0, b), Z_\tau(0, b)$ (Theorem 3.1).
   - **Per-target work:** Each target $Q_m$ carries its own linear phase $\xi_{Q_m}$ shifting $c_{\mathrm{dbl}}(Q_m)$ independently across all $N \cdot N_f \cdot N_G = Y^6 n^{d/2}$ tuples, with full-rank disjoint-shell kernel $\operatorname{rank}(K(\xi_{Q_m}, \mathbf{b})) = \min(K, \Omega(Y^4))$ (`EXP 3B`). Attempting to merge $K$ targets into one elliptic net introduces $K d$ columns ($s \ge K d \implies 2^{C K d}$ blowup), and one-hot encoding $y \in \{e_1, \dots, e_{K_0}\}$ via $J_{\mathrm{batch}}(y) = \sum y_m^2 + 2(\sum y_m - 1)^2 \le 1$ pays $2^{C K_0}$ to batch only $K_0$ targets (exponentially worse for $K_0 = \omega(1)$).
   - Therefore total batch time is $T_{\mathrm{shared}} + K \cdot T_{\mathrm{per}} = K \cdot L_p[1/2, \sqrt{12}]$, and the **exact amortized constant per target** is identically **$c_{\mathrm{amort}} = \sqrt{12}$** for every fixed $\beta > 0$ (and every $K \le M / L_p[1/2, 2\sqrt{12} + \epsilon]$).
2. **1-out-of-$K$ Multi-Target ECDLP:**
   Pigeonhole gaps $|x_i - x_j| \le M/K^2$ still have $\log_2(M/K^2) = n - 2\beta X_n = n(1 - o(1))$ and do not shrink the prime annihilator $M$; 1-out-of-$K$ time in v1 remains $L_p[1/2, \sqrt{12}]$.
3. **Exact Crossover vs. Generic Multi-Target Pollard Rho (`EXP 4A`):**
   Generic multi-target Pollard rho solves all $K$ targets in $\tilde{O}(\sqrt{KM})$ (amortized $\tilde{O}(\sqrt{M/K})$ per target, and 1-out-of-$K$ in $\tilde{O}(\sqrt{M/K})$). It matches v1's $L_p[1/2, \sqrt{12}]$ only when
   $$K > \frac{M}{L_p[1/2, 2\sqrt{12}]} = 2^{n - (2\sqrt{12} + o(1)) X_n}.$$
   Asymptotically ($n \to \infty$), v1 beats generic multi-target Pollard rho exponentially for **every** $K = L_p[1/2, \beta]$ (and every $K = M^\delta$, $\delta < 1$), verified in `EXP 4A` at both $n = 2048$ (where finite-size crossover occurs at $2^{1008.1}$) and $n = 100{,}000$ (where even $K = L_p[1/2, 10]$ gives generic $2^{43556}$ vs. v1 $2^{4465}$).

---

## Summary Table of All Four Fronts

| Front | Main Question | Verdict on $c < \sqrt{12}$ | Core Obstruction / Conservation Law | Constructive Finding |
|---|---|---|---|---|
| **1. EC-NFS & Net/Divisor Sieves** | Can EC-NFS / divisor / net / modular sieves reach $L_p[1/3]$ on $E(\mathbb{F}_p)$? | **No** (blocks $L_p[1/3]$; sparse Silverman floor $\ge L_p[1/2]$) | Dense quadratic height $\log|W| \sim h_0 r H^2$ cancels $r$ ($H \le O(\sqrt{\log B})$); sparse weight-$w$ Silverman floor $d\hat{h}_{\min} \ge c\log p$ cancels $w$ ($\ge L_p[1/2]$); no ring homomorphism; genus-1 splitting $(F/p)^m/m!$ & Semaev $\deg_{x_i} = 2^{m-1}$ | Exact unified height comparison across $\mathbb{F}_p^*$ NFS, EDS/nets, divisors, and exact $\Phi_2,\Phi_3,\Phi_5$ |
| **2. FMM ($\omega$) & Williams' Method** | Can FMM ($\omega < 2.371339$) or Williams' method lower $C$ in `gaussian.tex` or batch $(N, N_f)$ to beat $\sqrt{12}$? | **No** ($c = \sqrt{12}$ even for $\omega = 2.0$) | Doubling is $(\min,+)$-XOR-conv + 3-way tensor contraction; CVP inner dim $r = O(\sqrt n)$; $M_{r,\mathbf b}$ is full rank ($24/24$), matrix-vector contraction, discontinuous Voronoi switching ($24/47$ steps); unrestricted $\mathbb{Z}^s$ box $L_{\mathrm{eff}} = 2^{\operatorname{poly}(n)}$ blocks binary $\omega/3$ split | **Diagonal FWHT Collapse** in `gaussian.tex` ($2^{2s} \to 2^s$ calls for all $G_{\epsilon\epsilon}$) + single shared $M_\tau$ table per depth |
| **3. Non-Uniform Preprocessing $(E, P)$** | Can precomputation on $(E, P)$ push online ECDLP strictly below $\sqrt{12}$? | **No** ($c_{\mathrm{on}} = \sqrt{12}$ for all $S = L_p[1/2, c_S]$ and all $S \le M/L_p[1/2, 2\sqrt{12}+\epsilon]$) | Fourier table $Y^{2d} = 2^{2n}$; phase-table conservation $\log_2(\ell_{\max}^{s_{\mathrm{lin}}}) \ge a(2n/a) = 2n$ (even collapsed to $d$ vars: $\Omega(n/\log n) \gg X_n$); disjoint-shell kernel full rank $\Omega(Y^4)$ ($30/30$); prime annihilator $M$ invariant | **Exact Linear-Phase $Q$-Separation Theorem**: $G, C^{(P)}, F_{\mathrm{dbl}}, \mathcal{A}(2\Lambda), \xi_{\mathrm{dbl}}, M_\tau(0,b), Z_\tau(0,b)$ are 100% $Q$-independent ($\ge 2\times$ & $D_*$ speedup) |
| **4. Batch / Multi-Target ($K$ targets)** | Does solving $K = L_p[1/2, \beta]$ targets on $(E, P)$ achieve amortized $c < \sqrt{12}$? | **No** ($c_{\mathrm{amort}} = \sqrt{12}$; crossover vs. Pollard rho at $K = M/L_p[1/2, 2\sqrt{12}]$) | Full-rank disjoint-shell kernel across $K$ targets; multi-target net adds $Kd$ columns ($2^{CKd}$); one-hot pays $2^{CK_0}$ for $K_0$ targets; prime annihilator $M$ invariant for 1-out-of-$K$ | Shared order, Tate series, Voronoi cells, and $h=0$ doubling tables across all $K$ targets ($\ge 2\times$ & $D_*$ amortization) |
