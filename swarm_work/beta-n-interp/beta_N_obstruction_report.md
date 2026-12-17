# Direction 3 Report: Obstruction & Conservation Theorem for $\beta_N = 1$

**Owner:** `beta-n-interp`  
**Target:** Breaking $\beta_N = 1$ (the $N = D_* K = D_* Y^2$ formal-variable interpolation nodes in `lifting.tex`) to push general worst-case ECDLP below $L_q[1/2, \sqrt{12}]$.  
**Honest Verdict:** **No breakthrough ($c < \sqrt{12}$) exists within the Tate-degeneration / lattice-Gaussian-sum framework via node folding, ring batching, hybrid lifting, zero-testing, or parameter rebalancing.** Instead, we close the open gap in `analysis_and_improvements.md` §2 by formulating and proving a **Five-Pillar Obstruction & Conservation Theorem for $\beta_N = 1$**, backed by three executable verification scripts under `f:\workspace\ecdlp-research\swarm_work\beta-n-interp\`.

---

## 1. Summary of Verified Scripts

| Script | What it tests | Status |
|---|---|---|
| `test_exp_step_and_hankel.py` | Exact closed-form Hankel singular values $\sigma_k(H)$ of $\mathbf{1}_{[0,K]}(u)$ on $\{0,\dots,2K\}$, unconditional Eckart–Young $L_\infty$ lower bound $> \frac{1}{2(K+1)}$ for all $M \le K$, plus Kung/ESPRIT, real-damped, and unit-circle approximations | PASS |
| `test_actual_GS_curve.py` | Exact $C_{b,1}(S)$ degree/density/BM-rank across `tate.tex` $E_S$ (moving & fixed $x_1$) and Legendre family; full telescoping gate $G(S)$ on $E/\mathbb{F}_{2003}$ (Case 0 no-hit vs Case 1 hit); actual Tate series $t(S)$ on $E_S/\mathbb{F}_{1009}$, target functional $\phi_u$ BM-rank, and explicit tail/zero-tail kernel adversaries $Z(t)$ | PASS (1.54s) |
| `test_folding_and_ring_obstructions.py` | Gauss-sum DFT flatness of $\operatorname{Tr}(\rho^j) \bmod \ell$ over $\mathbb{F}_{\ell^L}$ ($\ell=2,3,5$); `mpmath` complex-circle packing bit-precision cliff; complete asymptotic sweep over hybrid complex, hybrid CRT, and partial base-$B$ expansions ($m=1$ and $m>1$) | PASS |

---

## 2. Main Result: Five-Pillar Obstruction Theorem for $\beta_N = 1$

Recall from `analysis_and_improvements.md` §2.1 that
$$c_{\mathrm{local}} = 2\sqrt{\lambda(\beta_N + \beta_f)\gamma_w},$$
where v1 has $\lambda = 2$, $K = D_* Y^2$, $N = D_* K^{\beta_N}$ ($\beta_N = 1$), $N_f = D_* K^{\beta_f}$ ($\beta_f = 2$), and $N_G = D_* n^{\gamma_w d}$ ($\gamma_w = 1/2$), yielding $\sqrt{12}$.

### Pillar 1 — Geometric Degree Floor ($K = \deg_S G = \Omega(Y^2)$)
In any non-isotrivial 1-parameter algebraic deformation $E_S / \mathbb{F}_q(S)$ connecting a nodal fiber $E_0$ ($j(E_0)=\infty$) to the smooth input curve $E_1 = E$ with non-torsion sections $R_j(S)$, the intersection multiplicity of $[Y]R_v(S)$ with the zero section is governed by the canonical height on the elliptic surface $\mathcal{E} \to \mathbb{P}^1_S$:
$$\deg_S(\text{cleared } C_{Y,v}(S)) = \frac{1}{2}\langle R_v, R_v \rangle\,Y^2 + O(1) = \hat{h}_{\rm Sil}(R_v)\,Y^2 + O(1) = \Omega(Y^2),$$
where $\langle R, R \rangle = 2\hat{h}_{\rm Sil}(R) > 0$ is the Shioda height pairing (twice the Silverman canonical height $\hat{h}_{\rm Sil}$) and is bounded below by an absolute positive rational constant depending only on the family degree (by Shioda's Mordell–Weil lattice theorem; on a rational elliptic surface $\chi = 1$, the global minimum positive pairing is $\langle P, P \rangle = 1/30$ attained on the $I_5 + I_3 + I_2 + 2I_1$ configuration, Oguiso–Shioda 1991, giving $\hat{h}_{\rm Sil} \ge 1/60$).
- **Numerical check (`test_actual_GS_curve.py`, Test 2A):** On $E/\mathbb{F}_{1009}$ ($y^2 = x^3 + 3x + 7$, $x_1 = 2$, $u_1 = 3 \Rightarrow \xi_1 = 253 \ne x_1$), for $b \in \{3,5,7,9,11,13\}$:
  - `tate.tex` $E_S$ with genuinely moving $x_1(S)$: $\deg_S C_{b,1}(S) = 5, 15, 30, 50, 75, 105 = \frac{5}{8}(b^2 - 1)$ ($\hat{h}_{\rm Sil} = 5/8$);
  - `tate.tex` $E_S$ with fixed $x_1(S) = x_1$: $\deg_S C_{b,1}(S) = 4, 12, 24, 40, 60, 84 = \frac{1}{2}(b^2 - 1)$ ($\hat{h}_{\rm Sil} = 1/2$);
  - Minimal Legendre family $y^2 = x(x-1)(x-S)$ with fixed $x = 5$: $\deg_S C_{b,1}(S) = 2, 6, 12, 20, 30, 42 = \frac{1}{4}(b^2 - 1)$ ($\hat{h}_{\rm Sil} = 1/4$).
  All three families are 100% dense with maximal Berlekamp–Massey rank.
- **Implication for $J_0, r_0$:** In `lifting.tex` eq. (47), $N = 1 + E_* + 3 K r_0 J_0$. Since $r_0, J_0 \le D_* = 2^{O(\sqrt n)}$ while both $K$ and $E_*$ are $\Theta(Y^2)$ (up to $D_*$), reducing $J_0$ or $r_0$ affects only $D_*$ and cannot lower $\beta_N$ below $1$.

### Pillar 2 — Linear Query & Randomized Zero-Testing Lower Bound ($M \ge \max(N - K, r_H(\phi)) = \Omega(K)$)
For a fixed branch $\epsilon$, the final output $G(1) \in \mathbb{F}_q$ is a single linear functional of the truncated series $H_{\rm can}(t) \bmod t^{K+1}$:
$$L_{\rm target}(\widehat{H}) = \sum_{u=0}^{K} \phi_u [t^u]\widehat{H}(t), \qquad \phi_u = [W_\epsilon(S)\,t(S)^u \bmod S^{K+1}]_{S=1} = [t^{K-u}]\Psi_\epsilon(t),$$
where $\Psi_\epsilon(t) = \frac{t^{K+1} W_\epsilon(S(t)) S'(t)}{(1 - S(t)) S(t)^{K+1}}$. Even when $p \nmid D_{\rm w}$ ($R = \mathbb{F}_q$), **Theorem (Node Query Lower Bound):** Any algorithm (deterministic or randomized with error $< 1/3$, adaptive or non-adaptive) that accesses $\widehat{H} \in \mathbb{F}_q[t]_{<N}$ solely via $M$ scalar node evaluations $\widehat{H}(\lambda_1), \dots, \widehat{H}(\lambda_M)$ ($\lambda_i \in \mathbb{F}_q^\times$ distinct) and decides whether $L_{\rm target}(\widehat{H}) = 0$ must satisfy
$$M \ge \max\big(N - K,\; r_H(\phi)\big),$$
where $r_H(\phi)$ is the Berlekamp–Massey linear complexity (Hankel rank) of $(\phi_0, \dots, \phi_K)$ and $\phi_K \ne 0$.

**Proof:**
1. *Tail bound ($M \le N - K - 1$):* Set $P(t) = \prod_{i=1}^M (t - \lambda_i)$ ($\deg P = M$, $P(0) = (-1)^M \prod \lambda_i \ne 0$) and $Z(t) = t^K P(t)$. Then $\deg Z = K + M < N$, $Z(\lambda_i) = 0$ for all $i$, and $L_{\rm target}(Z) = \phi_K P(0) \ne 0$. (Allowing $\lambda_i = 0$ replaces $t^K P$ by $t^{K-1} P$, weakening the threshold by at most $1$.)
2. *Zero-tail bound ($N = K + 1$, $M < r_H(\phi)$):* If $v_{\rm target} = (\phi_0, \dots, \phi_K)$ lay in the rowspan of the $M \times (K+1)$ Vandermonde matrix $V_M$, then $\phi_u = \sum_{i=1}^M c_i \lambda_i^u$ ($0 \le u \le K$) would satisfy the order-$M$ linear recurrence with characteristic polynomial $P(t)$, contradicting $M < r_H(\phi)$. Hence some shift $Z(t) = t^j P(t)$ ($0 \le j \le K - M$) satisfies $Z(\lambda_i) = 0$ for all $i$ and $L_{\rm target}(Z) \ne 0$.
3. *Randomized lower bound:* Adding $c \cdot Z(t)$ ($c \in \mathbb{F}_q$ uniform) leaves all $M$ evaluations unchanged while making $L_{\rm target}(\widehat{H} + c Z)$ uniform on $\mathbb{F}_q$; by Yao's minimax principle, no randomized zero-tester succeeds with fewer than $\max(N - K, r_H(\phi))$ queries. $\square$

- **Why Schwartz–Zippel, sparsity, and Padé/BM on $G(S)$ also fail (`test_actual_GS_curve.py`, Tests 2B & 2C):**
  - On $E/\mathbb{F}_{2003}$ ($M=5$), in **Case 0 (no hit, $G(1) = 0$)** for $v \in \{2,3,4\}$, $G(S)$ is **not** identically zero: it has $\deg G = 672$, $G(1) = 0$ with multiplicity $1$, **only $1$ root in all of $\mathbb{F}_{2003}$** (namely $S=1$), $673/673$ nonzero coefficients in $S$-basis, $672/673$ in $(S-1)$-basis, and **maximal Berlekamp–Massey rank $337/337$**. Case 1 (unique hit, $G(1) = 1254$) has identical degree $672$, density $673/673$, and BM rank $337/337$.
  - For the actual Tate series $t(S)$ on $E_S/\mathbb{F}_{1009}$ ($K = 60$), $\phi_u$ has $61/61$ nonzero entries and **maximal BM rank $r_H(\phi) = 31/31$** (even for $W(S) = 1$!). Both tail and zero-tail adversarial kernel polynomials $Z(t)$ were explicitly constructed and verified.

### Pillar 3 — White-Box Folding, Ring-Extension & Exponential-Sum Obstructions
Attempting to open up the sum $\widehat{H}(\lambda_r)$ and batch/fold the node variable $r$ or formal variable $t$ hits closed algebraic and analytic barriers:

1. **Folding $r$ inside the lattice Gaussian sum (`gaussian.tex`):**
   - *Cubic-phase barrier:* Even ignoring $U_j$, $\lambda_r^{E(z)} = \mathbf{e}(r E(z)/N)$ has degree $3$ in $(z, r)$ because $E(z) = \sum(T_l + T_{\nu+1} + \nu k)$ is quadratic in $z$. Doubling in `gaussian.tex` ($u = x+y$, $v = x-y$) requires $Q(x) - Q(y)$ to be affine in $v$ so that Poisson summation in $v$ stays Gaussian; a cubic phase yields a $u$-dependent quadratic phase in $v$, destroying Gaussianity.
   - *Nonlinear discrete-log barrier:* $U_j(\lambda_r)^{P_j(z)}$ over $\mathbb{F}_\ell$ produces phase $\frac{1}{\ell-1}\operatorname{dlog}_\rho(U_j(\lambda_r)) P_j(z)$, which is non-polynomial in $r$.
   - *Binary bit-expansion of $r$:* Representing $r$ by $\lceil \log_2 N \rceil = \Theta(X_n)$ binary lattice variables inflates $s$ by $\Theta(X_n)$, pushing $2^{O(s)} \ge N^{O(1)}$.
   - *Swapping $\sum_r$ inside ($\to$ unconditional exponential-sum lower bound for $\mathbf{1}_{[0,K]}$):* Even for the simplest constant step $f(u) = \mathbf{1}_{[0,K]}(u)$ on $\{0, \dots, 2K\}$, the $(K+1)\times(K+1)$ anti-triangular all-ones Hankel matrix $H_{i,j} = \mathbf{1}_{i+j \le K}$ has exact singular values (verified to relative error $< 10^{-11}$ in `test_exp_step_and_hankel.py`)
     $$\sigma_k(H) = \frac{1}{2\sin\left(\frac{(2k-1)\pi}{2(2K+3)}\right)} > \frac{1}{2} \qquad (1 \le k \le K+1).$$
     Any $M$-term complex exponential sum $\tilde f(u) = \sum_{r=1}^M c_r \mu_r^u$ (for **arbitrary** complex poles $\mu_r \in \mathbb{C}$ and **arbitrarily large** coefficients $c_r \in \mathbb{C}$) induces a Hankel matrix $\tilde H$ of rank $\le M$. By Eckart–Young–Mirsky and $\|H - \tilde H\|_2 \le \|H - \tilde H\|_F \le (K+1)\|f - \tilde f\|_\infty$, **every** $M \le K$ satisfies the **unconditional** lower bound
     $$\|f - \tilde f\|_\infty \ge \frac{\sigma_{M+1}(H)}{K+1} > \frac{1}{2(K+1)} \gg 2^{-P_{\rm target}}$$
     (since rounding requires error $\ll 1/(4 B_*) \ll 1/(2(K+1))$), unconditionally forcing $M \ge K + 1$. In practice, Kung/ESPRIT rank-$M$ fits still have $L_\infty$ error $0.284$ at $M = K/2$ and $0.151$ at $M = 0.8 K$; real damped exponentials also obey the Borwein–Erdélyi/Markov barrier and unit-circle exponentials require $M = \Omega(K)$.
2. **Ring extensions $R[t]/(t^L - c)$ and $\mathbb{F}_{\ell^L}$ (`test_folding_and_ring_obstructions.py`, Test 3A):**
   - *Splitting mod $\ell$:* $R[t]/(t^L - c) \bmod \ell \cong \mathbb{F}_\ell^L$ evaluates $L$ independent scalar nodes, giving $(N/L)\cdot L = N$ (exact conservation).
   - *Unreduced polynomial interpolation (`arithmetic.tex`):* Product of $W$ degree-$(L-1)$ bases has degree $(L-1)W$ in $t$, requiring $(L-1)W + 1$ scalar $t$-points per ring, giving $(N/L)((L-1)W + 1) \ge N W$.
   - *Irreducible extension $\mathbb{F}_{\ell^L}$ (Gauss-sum non-sparsity theorem):* Converting products into $\rho^{P(z)} \in \mathbb{F}_{\ell^L}^\times$ and taking the DFT of $f(j) = (\operatorname{Tr}_{\mathbb{F}_{\ell^L}/\mathbb{F}_\ell}(\rho^j) \bmod \ell)$ on $\mathbb{Z}/(\ell^L - 1)\mathbb{Z}$ gives
     $$\hat{f}(b) = \frac{1}{\ell^L - 1}\left(\sum_{c \in \mathbb{F}_\ell^\times} c\,\overline{\chi_b(c)}\right)\left(\sum_{\operatorname{Tr}(x)=1}\overline{\chi_b(x)}\right).$$
     For $\ell = 2$, **100%** of all $2^L - 2$ AC frequencies have identical modulus $2^{L/2}/(2(2^L-1))$. For odd $\ell$, for every odd $b$ (at least **50%** of all $\ell^L - 1$ frequencies), the first factor equals $+\ell B_{1,\overline{\chi_b}|_{\mathbb{F}_\ell^\times}} = -\ell L(0,\overline{\chi_b}|_{\mathbb{F}_\ell^\times}) \ne 0$ (under the standard convention $B_{1,\psi} = \frac{1}{\ell}\sum_{c=1}^{\ell-1} c\,\psi(c)$, by Dirichlet's nonvanishing theorem $L(1,\psi) \ne 0$) and the second is a Gauss-sum quotient of exact modulus $\ell^{(L-1)/2} \ne 0$. Hence Fourier inversion costs $\Omega(\ell^L) \gg L$ frequencies!
   - *Swapping CRT before $t$-evaluation:* Forces $\ell > N = D_* Y^2$, making the length-$(\ell - 1)$ DFT of $f$ cost $Y^2$ extra.
   - *$k$-way variable split ($t_i = t^{L^{i-1}}$, $L = K^{1/k}$):* Multidegree $(D_* K^{1/k}, \dots, D_* K^{1/k})$ requires $\prod_{i=1}^k (D_* K^{1/k}) = D_*^k K$ nodes.
   - *Loop-order swap (putting $\lambda_r$ innermost):* In `gaussian.tex` eq. (131), the quadratic phase matrix $C_{\lambda_r}$ enters the lattice generator $F = \begin{pmatrix}I & 0 \\ -4 C_{\lambda_r}^t & I\end{pmatrix}$, so every node changes the lattice itself and requires an independent evaluation.

### Pillar 4 — Precision–Node Conservation & Discontinuous Phase Transition in Hybrid Lifts
- **No $p$-adic Tate curve for smooth $E/\mathbb{F}_p$:** $j(t) = t^{-1} + 744 + \dots$ converges in $\mathbb{Q}_p$ iff $|t|_p < 1 \iff |j(t)|_p > 1$, which cannot reduce to a finite $j(E) \in \mathbb{F}_p$.
- **Hybrid complex-circle / small-$t_0$ packing ($K_1 = N/L$ nodes $t_r = \rho \mathbf{e}(r/K_1)$, $L = Y^\kappa$, $\kappa \in [0, 2]$):**
  - Unpacking $L$ integer coefficients of size $U_Z$ requires $\rho^{-K_1} > 2 U_Z$ and bit precision $P_{\rm bits} \ge L \log_2(2 U_Z) = \Omega(Y^\kappa)$ (verified via `mpmath` cliff in Test 3B).
  - **Discontinuous Phase Transition in `windows.tex` at $\kappa = 0^+$:**
    Even after sharpening `windows.tex` line 116 from $R = P$ ($J, P' \sim P^2$) to optimal $R = \Theta(\sqrt P)$ ($J, P' \sim P$), for **any** $\kappa > 0$ we have $P' = \Omega(Y^\kappa)$ and $\log_2 P' = \Theta(\kappa X_n) = \Theta(\sqrt{n \log n})$:
    1. Replacing `lemma:short` by recursive `theorem:windows` on $0 \le k_i < P'$ **never terminates**, because the inner call requires the same precision $P_{\rm bits}$ and thus spawns a new box of the same size $P' = \Omega(P_{\rm bits})$.
    2. Using `lemma:short` requires $\ell = \log_{5/3}(\log_2 P') \approx \frac{1}{2\log(5/3)}\log n$ shrinkage steps **independent of $\kappa > 0$**, causing a discontinuous jump in the interval exponent from **both** branching ($\Delta\gamma_{\rm branch} = \frac{\log 3}{2\log(5/3)} \approx 1.07533$) **and** the $2 d \ell = \Theta(d \log n)$ added lattice dimensions ($2^{C_G \cdot 2 d \ell} = n^{\frac{C_G \ln 2}{\ln(5/3)} d}$, giving $\Delta\gamma_{\rm dim} = \frac{C_G \ln 2}{\ln(5/3)} \ge 5.42766$ for $C_G \ge 4$):
       $$\gamma_w:\; 0.5 \;\longrightarrow\; 0.5 + \Delta\gamma_{\rm branch} \approx 1.57533 \quad\text{(branching alone)}, \qquad \gamma_w \ge 7.003 \quad\text{(with dimension growth)},$$
       on top of polynomial precision overhead $Y^{16\kappa}$ (v1 `windows.tex`) or $Y^{9\kappa}$ (sharpened $R = \sqrt P$). Thus $c(\kappa)$ jumps discontinuously from $\sqrt{12} \approx 3.464$ at $\kappa = 0$ to $\ge 6.179$ (branching alone) / $\ge 13.029$ (with dimension growth) at $\kappa = 0.01$ and $\ge 10.650$ / $\ge 22.455$ at $\kappa = 2$ (Test 3C).
    3. Even with an idealized $O(P_{\rm bits})$-time interval-Gaussian oracle (zero `windows.tex` blowup), $(N/L)\cdot \Omega(L) = \Omega(N)$ still yields exact conservation $c = \sqrt{12}$.
    4. *Sharpening of §2.5:* In the full complex lift $\widetilde{E}(\mathbb{C})$, the quadratic form $T_l + T_{\nu+1} + \nu k$ in $\mathcal{H}_b(Z, q)$ has eigenvalues $\{\frac{1}{2}, \frac{1 \pm \sqrt 5}{4}\}$ and is **indefinite** (no $k^2$ Gaussian decay!), so one cannot actually obtain $N_f = 1$ over $\mathbb{C}$ without adding $d$ extra affine intervals on $k$ (doubling $\gamma_w$ from $1/2$ to $1$ even before precision blowup).
- **Hybrid $p$-adic / CRT packing ($K_1 = N/L$ nodes, $L = Y^\kappa$ coefficients packed into one integer of $B_{\rm bits} = \Omega(L \log U_Z)$ bits):**
  - CRT requires $\Omega(Y^\kappa / X_n)$ primes of size $\ell \sim Y^\kappa$. With `arithmetic.tex`'s length-$(\ell-1)$ DFT of $f$, calls per node are $\sim Y^{2\kappa}$, giving total $N_{\rm eff} \sim Y^{2+\kappa}$ ($c = \sqrt{12 + 2\kappa} > \sqrt{12}$). Even without the $\ell - 1$ DFT, $(N/L)(L/\log L) = N/\log L$ shaves only $O(X_n) \ll D_*$ and leaves $\beta_N = 1$ unchanged.

### Pillar 5 — Global Parameter-Rebalancing Conservation ($\beta_N + \beta_f \ge 3$ for both $m = 1$ and $m > 1$)
Leaving $\delta \cdot g$ top base-$B$ levels unexpanded ($\delta \in [0, 2]$, top variable $|z_y| \le D_* Y^\delta$) is strictly suboptimal or conserved in every regime (verified over the full grid in Test 3C):
1. **Top-ball mode ($\sum z_y^2 \le V_* = D_* Y^{2\delta}$):** Low-level shell product drops to $Y^{4 - 2\delta}$, while the top-ball damped-congruence period grows to $L'_{\rm top} = D_* Y^{2\delta}$, so $N_f = Y^{4 - 2\delta} \cdot Y^{2\delta} = Y^4$ is **exactly conserved**. Meanwhile $J_0$ grows by at least $Y^\delta$, pushing $N \ge Y^{2 + \delta}$ and CRT overhead to $Y^{2\delta}$ (prime field $m = 1$, where $D_Z = 0$ but $\log_2 U_Z \sim W \log_2 M_0$ grows by $Y^\delta$) or $Y^{3\delta}$ (extension field $m > 1$, where $D_Z = (m-1)W$ also grows by $Y^\delta$). Thus $E_Y \ge 6 + 3\delta$ ($m=1$) or $6 + 4\delta$ ($m>1$), minimized uniquely at $\delta = 0$ ($c = \sqrt{12}$).
2. **Extra-interval mode (replacing top ball by $d$ affine intervals of length $Y^\delta$):** For any $\delta > 0$, $N_f$ drops to $Y^{4 - 2\delta}$ while $\gamma_w$ jumps from $1/2$ to $1$ ($2d$ intervals instead of $d$), and $N \cdot \text{CRT}$ grows by $Y^{3\delta}$ ($m=1$) or $Y^{4\delta}$ ($m>1$), giving $E_Y \ge 6 + \delta$ and $c \ge 2\sqrt{6 + \delta} \ge \sqrt{24} \approx 4.90 \gg \sqrt{12}$.
3. **Varying base $B = Y^{1/g}$ or non-uniform radices $B_0, \dots, B_{r-1}$ ($\prod B_i = Y^2$):** $\prod B_i^2 = (\prod B_i)^2 = Y^4$ is identically conserved; larger $B$ inflates $J_0 = \Theta(h B^2)$ (degrading $N$ and CRT); smaller $B$ with $g d \gg \sqrt n$ inflates $s = \Theta(gd)$ and $2^{O(s)}$.

*(Remark on outer single-tape cost $T_{\rm outer}$:)* If a non-Tate paradigm ever reduced $\beta_N \to 0$ (optimal $\alpha = \sqrt{8}$), v1's $T_{\rm outer} = Y^{10}$ ($10/\sqrt{8} = 3.536$) would become a bottleneck, but removing $N^3$ Lagrange interpolation and using Newton series iteration reduces $T_{\rm outer}$ to $K^3 = Y^6$ ($6/\sqrt{8} = 2.121 < \sqrt{8}$). Thus the obstruction is genuinely local ($\beta_N = 1$), not outer.

---

## 3. Bottom Line & What Would Be Needed to Break $\beta_N = 1$

Within the v1 architecture, **all four exponents** $(\lambda=2, \beta_N=1, \beta_f=2, \gamma_w=1/2)$ now have explicit obstruction / conservation theorems. Breaking $\beta_N = 1$ would require **leaving the formal $S$-adic Tate deformation paradigm completely** — specifically, evaluating the elliptic-net / division-polynomial sum directly at $E$ without either (a) a degree-$\Omega(Y^2)$ formal deformation $E_S$ from a nodal fiber, or (b) an $\Omega(Y^2)$-bit Archimedean lift $\widetilde{E}(\mathbb{C})$ — OR discovering a fundamentally new lattice-sum primitive that handles **degree-3 (cubic) phases** $\mathbf{e}(r E(z)/N)$ or **sublinear-in-precision** ($o(P_{\rm bits})$) interval Gaussian summation.
