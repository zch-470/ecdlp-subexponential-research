# Wild Front Technical Report: Entangled Quadratic-Phase Gaussian Rank ($\chi_{\mathrm{Gauss}}$), Continuous-Variable Mana, and Tensor-Network / Matchgate Dequantization of Discrete Orthant Sums

**Owner:** `quantum-inspired-tn`  
**Mission (#77):** Investigate whether **entangled quadratic-phase Gaussian decompositions** (continuous-variable Bravyi–Gosset stabilizer rank $\chi_{\mathrm{Gauss}}$), **Wigner negativity / mana**, or **Matchgate / Holant / Treewidth / Tensor-Network dequantization** can break the $(\log L)^d$ barrier ($\gamma_w < 1/2$) in Theorem 7.1 ([windows.tex](file:///f:/workspace/ecdlp-research/hexagon-2612.02490v1-source/windows.tex)) and lower general worst-case prime-field ECDLP below $L_q[1/2, \sqrt{12}]$.  
**Verification Scripts (`f:\workspace\ecdlp-research\swarm_work\quantum-inspired-tn\`):**
- [exp1_entangled_gaussian_rank.py](file:///f:/workspace/ecdlp-research/swarm_work/quantum-inspired-tn/exp1_entangled_gaussian_rank.py)
- [exp2_deep_rank_and_bounds.py](file:///f:/workspace/ecdlp-research/swarm_work/quantum-inspired-tn/exp2_deep_rank_and_bounds.py)
- [exp3_tn_matchgate_and_bounds.py](file:///f:/workspace/ecdlp-research/swarm_work/quantum-inspired-tn/exp3_tn_matchgate_and_bounds.py)

---

## Executive Verdict

**Honest Scientific Conclusion (No `[CANDIDATE BREAKTHROUGH]` for $\gamma_w < 1/2$ in general prime-field ECDLP):**  
We found **no** entangled quadratic-phase Gaussian decomposition or tensor-network/matchgate contraction that beats $(\log L)^d$ for general ECDLP joint affine-interval Gaussian sums (`windows.tex` Theorem 7.1).

However, this investigation established **six sharp, genuinely new mathematical theorems and structural discoveries** (every identity and bound verified live in Python to $10^{-14}$–$10^{-16}$):

1. **Exact Continuous-Variable vs. Discrete Stabilizer-Rank Dichotomy (Theorem 1):** Unlike finite-dimensional qubits where Bravyi–Gosset (2016) collapses $|T\rangle^{\otimes 6}$ from product rank $64$ to stabilizer rank **$7$** (which we explicitly re-derived and verified to $1.84 \times 10^{-16}$ as 7 single calls to `gaussian.tex` on $\mathbb{Z}^6$), distinct complex Gaussians on $\mathbb{R}^d$ are **strictly linearly independent** (Artin–Laplace theorem). Thus the **exact** continuous-variable entangled Gaussian rank of ANY multi-scale tensor product $g_J^{\otimes d}$ is **strictly multiplicative ($= J^d$)** — no continuous Bravyi–Gosset collapse can exist.
2. **New Exact Matrix Determinant Inequality & Entangled Gaussian Extent Lower Bound (Theorem 2):** Proved unconditionally for ALL real positive-definite $A, D_1, D_2 \succ 0$ via a zero-loss $2d \times 2d$ Schur-complement + Fischer inequality:
   $$\det(A + D_1)\det(A + D_2) \ge \det(A)\det(D_1 + D_2)\det\!\left(I + 2\sqrt{U(I - U)}\right)$$
   (where $U = (D_1+D_2)^{-1/2} D_1 (D_1+D_2)^{-1/2}$, simplifying to $\det(A)\det(D_1^{1/2} + D_2^{1/2})^2$ for commuting/diagonal $D_1, D_2$). Combined with Ostrowski–Taussky and $R + SR^{-1}S = (A+D)^{-1}$, this yields **exact pairwise exclusivity** for arbitrary entangled quadratic-phase Gaussians $\phi \in \mathcal{G}_d$ and proves that the **entangled Gaussian extent** of the scale-balanced $J$-scale tensor state $\Phi_{J,d}$ satisfies **$\xi_{\mathrm{Gauss}}(\Phi_{J,d}; \varepsilon) \ge (1-\varepsilon)^2 (J/C(\rho)^2)^d = (\Omega(\log L))^d$** — zero sub-multiplicative exponent drop even for extent (unlike qubits where $\xi(|T\rangle^{\otimes d}) \approx 1.17^d \ll 2^d$).
3. **Exact Refutation of Both Continuous Wigner Mana AND Discrete Gross Mana as Pure-State Rank Lower Bounds (Theorem 3):** Although every single Gaussian/stabilizer state has $W \ge 0$ ($\|W\|_1 = 1$) and the smoothed indicator $E_1^{\otimes d}$ has $\|W\|_1 = (\Theta(\log L))^d$ (while sharp $\mathbf{1}_{[0, L)}$ has $\|W\|_1 = \infty$), the **cross-Wigner $L^1$-norm** of just **two** Gaussians of scales $1$ and $L$ equals $\sqrt{(L + L^{-1})/2} = \Theta(\sqrt{L})$ (verified to $2.51 \times 10^{-14}$), and equals **$\sqrt{p}$** for $|0\rangle, |+\rangle$ under the discrete Gross Wigner function on $\mathbb{Z}_p$! Thus a **rank-2** superposition already achieves Wigner negativity $\Theta(L^{d/2}) \gg (\log L)^d$, proving unconditionally that Wigner $L^1$-mana cannot lower-bound pure-state Gaussian or qudit stabilizer rank. Similarly, the exact Wiener $L^1$-norm of a single entangled quadratic-phase Gaussian is $\|\widehat{\psi}\|_1 = \prod_{k=1}^d (1 + 4\lambda_k^2)^{1/4}$ (verified to $3.55 \times 10^{-14}$), which equals $1$ for $C = 0$ (blocking all real-entangled $\ell_1$-bounded decompositions at $(\Omega(\log L))^d$) yet explodes to $\Theta(L^d)$ when $C \ne 0$.
4. **Exact Hafnian Dyadic-Wavelet Bound & The Hyperbolic Cross-Chirp Phenomenon (Theorem 4):** Pairing with $d$-dim odd-Gaussian dyadic wavelets yields the exact Wick/Hafnian formula $I(\sigma) = \det(I - i K(\sigma))^{-1/2}\operatorname{Hf}(\frac{1}{2\pi}(I - i K(\sigma))^{-1})$ ($K = 2\Sigma C \Sigma$).
   - **Proved unconditionally:** For **all** real-entangled Gaussians ($C = 0$, arbitrary non-diagonal $A \succeq 0, \mu, b$) in **every** dimension $d$, Parseval + Wiener total variation $\|\widehat{\psi}\|_{M(\mathbb{R}^d)} = 1$ yields $\mathcal{W}_d(\psi; J) \le C_{\mathrm{dyad}}^d$ ($C_{\mathrm{dyad}} \approx 0.723000 \implies \sum |c_r| \ge (\Omega(\log L))^d$); for $d = 1$ (all $a \ge 0, c, \mu, b$), $\mathcal{W}_1(\psi; J) = O(1)$; for $d = 2$ (pure $C$, $A = 0, b = 0$), $\mathcal{W}_2(\psi; J) = O(J)$; and for all $d$, disjoint hyperbolic pair-matching $e^{2\pi i 2^{-J}(x_1 x_2 + x_3 x_4 + \cdots)}$ achieves $\mathcal{W}_d(\psi; J) = \Omega(J^{\lfloor d/2 \rfloor})$.
   - **Empirically verified up to $d = 4$:** For general complex entangled $(A \succeq 0, C, \mu, b)$ in $d \ge 3$, $\sup_{\psi \in \mathcal{G}_d} \mathcal{W}_d(\psi; J) = \Theta(J^{\lfloor d/2 \rfloor})$ (implying $\sum |c_r| \ge (\Omega(\log L))^{\lceil d/2 \rceil}$), while simultaneously revealing the **Lacunary Cross-Chirp Paradox**: $2J$ chirps match all $J^2$ interior wavelet moments of $\operatorname{sign}(x_1 x_2)$ to $< 0.009$, explain why OMP selects $100\%$ cross-chirps on $\operatorname{sign}(x_1 x_2)$ in $L^2$ at low $R$, yet blow up pointwise (RMS error $\Theta(\sqrt{J})$, $L^\infty$ error stalling at $\approx 1.00$).
5. **Unconditional Toeplitz–Bidiagonal Rank Lower Bound for Pure Hyperbolic Chirps (Theorem 5):** Using $\mathbf{1}_{x_1>0, x_2>0} = \frac{1}{4}(1 + \operatorname{sign}(x_1) + \operatorname{sign}(x_2) + \operatorname{sign}(x_1 x_2))$ and $\sigma_{\min}(L_U) = (2\cos\frac{\pi}{2U+1})^{-1} > \frac{1}{2}$ (with $D L_U = I_U$), any exponential sum $\sum_{r=1}^R c_r e(\omega_r x_1 x_2)$ (completely independent of $|c_r|$!) unconditionally forces: (i) **$R \ge L^2 - 1$** if it matches $\operatorname{sign}(u)$ to error $\varepsilon < 1/L^2$ on the continuous domain $[-L^2, L^2]\setminus(-1/2, 1/2)$, and (ii) **$R \ge \lfloor L/2 \rfloor - 1 = \Omega(L)$** if it matches $\operatorname{sign}(x_1 x_2)$ to error $\varepsilon < 1/\lfloor L/2 \rfloor$ strictly on the discrete integer-product set $\{x_1 x_2 : x_1, x_2 \in [-L, L]\cap\mathbb{Z}\setminus\{0\}\}$ (both satisfied with massive margin in ECDLP since $2^{-P} = 2^{-\Omega(n)} \ll L^{-2}$).
6. **Exact 3-Way Tensor-Network / Treewidth / Matchgate Dequantization Dichotomy (Theorem 6):**
   - **Positive Dequantization:** Low-treewidth ($w = O(1)$) discrete box Gaussian sums with separable $G$ and mod-$p$ phase ($p \ll L$) contract **exactly** via MPS/transfer matrices in $O(d \cdot p^{w+1} \log L)$, completely eliminating $(\log L)^d$ (verified to $1.00 \times 10^{-16}$ against brute force, and evaluated a $10^{30}$-point $d=10, L=1000, p=13$ sum in $0.66\text{ ms}$!).
   - **Failure Mode 1 (Full-Scale Phase $c = 1/L$):** Even on a 1D chain ($w = 1$), Slepian concentration forces flat bond rank $\chi_{\mathrm{MPS}} = \Theta(L) = 2^{\Theta(\log L)}$ (`0.95*L` at $10^{-2}$, `1.00*L` at $10^{-6}$).
   - **Failure Mode 2 (ECDLP Block-Star + Dense $K_d$ Hub):** Contracting the $d$ leaves costs only $O(d p \log L)$, but the hub phase $e(x^T H x / p)$ lives on the complete graph $K_d$ (treewidth $d - 1$) with $100\%$ flat $p \times p$ unitary DFT bonds ($\sigma_{\min}/\sigma_{\max} = 1.000000$), forcing $p^{d-1} \ge n^{d-1} \gg n^{d/2}$ for MPS, while Matchgates/Pfaffians fail Valiant's Matchgate Identities (residual $2.44 \times 10^{-2} \ne 0$) and the Cai–Chen–Lu Holant `#P`-hardness dichotomy.

---

## Section 1: Formal Definition & Exact vs. Discrete Stabilizer Rank Dichotomy

Let $\mathcal{G}_d$ be the set of all $d$-dimensional **entangled quadratic-phase Gaussians** supported natively by `theorem:gaussian` ([gaussian.tex](file:///f:/workspace/ecdlp-research/hexagon-2612.02490v1-source/gaussian.tex)):
$$\psi_r(x) = \exp\!\big(-\pi (x - \mu_r)^T A_r (x - \mu_r) + 2\pi i (x^T C_r x + b_r^T x)\big), \qquad A_r = A_r^T \succeq 0,\; C_r = C_r^T \in \mathbb{R}^{d\times d},\; \mu_r, b_r \in \mathbb{R}^d.$$
*(Note: Because `windows.tex` already includes a strictly positive-definite ambient lattice weight $e^{-\pi G(z)}$, we allow **positive semidefinite** $A_r \succeq 0$, including pure quadratic chirps $A_r = 0$, as well as normalized $L^2$ states with $A_r \succ 0$.)*

For a target function $f$ on domain $\Omega \subseteq \mathbb{R}^d$ (either $[-L, L]^d$, $[-L, L]^d \cap \mathbb{Z}^d$, or $\mathbb{R}^d$) and norm $\|\cdot\| \in \{L^\infty, L^2\}$, define:
- **Exact Entangled Gaussian Rank:** $\chi_{\mathrm{Gauss}}^{\mathrm{exact}}(f) = \min\{R : f = \sum_{r=1}^R c_r \psi_r \text{ on } \Omega\}$.
- **$\varepsilon$-Approximate Entangled Gaussian Rank:** $\chi_{\mathrm{Gauss}}(f; \varepsilon) = \min\{R : \exists c_r \in \mathbb{C},\, \psi_r \in \mathcal{G}_d,\; \|f - \sum_{r=1}^R c_r \psi_r\| \le \varepsilon\}$ (checking both $\ell_1$-bounded $\|c\|_1$ and unbounded $c_r \in \mathbb{C}$).
- **Entangled Gaussian Extent (for $f \in L^2(\mathbb{R}^d)$, $\|f\|_2 = 1$):** $\xi_{\mathrm{Gauss}}(f; \varepsilon) = \inf\big\{(\sum_{r=1}^R |c_r|)^2 : \|\psi_r\|_2 = 1,\; \|f - \sum_{r=1}^R c_r \psi_r\|_2 \le \varepsilon\big\}$.

### Theorem 1 (Exact Continuous-Variable Multiplicativity vs. Discrete Bravyi–Gosset Collapse)
1. **Continuous $\mathbb{R}^d$ (No Exact Rank Drop):** Any finite family of quadratic exponentials $\{\exp(q_m(x))\}_{m=1}^M$ with pairwise distinct homogeneous-plus-linear quadratic polynomials $q_m(x) = -\pi x^T Z_m x + 2\pi w_m^T x$ ($Z_m = Z_m^T \in \mathbb{C}^{d\times d}$, $w_m \in \mathbb{C}^d$) is **linearly independent over $\mathbb{C}$** on every nonempty open subset $U \subset \mathbb{R}^d$.
   - *Proof:* Suppose $\sum_{m=1}^M c_m e^{q_m(x)} \equiv 0$ on $U$. By analytic continuation this holds on $\mathbb{C}^d$. Since $(Z_m, w_m)$ are pairwise distinct, the Zariski-open complement of finitely many proper quadrics/hyperplanes contains a vector $v \in \mathbb{C}^d$ for which the scalar pairs $(\alpha_m, \beta_m) = (-\pi v^T Z_m v, 2\pi w_m^T v)$ are pairwise distinct. Along the complex ray $x = r e^{i\theta} v$ ($r \to +\infty$), choosing $\theta \in [0, 2\pi)$ outside a finite set makes $\Re(\alpha_m e^{2i\theta})$ distinct whenever $\alpha_m \ne \alpha_{m'}$, and breaks ties on $\alpha_m = \alpha_{m'}$ via $\Re(\beta_m e^{i\theta})$. The unique dominant term decays/grows strictly faster than all others as $r \to +\infty$, forcing its coefficient $c_m = 0$; induction gives $c_1 = \cdots = c_M = 0$. $\square$
   - *Corollary:* For any 1D multi-scale Gaussian sum $g_J(x) = \sum_{j=1}^J c_j e^{-\pi z_j x^2 + 2\pi w_j x}$ with distinct $(z_j, w_j)$ and $c_j \ne 0$ (including the two-scale toy $g(x) = e^{-\pi x^2} + e^{-\pi x^2/L^2}$ and its magic-phase analogue $e^{-\pi x^2} + e^{i\pi/4} e^{-\pi x^2/L^2}$),
     $$\chi_{\mathrm{Gauss}}^{\mathrm{exact}}\big(g_J^{\otimes d}\big) = J^d \qquad \text{for every } d \ge 1.$$
2. **Discrete $\mathbb{Z}^d$ (Exact Bravyi–Gosset Embedding):** On the integer lattice $\mathbb{Z}^d$, sublattice indicators $\mathbf{1}_{x \in \Lambda + c}$ times rational quadratic phases $e(x^T C x + b^T x)$ ARE single calls to `theorem:gaussian` and factor through finite abelian quotients $(\mathbb{Z}/2\mathbb{Z})^d$, where stabilizer states are massively linearly dependent ($\prod_{k=1}^d(2^k+1) \gg 2^d$). In `exp1` Test 2, we explicitly re-derived and verified (max error **`1.837e-16`** over all 64 parity classes of $\mathbb{Z}^6$) the exact 7-term decomposition of $|T\rangle^{\otimes 6} = \sum_{x \in \mathbb{F}_2^6} e^{i\pi |x|/4} |x\rangle$ (product rank $64 \to 7$):
   $$|T\rangle^{\otimes 6} = 2(|0^6\rangle - i|1^6\rangle) + \frac{-1+i}{2}|E_0\rangle + \frac{-1-i}{2}|E_1\rangle + e^{i\pi/4}\big(|S_1\rangle + |S_2\rangle + |S_3\rangle + i|S_4\rangle\big),$$
   where $|E_1\rangle = \sum_{|x|\text{ even}} (-1)^{\sum_{i<j} x_i x_j}|x\rangle$ uses a cross-term quadratic phase and $|S_1\rangle, |S_2\rangle, |S_3\rangle, |S_4\rangle$ are 4 affine-subspace states. *(Lattice-lift precision note: on $\{0,1\}^6$, $|S_1\rangle,\dots,|S_3\rangle$ have phases $i^{x_a+x_b}$ and $|0^6\rangle - i|1^6\rangle$ has phase $(-i)^{x_1}$; lifting periodically to **all** of $\mathbb{Z}^6 / 2\mathbb{Z}^6$ replaces linear $i^x = e(x/4)$ — which has period $4$ and disagrees on $x \equiv 2,3 \bmod 4$ — with the strictly $2$-periodic diagonal quadratic phase $e(x^2/4) = i^{x \bmod 2}$, and similarly $e(-x_1^2/4)$ for $|0^6\rangle - i|1^6\rangle$, keeping every term a single `gaussian.tex` call!)*
   - *Why this does NOT break $\gamma_w$:* $\mathbf{1}_{[0, L)}(x)$ is a non-periodic threshold (most-significant-bit) indicator on $[-L, L] \cap \mathbb{Z}$, not a function of low-order residues $x \bmod q$ ($q = O(1)$).

---

## Section 2: Exact Matrix Inequality & Entangled Gaussian Extent Lower Bound

### Theorem 2 (Exact Pairwise Exclusivity & Extent Lower Bound for Multi-Scale Tensor Products)
Let $A, D_1, D_2 \in \mathbb{R}^{d\times d}$ be real symmetric positive-definite matrices, set $Z = D_1 + D_2 \succ 0$, and $U = Z^{-1/2} D_1 Z^{-1/2}$ ($0 \prec U \prec I$).

1. **Exact Determinant Inequality (Zero Constant Loss):**
   $$\det(A + D_1)\det(A + D_2) \ge \det(A)\det(D_1 + D_2)\det\!\left(I + 2\sqrt{U(I - U)}\right).$$
   In particular, whenever $D_1$ and $D_2$ commute (e.g., diagonal scale matrices),
   $$\det(A + D_1)\det(A + D_2) \ge \det(A)\det\!\left(D_1^{1/2} + D_2^{1/2}\right)^2.$$
   - *Proof:* Set $W = Z^{-1/2} A Z^{-1/2} \succ 0$ and $R = (U(I-U))^{1/2} \succ 0$ (which commutes with $U$). The $2d\times 2d$ symmetric block matrix
     $$M_+ = \begin{pmatrix} W + U & W - R \\ W - R & W + I - U \end{pmatrix} = \begin{pmatrix} I \\ I \end{pmatrix} W \begin{pmatrix} I & I \end{pmatrix} + \begin{pmatrix} U^{1/2} \\ -(I-U)^{1/2} \end{pmatrix}\begin{pmatrix} U^{1/2} & -(I-U)^{1/2} \end{pmatrix}$$
     is strictly positive definite. Under unit-determinant congruence $E = \bigl(\begin{smallmatrix} I & 0 \\ -I & I \end{smallmatrix}\bigr)$,
     $$E M_+ E^T = \begin{pmatrix} W + U & -(U + R) \\ -(U + R) & I + 2R \end{pmatrix}.$$
     Since $U$ and $R$ commute and $R^2 = U - U^2$, we have $(U+R)^2 = U(I+2R)$, so the Schur complement of the $(2,2)$ block is $(W+U) - (U+R)(I+2R)^{-1}(U+R) = W$ identically! Hence $\det(M_+) = \det(W)\det(I+2R)$. By Fischer's inequality on $M_+$, $\det(W+U)\det(W+I-U) \ge \det(M_+) = \det(W)\det(I+2R)$. Multiplying both sides by $\det(Z)^2$ and recalling $\det(Z)\det(W) = \det(A)$ proves the inequality. $\square$
   - *Verification (`exp2` Part 1):* Tested on 2,000 random ill-conditioned PD triples across $d = 2, 3, 4, 6$ (both diagonal and non-commuting $D_1, D_2$): **100% pass** (`min LHS/RHS = 1.0697` at $d=2$ up to `62.05` at $d=6$).

2. **Unconditional Overlap Bound for Arbitrary Entangled Quadratic-Phase Gaussians:**  
   For ANY normalized $\phi(x) = (\det 2A)^{1/4}\exp(-\pi(x-\mu)^T A (x-\mu) + 2\pi i (x^T C x + b^T x))$ ($\|\phi\|_2 = 1$) and any real centered Gaussian $\psi_D(x) = (\det 2D)^{1/4} e^{-\pi x^T D x}$:
   - Write $M = (A + D) + 2i C = A_0 + 2i C$ and $M^{-1} = R - i S$. Completing the square in $b$ yields $\Re((A\mu - ib)^T M^{-1}(A\mu - ib) - \mu^T A \mu) \le \mu^T A (R + S R^{-1} S) A \mu - \mu^T A \mu$. Using the exact matrix identity $R + S R^{-1} S = A_0^{-1} = (A+D)^{-1} \prec A^{-1}$, the real exponent is $\le 0$ unconditionally!
   - By Ostrowski–Taussky, $|\det(A_0 + 2i C)| = \det(A_0)\prod_k \sqrt{1 + 4\lambda_k^2} \ge \det(A_0)$.
   - Hence $|\langle \phi, \psi_D \rangle|^2 \le \frac{2^d \sqrt{\det A \det D}}{\det(A + D)}$. Multiplying for $D_1, D_2$ and applying Part 1 gives **exact pairwise exclusivity**:
     $$|\langle \phi, \psi_{D_1} \rangle| \cdot |\langle \phi, \psi_{D_2} \rangle| \le \prod_{i=1}^d \frac{2(d_{1,i} d_{2,i})^{1/4}}{\sqrt{d_{1,i}} + \sqrt{d_{2,i}}}.$$

3. **Multiplicative Entangled Gaussian Extent of $\Phi_{J, d} = g_J^{\otimes d}$:**  
   Let $g_J(x) = J^{-1/2}\sum_{j=0}^{J-1} \psi_{\rho^{-2j}}(x)$ ($\rho > 1$ scale separation, $J = \lfloor \log_\rho L \rfloor$). For every $\phi \in \mathcal{G}_d$ ($\|\phi\|_2 = 1$), letting $\mathbf{j}^* = \arg\max_{\mathbf{j}} |\langle \phi, \psi_{\mathbf{j}} \rangle|$, pairwise exclusivity gives $|\langle \phi, \psi_{\mathbf{k}} \rangle|^2 \le |\langle \phi, \psi_{\mathbf{j}^*} \rangle||\langle \phi, \psi_{\mathbf{k}} \rangle| \le \prod_{i=1}^d \operatorname{sech}(|j_i^* - k_i|\ln\rho / 2)$. Summing square roots over all $\mathbf{k} \in \{0,\dots,J-1\}^d$:
   $$\sup_{\phi \in \mathcal{G}_d, \|\phi\|_2 = 1} |\langle \phi, \Phi_{J,d} \rangle| \le \frac{C(\rho)^d}{J^{d/2}}, \qquad C(\rho) = 1 + 2\sum_{r=1}^\infty \operatorname{sech}^{1/2}\!\left(\frac{r\ln\rho}{2}\right) = 1 + O(\rho^{-1/4}).$$
   Because all pairwise overlaps $\langle \psi_{\rho^{-2j}}, \psi_{\rho^{-2k}} \rangle > 0$, we have $\|g_J\|_2 \ge 1$ and $\|\Phi_{J,d}\|_2 = \|g_J\|_2^d \ge 1$, so the unit-normalized state $\widehat\Phi_{J,d} = \Phi_{J,d} / \|\Phi_{J,d}\|_2$ satisfies the exact same fidelity bound $|\langle \phi, \widehat\Phi_{J,d} \rangle| \le C(\rho)^d / J^{d/2}$. Therefore, for ANY $\varepsilon$-approximate entangled Gaussian decomposition $\Psi = \sum_{r=1}^R c_r \phi_r$ ($\|\Psi - \widehat\Phi_{J,d}\|_2 \le \varepsilon$):
   $$\xi_{\mathrm{Gauss}}(\widehat\Phi_{J,d}; \varepsilon) = \inf \left(\sum_{r=1}^R |c_r|\right)^2 \ge (1 - \varepsilon)^2 \left(\frac{J}{C(\rho)^2}\right)^d = \big(\Omega(\log L)\big)^d$$
   (choosing any fixed $\rho$ such as $\rho = 256 \implies C(256)^2 = 3.7692 \approx 3.77 \ll J = \frac{1}{8}\log_2 L$). Unlike qubits — where magic-state stabilizer extent drops exponentially from $2^d$ to $\sec^{2d}(\pi/8) \approx 1.17^d$ — **continuous-variable multi-scale Gaussian extent has ZERO sub-multiplicative exponent reduction**.

### Numerical Verification on Scale-Balanced $\Phi_{2, 2}$ (`exp2` Part 2 — Exact Analytical $L^2$, Unbounded $|c_r|$)
Optimizing exact analytical $L^2(\mathbb{R}^2)$ inner products with unbounded complex weights $c_r$ via exact Gram linear systems confirms **zero entanglement advantage**:

| Target $\Phi_{2,2}$ | $R$ | Unentangled $L^2$ err ($\|c\|_1$, $\max|\text{ov}|$) | Entangled + Chirp $L^2$ err ($\|c\|_1$, $\max|\text{ov}|$) |
|---|---:|---|---|
| $L = 8$ ($1\text{D ov} = 0.793$) | 1 | `0.54225` (`0.840`, `0.8402`) | `0.54225` (`0.840`, `0.8402`) |
| | 2 | `0.28939` (`1.173`, `0.7810`) | `0.28939` (`1.173`, `0.7810`) |
| | 3 | `0.19771` (`1.272`, `0.7726`) | `0.19938` (`1.269`, `0.7734`) |
| $L = 32$ ($1\text{D ov} = 0.586$) | 1 | `0.76547` (`0.643`, `0.6435`) | `0.76547` (`0.643`, `0.6435`) |
| | 2 | `0.73860` (`0.780`, `0.5944`) | `0.75759` (`0.812`, `0.5774`) |
| | 3 | `0.70366` (`0.967`, `0.5981`) | `0.76383` (`0.719`, `0.6428`) |

---

## Section 3: Wigner Negativity (CV Mana), Gross Discrete Mana, and Wiener Norm Obstructions

### Theorem 3 (Why Wigner $L^1$-Mana Fails as a Pure-State Rank Lower Bound)
1. **Continuous-Variable Wigner $L^1$-Norm of $\mathbf{1}_{[0, L)}$ vs. Rank-2 Gaussians:**
   - For the sharp box $\phi_L(x) = L^{-1/2}\mathbf{1}_{[0,L)}(x)$, $W_{\phi_L}(x,p) = \frac{1}{L}\frac{\sin(4\pi p \min(x, L-x))}{\pi p}\mathbf{1}_{x\in(0,L)}$, so **$\|W_{\phi_L}\|_{L^1(\mathbb{R}^2)} = \infty$**. Smoothing the edges to width $\sigma = 1$ truncates $|p| \lesssim 1$, yielding $\|W_{E_1^{\otimes d}}\|_1 = (\Theta(\log L))^d$.
   - **However**, for two normalized Gaussians $\psi_{a_1}(x) = (2a_1)^{1/4} e^{-\pi a_1 x^2}$ and $\psi_{a_2}(x) = (2a_2)^{1/4} e^{-\pi a_2 x^2}$, completing the square in the cross-Wigner integral gives the **exact closed form** (verified to **`2.509e-14`** in `exp1` Test 4A):
     $$W(\psi_{a_1}, \psi_{a_2})(x, p) = (4a_1 a_2)^{1/4}\sqrt{\frac{2}{\bar a}}\exp\!\left(-\pi\frac{2a_1 a_2}{\bar a}x^2 - \pi\frac{2}{\bar a}p^2 + 2\pi i\frac{a_1 - a_2}{\bar a} x p\right), \qquad \bar a = \frac{a_1 + a_2}{2},$$
     whose exact $L^1$-norm is:
     $$\|W(\psi_{a_1}, \psi_{a_2})\|_{L^1(\mathbb{R}^2)} = \sqrt{\frac{a_1 + a_2}{2\sqrt{a_1 a_2}}} = \frac{1}{|\langle \psi_{a_1}, \psi_{a_2} \rangle|}.$$
   - Setting $a_1 = 1, a_2 = L^{-2}$ gives $\|W(\psi_1, \psi_L)\|_1 = \sqrt{(L + L^{-1})/2} = \Theta(\sqrt{L})$, so the **rank-2** state $\psi = (\psi_1 + \psi_L)/\|\cdot\|_2$ has $\|W_\psi\|_1 \sim \frac{2}{\pi}\sqrt{L/2}$ (and in $d$ dimensions, just **2** Gaussians $\psi_1^{\otimes d} + \psi_L^{\otimes d}$ achieve $\|W_\psi\|_1 = \Theta(L^{d/2}) \gg (\log L)^d$!).
2. **Discrete Gross Wigner Function on $\mathbb{Z}_p$ (Odd Prime $p$):**
   - For the discrete stabilizer states $|0\rangle, |+\rangle \in \mathbb{C}^p$, under `exp3`'s convention $W(\psi_1, \psi_2)(x,k) = \frac{1}{p}\sum_z \overline{\psi_2(x-z)}\psi_1(x+z)\omega_p^{2kz}$ ($x+z \equiv 0 \implies z \equiv -x$), we have $W(|0\rangle, |+\rangle)(x, k) = p^{-3/2}\omega_p^{-2kx}$, with exact $L^1$-norm **$\|W(|0\rangle, |+\rangle)\|_1 = \sqrt{p}$** (verified to $10^{-15}$ in `exp3` Test 1). At $p = 61$, the **rank-2** state $(|0\rangle + |+\rangle)/\|\cdot\|_2$ already has $\|W_{\mathrm{rank2}}\|_1 = 5.3360 > \|W_{|I_L\rangle}\|_1 = 3.9228 = \Theta(\log p)$ (and already exceeds it at $p = 7$: `2.0566 > 2.0087`).
   - *Conclusion:* Wigner $L^1$-mana bounds *mixed-state* convex-hull robustness, **never** pure-state stabilizer/Gaussian rank $R$, because cross-interference terms between differently squeezed (or mutually unbiased) stabilizer states have unbounded $L^1$-norm $\propto |\langle \phi_1, \phi_2 \rangle|^{-1}$.
3. **Exact Wiener $L^1$-Norm of an Entangled Quadratic-Phase Gaussian:**
   - For $\psi(x) = \exp(-\pi x^T A x + 2\pi i x^T C x)$ ($A \succ 0$, $\|\psi\|_\infty = 1$), writing $\widetilde C = A^{-1/2} C A^{-1/2}$ with eigenvalues $\lambda_1, \dots, \lambda_d \in \mathbb{R}$, we have the exact identity (verified to **`3.55e-14`** in `exp1` Test 4B):
     $$\|\widehat{\psi}\|_{L^1(\mathbb{R}^d)} = |\det(A - 2i C)|^{-1/2}\big(\det\Re((A - 2i C)^{-1})\big)^{-1/2} = \prod_{k=1}^d (1 + 4\lambda_k^2)^{1/4}.$$
   - When $C = 0$ (**arbitrary real-entangled $A \succeq 0$**, linear phase $b$, shift $\mu$), $\|\widehat{\psi}\|_1 = 1$, so by the Hilbert-kernel $L^1$ lower bound (`report_gamma_w.md` §3.1) **every real-entangled decomposition** requires $\sum_{r=1}^R |c_r| \ge (\Omega(\log L))^d$.
   - When $C \ne 0$, however, a single entangled chirp with $A = L^{-2} I, C = O(1)$ achieves $\|\widehat{\psi}\|_1 = \Theta(L^d) \gg (\log L)^d$, breaking the naive Wiener $L^1$ bound just as it breaks mixed-differences!

---

## Section 4: The Hafnian Dyadic-Wavelet Bound, Hyperbolic Cross-Chirps, & Toeplitz Rank

To obtain a sharp bound that **survives** arbitrary entangled quadratic phases $C_r$, test against $L^1$-normalized odd-Gaussian dyadic wavelets $\tilde\phi_\sigma(x) = \frac{x}{\sigma^2} e^{-\pi x^2/\sigma^2}$ across all $J^d$ scale vectors $\sigma = (2^{m_1}, \dots, 2^{m_d})$:
$$\mathcal{W}_d(\psi; J) := \sum_{m \in \{0, \dots, J-1\}^d} \left|\left\langle \psi, \bigotimes_{i=1}^d \tilde\phi_{2^{m_i}} \right\rangle\right|.$$
For the box/orthant indicator, $\langle \mathbf{1}_{[0, L)^d}, \bigotimes_i \tilde\phi_{2^{m_i}} \rangle = (2\pi)^{-d}(1 - O(2^{-2(J-m_i)}))$, so $\mathcal{W}_d(\mathbf{1}_{[0, L)^d}; J) = \big(\frac{J}{2\pi}\big)^d(1 - o(1))$.

### Theorem 4 (Exact Hafnian Wavelet Formula & $\Theta(J^{\lfloor d/2 \rfloor})$ Scaling)
For $\psi(x) = \exp(-\pi(x-\mu)^T A (x-\mu) + 2\pi i (x^T C x + b^T x))$ with $A \succeq 0$ (so $\|\psi\|_\infty = 1$):
1. **Exact Wick/Hafnian Formula (for $A = 0, b = 0$, even $d$):** Changing variables $x = \Sigma y$ ($\Sigma = \operatorname{diag}(\sigma_1,\dots,\sigma_d)$) and setting $K(\sigma) = 2\Sigma C \Sigma$:
   $$I(\sigma) = \det(I_d - i K(\sigma))^{-1/2} \cdot \operatorname{Hf}\!\left(\frac{1}{2\pi}(I_d - i K(\sigma))^{-1}\right).$$
   For $d = 2$ and $\psi(x_1, x_2) = e^{2\pi i c x_1 x_2}$, this gives $I(\sigma_1, \sigma_2) = \frac{i}{2\pi}\frac{c\sigma_1\sigma_2}{(1 + c^2\sigma_1^2\sigma_2^2)^{3/2}}$ (verified to **`1.24e-15`** in `exp1` Test 4C), which is $\Omega(1)$ along the entire 1D anti-diagonal $m_1 + m_2 \approx -\log_2 |c|$, giving $\mathcal{W}_2(e^{2\pi i c x_1 x_2}; J) = \Theta(J)$!
2. **Real Entanglement ($C = 0$, arbitrary $A \succeq 0, \mu, b$, ALL $d$) — Unconditional 3-Line Proof:**  
   Since $\widehat{\tilde\phi_\sigma}(\xi) = -i\sigma\xi e^{-\pi\sigma^2\xi^2}$ and every $C = 0$ Gaussian $\psi(x) = e^{-\pi(x-\mu)^T A(x-\mu) + 2\pi i b^T x}$ ($A \succeq 0$, including rank-deficient $A$) has Fourier transform $\widehat{\psi} \in M(\mathbb{R}^d)$ of exact total variation $\|\widehat{\psi}\|_{M(\mathbb{R}^d)} = 1$, Parseval's identity and the triangle inequality give unconditionally for every $d \ge 1$ and $J \ge 1$:
   $$\mathcal{W}_d(\psi; J) = \sum_{m\in\{0,\dots,J-1\}^d}\left|\int_{\mathbb{R}^d} \prod_{i=1}^d \overline{\widehat{\tilde\phi_{2^{m_i}}}(\xi_i)}\,d\widehat{\psi}(\xi)\right| \le \int_{\mathbb{R}^d} \prod_{i=1}^d \left(\sum_{m=0}^{J-1} 2^m |\xi_i| e^{-\pi 4^m \xi_i^2}\right) d|\widehat{\psi}|(\xi) \le C_{\mathrm{dyad}}^d,$$
   where $C_{\mathrm{dyad}} := \sup_{\xi \ne 0}\sum_{m\in\mathbb{Z}} 2^m |\xi| e^{-\pi 4^m \xi^2} = \mathbf{0.723000}$ (matching `exp2` Part 4's `0.7228, 0.5209, 0.3624, 0.2430 <= 0.7230^d` across $d = 1, 2, 3, 4$!). Hence every $C = 0$ real-entangled decomposition of $\mathbf{1}_{[0, L)^d}$ unconditionally satisfies $\sum_{r=1}^R |c_r| \ge (\Omega(\log L))^d$.
3. **Complex Entangled Cross-Chirps ($C \ne 0$) — Proved Cases vs. Empirically Verified General-$d$ Scaling:**
   - **Proved unconditionally:**
     - *$d = 1$ (all $a \ge 0, c, \mu, b$):* Completing the square yields $|I(\sigma)| \le O(1)\min(|w|\sigma, (|c|\sigma^2)^{-1/2})$ with Gaussian tail damping, so $\mathcal{W}_1(\psi; J) = O(1)$ uniformly (at $a = 0$, $|I(\sigma)| = \frac{\beta s}{(1+s^4)^{3/4}} e^{-\pi \beta^2 s^2/(1+s^4)}$ with $s = \sqrt{2|c|}\sigma$, $\beta = |b|/\sqrt{2|c|}$, whose integral $\int_0^\infty |I(\sigma)|\frac{d\sigma}{\sigma} = O(1)$ uniformly in $\beta$).
     - *$d = 2$ (pure $C$, $A = 0, b = 0$, arbitrary symmetric $C = \bigl(\begin{smallmatrix} c_1 & c_{12} \\ c_{12} & c_2 \end{smallmatrix}\bigr)$):* Setting $u = 2c_1\sigma_1^2, v = 2c_2\sigma_2^2, w = 2c_{12}\sigma_1\sigma_2$, we have $|\det(I_2 - i K)|^2 = 1 + 2w^2 + (w^2 - uv)^2 + u^2 + v^2$ and $|I(\sigma)| = \frac{1}{2\pi}|w||\det(I_2 - i K)|^{-3/2} \le \frac{1}{2\pi}|w|(1 + 2w^2)^{-3/4}$, which sums over all $(m_1, m_2) \in \{0,\dots,J-1\}^2$ to $O(J)$.
     - *Matching lower bound (all $d \ge 1$):* Choosing disjoint hyperbolic pairs $e^{2\pi i 2^{-J}(x_1 x_2 + x_3 x_4 + \cdots)}$ (plus linear phase $2^{-J/2} x_d$ for odd $d$) factors $\mathcal{W}_d$ into $\lfloor d/2 \rfloor$ copies of $\mathcal{W}_2 = \Theta(J)$ (times $\mathcal{W}_1 = \Theta(1)$ for odd $d$), proving **$\sup_{\psi\in\mathcal{G}_d}\mathcal{W}_d(\psi; J) \ge \Omega(J^{\lfloor d/2 \rfloor})$** for every $d$.
   - **Empirically verified up to $d = 4$ (open to prove for general $(A, C, \mu, b)$ in $d \ge 3$):** Both `exp2` Part 4 and independent multi-scale adversarial search (independent per-entry scales $C_{ij}$ + nonzero $A \succeq 0, \mu, b$) confirm $\sup_{\psi \in \mathcal{G}_d} \mathcal{W}_d(\psi; J) = \Theta(J^{\lfloor d/2 \rfloor})$ across $d = 1, 2, 3, 4$, matching the $\lfloor d/2 \rfloor$ hyperbolic degrees of freedom ($\sigma_{i_k}\sigma_{j_k} \approx |C_{i_k j_k}|^{-1}$) and implying $\sum_{r=1}^R |c_r| \ge (\Omega(\log L))^{\lceil d/2 \rceil}$ for $\ell_1$-bounded complex-chirp approximations.

**Adversarial Numerical Verification across $d = 1, 2, 3, 4$ (`exp2` Part 4):**

| Dim $d$ | $J$ | $\max \mathcal{W}_d$ ($C = 0$, all $A\succeq 0, \mu, b$) | $\mathcal{W}_d$ (disjoint pair-matching $C$) | $\mathcal{W}_d$ (dense all-pairs $C$) | $\max \mathcal{W}_d$ (all $C$) | $\max / J^{\lfloor d/2 \rfloor}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 / 12 / 24 | `0.667` / `0.717` / `0.723` | `0.596` / `0.704` / `0.720` | `0.596` / `0.704` / `0.720` | `0.830` / `0.739` / `0.932` | `0.83` / `0.74` / `0.93` ($J^0$) |
| 2 | 6 / 12 / 24 | `0.387` / `0.503` / `0.521` | `1.071` / `2.446` / `5.202` | `1.071` / `2.446` / `5.202` | `1.073` / `2.446` / `5.202` | `0.179` / `0.204` / `0.217` ($J^1$) |
| 3 | 6 / 12 / 18 | `0.150` / `0.170` / `0.362` | `0.638` / `1.723` / `2.745` | `0.399` / `0.734` / `0.812` | `0.638` / `1.723` / `2.745` | `0.106` / `0.144` / `0.152` ($J^1$) |
| 4 | 4 / 7 / 10 | `0.089` / `0.195` / `0.243` | `0.385` / `1.688` / `3.949` | `0.271` / `0.870` / `1.554` | `0.385` / `1.688` / `3.949` | `0.024` / `0.034` / `0.039` ($J^2$) |

*(Note: Disjoint pair-matching $C$ strictly dominates dense $C$ for $d \ge 3$ because additional non-matching cross-terms overconstrain the scale vector $\sigma$!)*

### Why Hyperbolic Cross-Chirps Still Fail in $L^\infty$ (OMP + Lacunary Paradox + Theorem 5)
Because $\mathbf{1}_{x_1>0, x_2>0} = \frac{1}{4}(1 + \operatorname{sign}(x_1) + \operatorname{sign}(x_2) + \operatorname{sign}(x_1 x_2))$, we explicitly tested whether entangled cross-chirps $e^{2\pi i c x_1 x_2}$ can beat $(\log L)^2$ on $\mathbf{1}_{[0, L)^2}$ and $\operatorname{sign}(x_1 x_2)$:

1. **OMP over a 6,228-Atom Entangled Gabor-Chirp Dictionary (`exp2` Part 3, $L = 16$):**
   - On **$\mathbf{1}_{[0, L)^2}$**: OMP selects **100% unentangled axis-aligned atoms** for $R \le 8$ (`8/0/0`), and at $R = 24$ entangled atoms reduce $L^2$ error by only $6\%$ (`0.1270` $\to$ `0.1191`) with $L^\infty$ stuck at `0.3777`.
   - On **$\operatorname{sign}(x_1 x_2)$**: At low $R \le 8$, OMP selects **100% entangled cross-chirps** (`0/0/8`), cutting bulk **$L^2$** error nearly in half (`0.5278` $\to$ `0.3022`). **Crucially, however, the $L^\infty$ error NEVER drops below `0.96`** (`0.9857` at $R=4$, `0.9611` at $R=8$, `1.0370` at $R=24$ — *worse* than unentangled `0.8522`!), forcing OMP to revert to axis-aligned Gaussians after $R=8$ to fix the boundary jump along $x_1 = 0, x_2 = 0$.
2. **The Lacunary Cross-Chirp Paradox (`exp3` Test 4):** Taking $2J$ dyadic cross-chirps $c_0 \sum_{k=0}^{2J-1} \sin(2\pi \cdot 2^{-k} x_1 x_2)$ matches all $(J-2)^2$ interior wavelet moments of $\operatorname{sign}(x_1 x_2)$ to error `0.0087`, yet fails catastrophically pointwise because the uncancelled high-frequency oscillations for $|x_1 x_2| \gg 2^k$ average to zero under smooth wavelets while creating pointwise RMS error $\sqrt{1 + c_0^2 J} \to \Theta(\sqrt{J})$ (`1.54` RMS and `5.01` max error at $J = 10$!).
3. **Theorem 5 (Unconditional Toeplitz–Bidiagonal Lower Bound for Pure Hyperbolic Chirps, Unbounded $|c_r|$):**  
   Let $f(u) = \sum_{r=1}^R c_r e^{2\pi i \omega_r u}$ (with **arbitrary** real frequencies $\omega_r$ and **unbounded** complex weights $c_r$). Recall the $U \times U$ lower-triangular matrix $L_U = (\mathbf{1}_{a \ge b})_{1\le a,b\le U}$ satisfies $D L_U = I_U$ (bidiagonal difference $(Dv)_a = v_a - v_{a-1}$) and has exact smallest singular value $\sigma_{\min}(L_U) = \big(2\cos\frac{\pi}{2U+1}\big)^{-1} > \frac{1}{2}$ (verified in `exp3` Test 2 to $1.4 \times 10^{-14}$).
   - **(i) Continuous domain $[-L^2, L^2] \setminus (-1/2, 1/2)$:** If $|f(u) - \operatorname{sign}(u)| < \varepsilon < 1/L^2$ on $[-L^2, L^2]\setminus(-1/2, 1/2)$, set $U = L^2$ and $M'_{a,b} = \frac{1 + f(a - b + 1/2)}{2}$ ($1 \le a, b \le U$, $\operatorname{rank}(M') \le R + 1$). Then $\|M' - L_U\|_2 \le \|M' - L_U\|_F < U \cdot (\varepsilon/2) < \frac{1}{2} < \sigma_{\min}(L_U)$, forcing $M'$ to have full rank $U$, hence **$R \ge L^2 - 1$** unconditionally.
   - **(ii) Strictly discrete integer-product domain $\{x_1 x_2 : x_1, x_2 \in [-L, L]\cap\mathbb{Z}\setminus\{0\}\}$:** Because half-integers and primes in $(L, L^2]$ do not occur as products $x_1 x_2$ with $|x_1|, |x_2| \le L$, restrict to odd $a_i = 2i - 1$ and even $b_j = 2j - 2$ ($1 \le i, j \le U' := \lfloor L/2 \rfloor$). Every difference $a_i - b_j = 2(i - j) + 1 \in [-L + 1, L - 1]\setminus\{0\}$ IS a valid integer product $(a_i - b_j)\cdot 1$! Forming $M''_{i,j} = \frac{1 + f(a_i - b_j)}{2}$ ($\operatorname{rank}(M'') \le R + 1$) approximates $L_{U'}$ entrywise within $\varepsilon/2$; hence whenever $\varepsilon < 1/\lfloor L/2 \rfloor$, $\|M'' - L_{U'}\|_2 < \frac{1}{2} < \sigma_{\min}(L_{U'})$, unconditionally proving **$R \ge \lfloor L/2 \rfloor - 1 = \Omega(L)$** (still exponentially larger than $(\log L)^2$!).
   - In ECDLP, $\varepsilon = 2^{-P} = 2^{-\Omega(n)} \ll L^{-2} = 2^{-\Theta(\sqrt{n\log n})}$, completely ruling out undamped hyperbolic chirps in both domains regardless of weight magnitude.

---

## Section 5: 3-Way Tensor-Network / Treewidth / Matchgate Dequantization Dichotomy

### Theorem 6 (Exact Tractability Boundary for Tensor-Network & Matchgate Contraction)
Consider the discrete box quadratic-phase Gaussian sum $S = \sum_{z \in [0, L)^s} e^{-\pi G(z)} e(Q(z))$:

1. **Regime 1 — Positive MPS Dequantization (Treewidth $w = O(1)$, Separable $G$, Mod-$p$ Phase with $p \ll L$):**  
   Because $e(c z_i z_j / p)$ depends only on $(z_i \bmod p, z_j \bmod p)$, each bond has exact rank $\le p$ independent of $L$. Precomputing 1D residue-class sums $v_i[r] = \sum_{0 \le z < L, z \equiv r \bmod p} e^{-\pi a_i z^2 + 2\pi i b_i z}$ (via 1D `windows.tex` in $O(p \log L)$) and contracting the tree decomposition yields exact time **$O(d \cdot p^{w+1} \log L)$** — completely eliminating $(\log L)^d$!
   - *Live Verification (`exp3` Test 3A):* Matches exact brute force at $d=4, L=12, p=7$ (`20,736` points) to relative error **`1.00e-16`**; evaluates a **$10^{30}$-point** 10D box ($d=10, L=1000, p=13$) in **`0.66 ms`**.
2. **Regime 2 — Slepian Flat-Spectrum Wall (Treewidth $w = 1$, Full-Scale Phase $c = \Theta(1/L)$):**  
   Even on a 1D chain ($w = 1$), the $L \times L$ transfer matrix $T_{u,v} = e^{-\pi(u^2+v^2)/L^2} e^{2\pi i u v / L}$ exhibits Slepian prolate-spheroidal concentration with flat singular values across $\Theta(L)$ modes (`exp3` Test 3B: at $L = 128$, `eff_rank(1e-2) = 122 = 0.95*L` and `eff_rank(1e-6) = 128 = 1.00*L`), forcing $\chi_{\mathrm{MPS}} = \Omega(L) = 2^{\Omega(\log L)}$.
3. **Regime 3 — ECDLP Block-Star with Dense $K_d$ Hub Mod $p = \ell - 1$ (Treewidth $d - 1$) & Matchgate/Holant Wall:**  
   In ECDLP (`shells.tex` + `arithmetic.tex` eq. (28) + `report_gamma_w.md` §4), $G(z)$ is separable across leaf blocks $z^{(1)}, \dots, z^{(d)}$ and hub $x$, and each leaf couples to $x$ via a single linear form $u_i(x) \bmod p$ ($p = \ell - 1$). Contracting the $d$ leaves produces exact tables $F_i(u_i(x) \bmod p)$ in $O(d p \log L)$ (no $(\log L)^d$). **However**, the elliptic-net quadratic form $Q_0(x)$ on the $d$ hub digits lives on the complete graph $K_d$ (treewidth $d - 1$) with $100\%$ flat $p \times p$ unitary DFT cross-bonds (`exp3` Test 3C: $\sigma_{\min}/\sigma_{\max} = 1.000000$):
   - Direct MPS/treewidth contraction pays $p^{\Omega(d)} \ge \Omega(n)^d = n^d \gg n^{d/2}$ (since CRT over $U_Z \ge 2^n$ forces $\ell_{\max} \ge \Omega(n)$, and $\ell = 2^{O(\sqrt n)}$ in v1).
   - **Matchgate / Fermionic / Holant dequantization fails both algebraically and complexity-theoretically:** A discrete Gaussian weight $T(x) = e^{-\pi x^T A x + 2\pi i x^T C x}$ on $\{0, 1\}^4$ violates Valiant's Matchgate Identities (`exp3` Test 3D: MGI residual **`2.437e-02` $\ne 0$**), and evaluating $\sum_{x \in \{0,1\}^d} e^{-\pi x^T A x + 2\pi i x^T C x}$ on general non-planar graphs ($K_d$) computes the general complex Ising partition function — strictly **`#P`-hard** by the Cai–Chen–Lu Holant dichotomy (bosonic/Hafnian vs. fermionic/Pfaffian).
   - Conversely, `gaussian.tex` contracts the $K_d$ quadratic phase in $2^{O(d)}$ only after expanding $\prod_{i=1}^d F_i(u_i(x))$ into Gaussians, which pays $\min(p, \log L)^d = (\log L)^d = n^{d/2} D_*$.

---

## Section 6: Honest Scope Boundaries & Open Mathematical Gaps

| Theorem / Bound | Rigorously Proved Scope | Remaining Open Gap |
|---|---|---|
| **Thm 1** (Artin–Laplace Exact CV Rank) | Exact equality on any open set $U \subset \mathbb{R}^d$: $\chi_{\mathrm{Gauss}}^{\mathrm{exact}}(g_J^{\otimes d}) = J^d$ | Does not by itself bound approximate rank $\chi_{\mathrm{Gauss}}(\mathbf{1}_{[0,L)^d}; \varepsilon)$ |
| **Thm 2** (Exact Determinant Inequality & Extent) | Unconditional for ALL entangled $A \succ 0, C, \mu, b$: $\xi_{\mathrm{Gauss}}(\Phi_{J,d}; \varepsilon) \ge (\Omega(\log L))^d$ | Bounds $\ell_1$-extent $(\sum |c_r|)^2$ (and well-conditioned $R$), not $R$ with arbitrarily huge cancellations $|c_r| = 2^{\operatorname{poly}(n)}$ |
| **Thm 3** (Wigner & Wiener Norms) | Exact refutation of Wigner $L^1$-mana as rank bound; exact Wiener bound $\sum |c_r| \ge (\Omega(\log L))^d$ for all $C = 0$ | Single complex chirp $C \ne 0$ breaks Wiener $L^1$ ($\Theta(L^d)$) |
| **Thm 4** (Hafnian Dyadic-Wavelet Bound) | **Proved unconditionally:** $C=0$ all $d$ ($\mathcal{W}_d \le 0.723^d \implies \sum |c_r| \ge (\Omega(\log L))^d$); $d=1$ all $C$; $d=2$ pure $C$; matching $\Omega(J^{\lfloor d/2 \rfloor})$ lower bound all $d$. **Empirically verified ($d\le 4$):** general $(A, C, \mu, b)$ upper bound $O(J^{\lfloor d/2 \rfloor}) \implies \sum |c_r| \ge (\Omega(\log L))^{\lceil d/2 \rceil}$. | Full general-$d$ ($d \ge 3$) proof of $\sup \mathcal{W}_d \le C_0^d J^{\lfloor d/2 \rfloor}$ for arbitrary $(A, C, \mu, b)$ remains open; leaves $\gamma' \in [1/2, 1]$ gap in wavelet-$\ell_1$ bound (and does not constrain unbounded $|c_r| = 2^{\operatorname{poly}(n)}$) |
| **Thm 5** (Toeplitz–Bidiagonal Bound) | Unconditional **unbounded-$|c_r|$** bounds for pure hyperbolic chirps $\sum c_r e(\omega_r u)$: $R \ge L^2 - 1$ on continuous $[-L^2, L^2]\setminus(-1/2, 1/2)$ ($\varepsilon < 1/L^2$) and $R \ge \lfloor L/2 \rfloor - 1 = \Omega(L)$ strictly on integer products $\{x_1 x_2 : |x_i|\le L\}$ ($\varepsilon < 1/\lfloor L/2 \rfloor$) | Applies to pure $x_1 x_2$ chirps, not general combinations with variable Gaussian envelopes $A_r \succ 0$ |
| **Thm 6** (TN / Treewidth / Matchgate Dichotomy) | Complete characterization of MPS ($O(d p^{w+1}\log L)$ vs. Slepian $\Omega(L)$ vs. $K_d$ $p^{d-1}$) and Matchgate/Holant `#P`-hardness | Rules out standard TN/Matchgate contraction, not hypothetical non-Gaussian white-box algebraic algorithms |

**Bottom Line:** While proving an unconditional $\chi_{\mathrm{Gauss}}(\mathbf{1}_{[0, L)^d}; 2^{-P}) \ge (\Omega(\log L))^d$ lower bound for **arbitrary complex-chirp Gaussians with exponentially unbounded weights $|c_r| = 2^{\operatorname{poly}(n)}$** remains a clean open problem in harmonic analysis, our six theorems + numerical evidence (exact-$L^2$ SVD, OMP, lacunary blowup, and Toeplitz rank) decisively close the continuous-variable Bravyi–Gosset and tensor-network/matchgate avenues for breaking $\gamma_w = 1/2$ in ECDLP.
