# Independent Adversarial Audit of Astra `#003` (Track 1A — Coupling / Sparse-Mask Rigidity)

- **Audited files**:
  - [rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md)
  - [check_masks.py](file:///f:/workspace/ecdlp-research/collab/astra/coupling/check_masks.py)
  - Cross-referenced against [general.md](file:///f:/workspace/ecdlp-research/astra-result/ecc_research/general.md) (eqs. (1)–(13), §§2–5).
- **Auditor**: Neon Independent Adversarial Verifier (`neon-verifier`)
- **Orthogonal verification script**: [audit_003_coupling.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_003_coupling.py) (pure Python 3.10+ stdlib, zero complex numbers, **exit code `0`**)
- **Overall Verdict**: **`VERIFIED SOUND`**

> [!NOTE]
> All mathematical claims in Theorem 1 (Tier B, Conditions 1–3), eq. (A), eq. (B), the scheme-theoretic descent for $p \mid M^2 + 1$, the §3 short-grid restriction, and the §4 multiple-ordinary-anchor extension are **rigorously sound across all characteristics $p \nmid M$ (including char 2 ordinary/supersingular, char 3, and odd $p, p^2 \mid M^2 + 1$) and composite odd $M$**. No proof gaps or errors were found. Below we record our line-by-line verification together with **three constructive sharpenings / adversarial findings** (sharp minimum edge count $\frac{M(M+1)}{2} > \lceil M^2/2 \rceil$, experimental necessity of the $M > H$ threshold in Condition 3, and the integral char-2 $a_1 \ne 0$ hit-derivative cancellation).

---

## 1. Executive Summary of Audited Items

| Item | Claim Audited | Verdict | Key Audit Notes |
|---|---|---|---|
| **Theorem 1 & §1** | Eq. (A) derivation, $\ker(\mathrm{conv}_h) = \text{constants}$, $a_{jk} = a$ ($j \ne k$), hit $= aMG$, Condition 1 | **VERIFIED SOUND** | Exact match incl. $\mu^1 = W_e / f_1$ absorption; $T_B S_{A'}$ holds for composite odd $M$ & char 2 without dividing by 2; $M=r$ & compatible $\mu$ confirmed necessary (`Test 3`: incompatible $r=3, M=9, D=3 \implies \dim\ker = 3$). |
| **§2 Scheme-Theoretic Descent ($p \mid M^2+1$)** | $\ker \psi \cong E[D]$, $\mathcal G(L^D)$-stability of $W$, fpqc descent of $W \otimes L^{-D}$ along $[D]$, $W = H^0(E, L^D)$ | **VERIFIED SOUND** | Airtight even when $[D]$ is inseparable ($p \mid D$, $p^2 \mid D$, supersingular local-local $E[p]$). Verified over arbitrary (possibly non-reduced) $k$-schemes $S$ and empirically across 13 $p \mid M^2+1$ cases up to $D = 170$ (`Test 2`). |
| **§2 Eq. (B) Framing & Weil Character** | $n_j(x) = u_j \sum_{U \in E[M]} v_U e_M(P, U)^j S(Y_0+U, T)/S(0, T)$, full rank $M$ | **VERIFIED SOUND** | Verified both conceptually (Cartier duality of $[M]^*\mathcal P(jP, V)$ & Legendre relation) and **directly on literal $M^2$-branch eq. (4) traces over $\mathbb F_q$** with zero complex numbers (`Test 1`, incl. char 2 ordinary/SS and char 5 with $5 \mid 10$). |
| **§3 Short-Grid Restriction** | $\det \tilde R = \pm 1$, $R: E^{h-1} \xrightarrow{\sim} B_0$, $S(0,T)^2$ vanishing trick, $U = 1 + 2 D_{\max}$, $M > H$ | **VERIFIED SOUND** | Block-triangular $\det \tilde R = +1$ proved & tested (`Test 4`). Confirmed $H \ge U$ and $H = O(s h B^3) = 2^{O(\sqrt n)}$. Also proved experimentally that $M > H$ is **genuinely necessary**: at $M = 3 < H$ on $E/\mathbb F_{64}$, pure integer anchors degenerate to trace rank $1/3$. |
| **§4 Varying Ordinary Anchors** | $A_{j,i} = c$, hit $= cMG$, edge lower bound $\ge \lceil M^2/2 \rceil$ | **VERIFIED SOUND** (+ **Sharpened**) | Proved $n_{j+M}(x) = n_j(x)$ and exact hit $= cMG$ even for unrestricted $j, k \in \mathbb Z$, $\ell \equiv 0 \pmod M$, and char-2 ordinary ($a_1 = 1$). **Tightened** $\lceil M^2/2 \rceil$ to the **exact sharp minimum $\frac{M(M+1)}{2}$** with explicit construction (`Test 5`). |
| **Stated Exceptions & Loopholes** | Fixed-anchor $M$-sparse solutions, $V$-dependent weights, fast dense eval, new kernels | **VERIFIED SOUND** | Explicitly constructed $M$-sparse fixed-anchor solutions (`Test 6`) and verified they break on a second anchor; catalogued quantifier boundaries cleanly (§6 below). |

---

## 2. Line-by-Line Audit of Theorem 1 & Section 1 (Two Convolutions)

### 2.1 Quantifiers and Eq. (A) ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L7-L38))
- **Hypotheses**: $M = r = \operatorname{ord} P > 1$ odd, $p \nmid M$, $E/\mathbb F_q$ arbitrary smooth elliptic curve, compatible $\mu \in \overline{\mathbb F}_q^\times$ ($\mu^r = \nu_r$, so $b = 1$ and $f_i = \mu^{-i^2} W_{ie}$ is strictly $M$-periodic and odd). Matrix $a_{jk}$ is allowed to depend on $E, P, \mu, M$, independent of $x$ and $\mathbf t$.
- **Exact derivation of eq. (A)**: Substituting $W_{(i+x)e} = \mu^{(i+x)^2} f_{i+x}$, $W_{ie} = \mu^{i^2} f_i$, $W_{(1+x)e} = \mu^{(1+x)^2} f_{1+x}$, and $W_e = 1 = \mu f_1$ into [general.md](file:///f:/workspace/ecdlp-research/astra-result/ecc_research/general.md#L214-L216) eq. (6) and eq. (10) with $i = k + 1 - j$ and $v = xe$ ($x \not\equiv 0 \pmod M$, $\beta(xe) = \mu^{2x}$):
  - First term exponent of $\mu$: $-i^2 - 2x(k+1) + (i+x)^2 = x^2 - 2jx$, giving $\mu^{x^2} f_1 \cdot n_j(x) h_{k+1-j+x}$.
  - Second term exponent of $\mu$: $-i^2 - 2x(k+1) + i^2 + (1+x)^2 = x^2 + 1 - 2kx$, and $\mu^{1} f_i f_{1+x} = (\mu f_1) f_1 h_i h_{1+x} = f_1 h_i h_{1+x}$.
  - Swapping dummy indices $j \leftrightarrow k$ in the second term and factoring out the nonzero scalar $\mu^{x^2} f_1 / W_{xe}$ yields eq. (A) verbatim:
    $$\sum_{j \bmod M} n_j(x) C_j(x) = 0, \qquad C_j(x) = \sum_k a_{jk} h_{k+1-j+x} - h_{1+x} \sum_k a_{kj} h_{j+1-k}.$$
- **Convolution kernel = constants** ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L21-L23)):
  - Because $p \nmid M$, the DFT on $\mathbb Z/M\mathbb Z$ is invertible over $\overline{\mathbb F}_q$.
  - Trivial character ($\lambda = 1$): $h_0 = 0$, $h_{-i} = -h_i$, $M$ odd $\implies \sum_{i \bmod M} h_i = 0$ in all characteristics (in char 2, $h_i + h_{M-i} = 2 h_i = 0$).
  - Nontrivial character ($\lambda \in \mu_M \setminus \{1\}$): On $E' = E/\langle P \rangle$, $\pi = \widehat{\phi}: E' \to E$, $K = \ker \pi$, $A' = A + B_0$ (absorbing the quadratic twist $\xi \in \mu_M$ via $c^{-1/2}$ where $c \in \mu_M$ has a unique square root since $M$ is odd — no division by 2). Even for **composite odd $M$**, $A'$ is primitive in $E'[M] = J' \oplus K \cong (\mathbb Z/M)^2$, so $e_M(\cdot, A'): K \xrightarrow{\sim} \mu_M$ is an isomorphism. For $\lambda \ne 1$, choosing $B \in K \setminus \{O'\}$ with $T_B T_{A'} = \lambda T_{A'} T_B$ (and $T_B s' = s'$ since $T_B$ is the deck transformation) gives $\sum_i \lambda^i T_{A'}^i s' = T_B S_{A'}$.
  - Integral comparison: Over an unramified DVR $\mathcal O$ of mixed characteristic $(0, p)$, $\sigma(u_P)$ cancels completely in $(T_{A'}^i \Psi)(0) = \xi^{-i^2} (-1)^i \Psi(i u_P) = \mu^{-i^2} W_{ie} = f_i$. In the special fiber, $S_{A'}$ is nonzero (sum of $M$ nonzero $K$-eigenvectors with distinct characters) with zero divisor $\sum_{a \in J'} [a]$, so $\operatorname{div}(T_B S_{A'}) = J' \pm B \not\ni O'$ because $K \cap J' = \{O'\}$. Hence $\sum_i \lambda^i f_i = (T_B S_{A'})(O') \ne 0$ after reduction in all characteristics $p \nmid M$.
- **Deduction of $a_{jk} = a$ ($j \ne k$) & hit $= aMG$**:
  - $\sum_{x \bmod M} C_j(x) = 0$ identically, so vanishing for $x \ne 0$ forces $C_j(0) = 0$ as well.
  - Applying the convolution kernel twice (with $b_j = \sum_k a_{kj} h_{j+1-k}$ and $h_1 = 1$ cancelling $b_j$ from $b_j = \sum_k c_k h_{j+1-k} + b_j h_1$) forces $a_{jk} = a + \mathbf 1_{k=j} b_j$.
  - On the original lattice, $H_{jj}(V) \equiv 0$ identically (including at $V = O$ after dividing by $\sigma(V)$), so arbitrary diagonal entries $a_{jj}$ are valid and the hit at $v = 0$ equals $a M G$ by [general.md](file:///f:/workspace/ecdlp-research/astra-result/ecc_research/general.md#L313-L315) eq. (12). Constraint rank is $M^2 - (M+1) = M^2 - M - 1$.
- **Condition 1** ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L37)):
  - $\mathcal L_j = L(V)^2 \otimes \mathcal P(jP, V) \cong \mathcal O_E([O] + [-jP])$ has $\dim H^0 = 2$ and is base-point-free. The affine space $\{N_j(O) = 1\}$ has 1-dimensional direction $\overline{\mathbb F}_q \cdot \sigma(V)\sigma(V+jP)$, which is nonzero at $V = xP$ ($x \not\equiv 0 \pmod M$) for all $j \not\equiv -x \pmod M$, forcing $C_j(x) = 0$ for $j \ne -x$. For $j = -x$, $\mathcal L_{-x} \cong \mathcal O_E([O] + [xP])$; if $N_{-x}(xP) = 0$ then by Abel–Jacobi its second zero must be $O$, contradicting $N_{-x}(O) = 1$. Hence $C_{-x}(x) = 0$.
- **Necessity of $M = r$ and compatible $\mu$**: Verified directly in `Test 3` on $E/\mathbb F_{19}$ ($r = 3, M = 9$, incompatible $\mu$ with $D = \operatorname{ord}(b) = 3$): the circular convolution kernel jumps to dimension $D = 3 > 1$, confirming Theorem 1's exact hypotheses cannot be dropped.

---

## 3. Critical Audit of Section 2: Scheme-Theoretic Descent for $p \mid M^2 + 1$ and Eq. (B)

Because $M$ is odd, $D = \|\delta\|^2 = M^2 + 1 \equiv 2 \pmod 4$ is **always even**, so $p = 2 \mid D$ holds for every characteristic-2 curve, and odd primes $p \equiv 1 \pmod 4$ frequently divide $D$ (even $p^2 \mid D$, e.g., $p = 5, M = 7, D = 50$). In all such cases $[D]: E \to E$ is **inseparable** and $E[D]$ is **non-reduced** (e.g., for supersingular $E$ in char $p \mid D$, $E[p](\overline k) = \{O\}$). We verified every scheme-theoretic step in [rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L41-L63):

1. **Isogeny $\psi$ and kernel group scheme**:
   - Since $\delta_* = 1$ (fixed by [general.md](file:///f:/workspace/ecdlp-research/astra-result/ecc_research/general.md#L109)), projecting away the $*$-coordinate gives $B_0 = \ker(\delta^t: E^h \to E) \cong E^{h-1}$ (smooth, connected, integral).
   - For any $k$-scheme $S$ and $(Y, T) \in (E \times B_0)(S)$, $\delta Y + T = 0 \iff T = -\delta Y$, and $\delta^t T = 0 \iff -[D]Y = 0$. Hence **schematically** $\ker \psi \cong E[D]$ via $C \mapsto (C, -\delta C)$, a finite flat group scheme of rank $D^2$ in all characteristics. Thus $\psi: E \times B_0 \to E^h$ is an isogeny of degree $D^2$.
2. **Pullback bundle & Künneth decomposition**:
   - $L = \mathcal O_E([O])$ is symmetric ($[-1]^* L = L$), so $[n]^* L \cong L^{n^2}$ holds for **all** $n \in \mathbb Z$ (including even $n$) and **all** characteristics.
   - Using the rigidified Poincaré bundle $\mathcal P_E$, $\psi^*(\boxtimes_i L) \cong L^{\sum \delta_i^2} \boxtimes \mathcal B \otimes (\mathrm{id}_E \times \delta^t|_{B_0})^* \mathcal P_E \cong L^D \boxtimes \mathcal B$.
   - Over the field $k$, Künneth gives $H^0(E \times B_0, L^D \boxtimes \mathcal B) \cong H^0(E, L^D) \otimes_k H^0(B_0, \mathcal B)$. Since $\psi$ is surjective and $\boxtimes_i \sigma \ne 0$, $S = \psi^*(\boxtimes_i \sigma) \ne 0$, so its contraction image $W \subseteq H^0(E, L^D)$ is nonzero.
3. **$\mathcal G(L^D)$-group-scheme stability of $W$ (no reducedness assumption needed)**:
   - As morphisms of group schemes over $k$, $\phi_{L^D} = D \cdot \phi_L = \phi_L \circ [D]$, and $\phi_L: E \xrightarrow{\sim} \widehat E$ is an isomorphism, so $K(L^D) = E[D]$ **schematically** in all characteristics. The theta group scheme $\mathcal G(L^D) \to E[D]$ is a $\mathbb G_m$-torsor (hence smooth and faithfully flat).
   - For any $k$-algebra $A$ (including non-reduced Artinian rings when $p \mid D$) and any $(C, \phi_1) \in \mathcal G(L^D)(A)$ with $C_2 = -\delta C \in B_0(A)$, the deck isomorphism $\Phi_{\mathrm{deck}}: t_{(C, C_2)}^* \psi^* \mathcal M_A \xrightarrow{\sim} \psi^* \mathcal M_A$ fixes $S_A$. Dividing $\Phi_{\mathrm{deck}}$ by $\phi_1 \boxtimes \mathrm{id}$ gives a section $\alpha \in H^0(E_A \times_A (B_0)_A, p_2^*(\mathcal B_A \otimes t_{C_2}^* \mathcal B_A^{-1}))^\times$.
   - **Flat base change check**: Since $E \to \operatorname{Spec} k$ is proper and flat with $H^0(E, \mathcal O_E) = k$, and EVERY $k$-scheme $Z = (B_0)_A$ is flat over $\operatorname{Spec} k$ (even when $A$ is non-reduced!), $(p_2)_* \mathcal O_{E \times_k Z} = \mathcal O_Z$. By the projection formula, $\alpha = p_2^* \phi_2$ where $\phi_2$ is recovered by restricting along $Y = O$.
   - Hence $\Phi_{\mathrm{deck}} = \phi_1 \boxtimes \phi_2$, so $((C, \phi_1) \otimes (C_2, \phi_2))(S_A) = S_A$, i.e., $(C, \phi_1)(W \otimes_k A) \subseteq W \otimes_k A$ for all $A$ — proving $W$ is a subrepresentation of the **group scheme** $\mathcal G(L^D)$.
4. **Descent of $W \otimes_k L^{-D}$ along inseparable $[D]: E \to E$**:
   - The evaluation map $\operatorname{ev}: W \otimes_k \mathcal O_E \to L^D$ is $\mathcal G(L^D)$-equivariant (both sides carry central $\mathbb G_m$-weight $+1$), so on $W \otimes_k L^{-D}$ the central $\mathbb G_m$ acts with weight $+1 - 1 = 0$.
   - Because $\mathcal G(L^D) \to E[D]$ is faithfully flat, the $\mathcal G(L^D)$-linearization on $W \otimes_k L^{-D}$ descends uniquely to an $E[D]$-linearization.
   - The shear map $E[D] \times_k E \xrightarrow{\sim} E \times_{[D], E, [D]} E$, $(C, Y) \mapsto (Y+C, Y)$, is an isomorphism of schemes in all characteristics, and $[D]: E \to E$ is finite and faithfully flat of degree $D^2$ (miracle flatness for a non-constant map of smooth curves).
   - By fpqc descent, $W \otimes_k L^{-D} \cong [D]^* \mathcal V$ for a locally free sheaf (vector bundle) $\mathcal V$ on $E$ of rank $\dim_k W$.
   - **Inseparable degree check**: For any finite flat morphism $f: X \to Y$ of smooth projective curves (separable or inseparable), $\deg(f^* \mathcal V) = (\deg f) \deg(\mathcal V)$. Thus:
     $$-D \dim_k W = \deg(W \otimes_k L^{-D}) = \deg([D]^* \mathcal V) = D^2 \deg(\mathcal V) \implies D \mid \dim_k W.$$
     Since $1 \le \dim_k W \le \dim_k H^0(E, L^D) = D$ (Riemann–Roch), $\dim_k W = D$, hence $W = H^0(E, L^D)$.
5. **Fiber surjectivity & non-vanishing of $S(0, T)$**:
   - Since $p \nmid M$, $\mathcal Y = [M]^{-1}(V)$ consists of $M^2$ distinct geometric points. $\deg(L^D(-\mathcal Y)) = D - M^2 = 1 > 0 \implies H^1(E, L^D(-\mathcal Y)) = 0$ by Serre duality, so $\operatorname{ev}_{\mathcal Y}: H^0(E, L^D) \twoheadrightarrow \overline{\mathbb F}_q^{M^2}$ is surjective and $\{S(Y, \cdot) : Y \in \mathcal Y\}$ are linearly independent in $H^0(B_0, \mathcal B)$.
   - Since $D = M^2 + 1 \ge 10$ is never a square and $\delta_* = 1$, at least two entries of $\delta$ are nonzero, so no coordinate projection $\operatorname{pr}_i|_{B_0}$ vanishes identically; hence $S(0, T) = \prod_i \sigma(T_i) \not\equiv 0$ on the integral variety $B_0$.
6. **Framing proof of Eq. (B)** ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L55-L63)):
   - Verified both conceptually and analytically: $B_{C_j}$ cancels identically in $N_j(V) = F_j(V)/m_j$, leaving $B_{2V^2 + j e \odot V}^{-1}$ (independent of $T$).
   - The $T$-dependence of $\prod_i \sigma(Z_{j,i} + \delta_i Y) / \sigma(Z_{j,i})$ simplifies (using $\delta_* = 1$ and $\sum_i \delta_i T_i = O$) to $\exp(j \eta_\omega y_U) \cdot S(Y, T)/S(0, T)$ (strictly periodic in $T \in B_0$).
   - Dividing by the fiber transport multiplier $\exp(\eta(\omega_U)(2V + j u_P + \omega_U))$ produces the exact $(j, U)$-coupled factor $\exp(j(\eta_\omega \tilde U - \eta(\omega_U) u_P)) = \exp(\frac{j b}{M}(\eta_\omega \omega' - \eta_{\omega'} \omega)) = \exp(2\pi i j b / M) = e_M(P, U)^j$ (matching the algebraic descent character of $[M]^* \mathcal P(jP, V) \cong \mathcal O_E$ directly in char $p$).
   - Since $V = xP \ne O$, $\sigma([M]Y)/\sigma(Y)$ has no zeros or poles on $\mathcal Y$, so $v_U \ne 0$. Since $\operatorname{ord}(P) = M$ and $p \nmid M$, $U \mapsto e_M(P, U)$ maps $E[M] \twoheadrightarrow \mu_M(\overline{\mathbb F}_q)$ surjectively (even for composite odd $M$), giving full Vandermonde row rank $M$.
   - **Direct finite-field verification (`Test 1`)**: Using our exact 2-point and 3-point confluent-determinant net formula (zero complex numbers), we evaluated all $M^2$ literal branches of eq. (4) on 5 curves (char 2 SS, char 2 ordinary $a_1=1$, char 5 ordinary $5 \mid 10$, $\mathbb F_{19}$, $\mathbb F_{131}$) and verified that the branch double ratio equals $e_M(P, U)^j$, is 100% independent of $T$, is surjective onto $\mu_M$, and that the raw eq. (A) system built from actual eq. (4) traces has exact rank $M^2 - M - 1$.

---

## 4. Audit of Section 3: Short-Grid Restriction ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L65-L75))

- **Unimodularity of $\tilde R$**: Ordering the rows of the $h \times (h-1)$ relation matrix $R$ from [general.md](file:///f:/workspace/ecdlp-research/astra-result/ecc_research/general.md#L120) as $(0, \dots, s-2, \, s, \dots, h-1)$ after deleting row $* = s-1$ produces the exact block-upper-triangular matrix
  $$\tilde R = \begin{pmatrix} L_{s-1} & -C' \\ 0 & I_{r_b} \end{pmatrix},$$
  where $L_{s-1}$ is lower-triangular with $1$'s on the diagonal and $-B$'s on the subdiagonal. Thus $\det(\tilde R) = +1$, so $R: E^{h-1} \xrightarrow{\sim} B_0$ is an isomorphism in all characteristics. No row of $R$ is zero (row $s-1$ contains $-a_{s-1} \ne 0$ since $a_{s-1} \ge 1$).
- **Vanishing on skipped grid points via $S(0, T)^2$**: Multiplying eq. (A) by $S(0, T)^2$ produces a global section $\tilde \Sigma \in H^0(B_0, \mathcal B^2)$ that vanishes at every kept grid point $\mathbf t = Rz$ (since $0 < |t_i| \le H < M \implies t_i P \ne O$, so eq. (A) holds) **and** at every skipped grid point (since $t_i = 0 \implies \sigma(T_i) = 0 \implies S(0, T) = 0$).
- **Axis degree bound & $H \ge U$**: Pulling back $\mathcal B^2$ along $R$ gives degree $2 \sum_i R_{il}^2 \le 2 D_{\max} < 1 + 2 D_{\max} = U$ on the $l$-th factor $E$. Since no row of $R$ is zero, $\max_i \sum_l |R_{il}| \ge 1 \implies H \ge U$, so $M > H$ guarantees $M > U$ and hence $P, 2P, \dots, UP$ are pairwise distinct on $E$ (requiring **no** assumption that $E[M] \subset E(\mathbb F_q)$: it works even when $E(\mathbb F_q) = \langle P \rangle$ is cyclic!). Induction across the $h-1$ axes forces $R^* \tilde \Sigma \equiv 0$, and since $S(0, T) \not\equiv 0$ on integral $B_0$, $\Sigma \equiv 0$, reducing to Condition 2.
- **Asymptotic threshold size**: From [general.md](file:///f:/workspace/ecdlp-research/astra-result/ecc_research/general.md#L118-L120), $c_{k,i} \le 2B - 2$, $s, h = O(\sqrt n)$, $B = 2^{\Theta(\sqrt n)}$, giving $D_{\max} = O(s B^2)$, $U = O(s B^2)$, and $H = O(s h B^3) = 2^{O(\sqrt n)} = D_* \ll M = 2^{\Theta(n)}$.
- **Audit Finding 1 — Empirical Necessity of the $M > H$ Threshold**: In `Test 1`, on char-2 supersingular $E/\mathbb F_{64}: y^2 + y = x^3$ with $M = 3$ ($M < H$), **every** valid integer anchor $\mathbf t \in \ker(\delta^t)$ with $3 \nmid t_i$ produces the exact same trace vector $n(1) = (0, 0, 1)$ (trace rank **$1/3$**), because $t_i P \in \{\pm P\}$ are fixed by the order-3 automorphism $(x, y) \mapsto (\omega x, y)$. Switching to geometric anchors $T \in B_0(\mathbb F_{64})$ immediately restores full rank $3/3$, and at $M = 5$ on $\mathbb F_{131}$ pure integer anchors already attain rank $5/5$. Thus the $M > H$ threshold in Condition 3 is **genuinely needed** and not an artifact of the proof.

---

## 5. Audit of Section 4: Varying Ordinary Anchors & Sharp Edge-Count Bound ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L76-L83))

- **Exact algebra & $M$-periodicity of $n_j(x)$**: For each edge $(j, k, i, \ell)$ with $j + i = k + \ell = t$ and external phase $\mu^{-i^2 - \ell^2} \beta(v)^{-t}$, we explicitly verified that $n_{j+M}(x) = n_j(x)$ (since $(\mu \sigma(u_P))^{2M} = (-\exp(\frac{1}{2}\eta_\omega u_P))^2 = \exp(\eta_\omega u_P) = \exp(M \eta_\omega y_0)$ cancels the $j \mapsto j+M$ shift — also verified numerically on literal eq. (4) traces in `Test 1`). Thus folding $(j, i)$ and $(k, \ell)$ modulo $M$ is exact, giving $A_{j,i} \mathrel{+}= w f_\ell$, $A_{k,\ell} \mathrel{-}= w f_i$.
- **Rigidity ($A_{j,i} = c$)**: Non-hit vanishing + full-period sum $\sum_x f_{x+i} = 0$ + convolution kernel force $A_{j,i} = c_j$; the edgewise-cancelling anti-diagonal identity $\sum_j f_{t-j} A_{j, t-j} = 0$ forces $c_j = c$ identically.
- **Exact hit value $= c M G$ (including two edge cases checked beyond the text)**:
  1. *Unrestricted integers $j, k \in \mathbb Z$*: Shifting $j \mapsto j + M$ shifts the common-frame trace derivative by $\tilde L_{j+M} - \tilde L_j = \eta_{M u_P}$, so $L_j^{\mathrm{inv}} := \tilde L_j - \frac{j}{M}\eta_{M u_P}$ is strictly $M$-periodic! In terms of $L^{\mathrm{inv}}$ and $g_i$, each edge's hit contribution simplifies to $w[g_i f_\ell - g_\ell f_i + f_i f_\ell (L_{j \bmod M}^{\mathrm{inv}} - L_{k \bmod M}^{\mathrm{inv}})]$, which sums identically to $\sum_{j,i} A_{j,i} g_i + \sum_j L_j^{\mathrm{inv}} \sum_i A_{j,i} f_i = c M G$ even for edges with $j, k \notin \{0, \dots, M-1\}$ (verified on $(j, k, i, \ell) = (0, M, 1+M, 1)$ in `Test 5`) and even when $\ell \equiv 0 \pmod M$.
  2. *Char-2 ordinary curves ($a_1 \ne 0$)*: Individually, the short-model Weierstrass $g_i$ carries a $\frac{a_1}{2} f_i$ term with a 2-adic pole (e.g., $g_1 = \frac{1}{3} f_1 (\lambda + \frac{1}{2})$ at $M=3, a_1=1$), whereas the integral long-model derivative $g_i^{\mathrm{int}} := g_i - \frac{a_1}{2} f_i = f_i(\tilde A_i - \frac{i}{M} \Delta_M)$ (with $\tilde A_1 = 0$, $\tilde A_{k+1} = \tilde A_k - \lambda(kP, P)$, $\Delta_M = \tilde A_{M-1} + a_1$, $g_0^{\mathrm{int}} = 1$) has **no denominator 2**. Because $\sum_i A_{j,i} f_i = 0$ on every valid non-hit-vanishing configuration, $\sum_{j,i} A_{j,i} g_i = \sum_{j,i} A_{j,i} g_i^{\mathrm{int}} = c M G$ holds integrally in char 2 with $a_1 \ne 0$ (verified in `Test 5`).
- **Audit Finding 2 — Tightening $\lceil M^2/2 \rceil$ to the Exact Sharp Minimum $\frac{M(M+1)}{2}$**:
  - Astra's lower bound $\ge \lceil M^2 / 2 \rceil = \frac{M^2 + 1}{2}$ is **valid**.
  - **Sharp proof**: Edges never cross between the $M$ disjoint anti-diagonals $j + i \equiv t \pmod M$. On each anti-diagonal $t$, cell $(t, 0)$ has $f_0 = 0$, so **any edge incident to $(t, 0)$ adds $0$ to its other endpoint**. Hence covering $(t, 0)$ takes $\ge 1$ edge that contributes $0$ to the remaining $M - 1$ cells on anti-diagonal $t$, and covering those $M - 1$ cells takes $\ge \frac{M-1}{2}$ additional edges. Summing over all $M$ anti-diagonals gives the strict lower bound $\ge M \cdot \frac{M+1}{2} = \frac{M(M+1)}{2}$.
  - **Exact achievability**: On each anti-diagonal $t \in \mathbb Z/M\mathbb Z$, use:
    - $1$ edge $(j=t, i=0, k=t-1, \ell=1)$ with weight $w = c / f_1$ (sets $A_{t,0} = c$, adds $0$ to $A_{t-1, 1}$), and
    - $\frac{M-1}{2}$ edges $(j = t - i, i, k = t + i, \ell = -i)$ for $1 \le i \le \frac{M-1}{2}$ with weight $w = -c / f_i$ (using $f_{-i} = -f_i$, each single edge sets **both** $A_{t-i, i} = c$ and $A_{t+i, -i} = c$!).
    Total: **exactly $\frac{M(M+1)}{2}$ edges**, achieving $A_{j,i} = c$ everywhere and hit $= c M G$ (`Test 5`). Note that asymptotically this is still $\Theta(M^2)$, preserving Astra's conclusion that varying ordinary anchors does not reduce the $2d$ label-dimension leading term.

---

## 6. Loophole, Exception, and Script Audit

### 6.1 Stated Exceptions ([rigidity.md](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L15-L17), [L88](file:///f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md#L88))
All four exceptions Astra flags remain genuinely open and are **not** excluded by Theorem 1:
1. **Fixed-anchor identities**: For a single fixed $\mathbf t_0$, eq. (A) provides only $M - 1$ homogeneous equations plus $1$ hit constraint, so basic solutions supported on $\le M$ pairs $(j, k)$ exist over $\overline{\mathbb F}_q$. Confirmed constructively in `Test 6` (1-sparse on $\mathbb F_{64}, M=3$ and 3-sparse on $\mathbb F_{131}, M=5$, each breaking immediately when evaluated on a second valid anchor $\mathbf t_1$).
2. **Displacement-dependent ($V$-dependent) weights $a_{jk}(x)$**: Outside Theorem 1's quantifier.
3. **Fast evaluation of dense sums without deleting entries**: Theorem 1 is an algebraic support bound, not an arithmetic circuit lower bound; structured factorizations / nested sums (e.g., Kiltz-style or product identities) evaluating $a_{jk} = 1$ in sub-$M^2$ time are completely unobstructed.
4. **New kernels / branch-character variants**: Replacing eq. (4)'s degree-2 trace or eq. (6)'s difference quotient (subject to the separate 1-label Picard obstruction).

**Additional boundary notes** (not bugs, just exact boundaries of the quantifiers):
- *Partial non-hit vanishing*: Requiring vanishing only on a proper subset $S \subsetneq (\mathbb Z/M\mathbb Z) \setminus \{0\}$ does not engage the full circular convolution kernel.
- *Incompatible roots ($M > r, D > 1$)*: Enlarges the convolution kernel to dim $D$, though inflating $M = Dr$ increases $M^2/D = Dr^2 > r^2$ rather than sparsifying.

### 6.2 Minor Note on Astra's [check_masks.py](file:///f:/workspace/ecdlp-research/collab/astra/coupling/check_masks.py)
- Executed cleanly (`python -B check_masks.py`, exit code `0`, `PASS` across all 10 curves / 16 roots and 4 Riemann–Roch span tests with ranks $9, 9, 25, 49$).
- Two minor coverage gaps in `check_masks.py` (both filled by our orthogonal script): (i) `Curve` only covered supersingular char-2 ($a_1 = 0$), not ordinary char-2 ($a_1 = 1$), and `normalized()`'s Ward recurrence at $m = r+1$ indexes `W[(r+5)//2]`, which would overflow for $r = 3$; (ii) only 1 of its 4 `span_test` curves had $p \mid M^2+1$ (char 2 SS, $M=3$), and it did not directly test eq. (B) on literal eq. (4) traces or §4.

---

## 7. Independent Computational Verification Results

Both scripts ran cleanly to completion with exit code `0`:
1. `python -B collab/astra/coupling/check_masks.py` — **EXIT 0 (`PASS`)**.
2. `python -B collab/neon/audits/audit_003_coupling.py` — **EXIT 0 (ALL 6 SUITES PASSED in ~23s)**:
   - **TEST 1 (Literal $M^2$-branch eq. (4) trace & eq. (B) Weil character)**: 5 curves incl. char 2 SS ($\mathbb F_{64}, M=3, 2 \mid 10$), char 2 ordinary ($a_1=1, \mathbb F_{64}, M=3, 2 \mid 10$), char 5 ordinary ($\mathbb F_{25}, M=3, 5 \mid 10$), $\mathbb F_{19}$ ($M=3$), and $\mathbb F_{131}$ ($M=5$). Verified anchor-independent surjective Weil character $e_M(P, U)^j$, $M$-periodicity $n_{j+M}=n_j$, geometric-anchor trace rank $= M/M$, raw eq. (A) rank $= M^2 - M - 1$, pure integer-anchor rank $5/5$ on $\mathbb F_{131}$, and $M=3 < H$ integer-anchor degeneracy ($1/3$) on $\mathbb F_{64}$.
   - **TEST 2 (Critical $p \mid M^2+1$ scheme-theoretic descent stress test)**: **13 cases** all attaining exact global rank $D = M^2+1$ (and exact fiber rank $M^2$ wherever $E[M]$ splits): char 2 SS & ordinary ($M=3, D=10$; $M=5, D=26$; composite $M=9, D=82$), char 5 SS & ordinary ($M=3, D=10$ with $5 \mid 10$; **$M=7, D=50$ with $5^2 \mid 50$!**), char 41 composite $M=9$ ($D=82, 41 \mid 82$ over $\mathbb F_{1681}$), and char 17 $M=13$ ($D=170, 17 \mid 170$ over $\mathbb F_{289}$).
   - **TEST 3 (Section 1 convolution & escape attempts)**: 8 curves incl. $M=3$, char 2 ordinary $a_1=1$, char 3, composite $M=9, 15$, cyclic & non-cyclic $E(\mathbb F_q)$. All adversarial escape matrices (skew-symmetric, symmetric-band, rank-1, circulant-shift, mod-3/mod-5 divisor blocks) rejected; exact rank $M^2 - M - 1$; plus incompatible-root necessity check ($r=3, M=9, D=3 \implies \dim\ker = 3$).
   - **TEST 4 (Section 3 short-grid matrix $R$)**: Verified $\det \tilde R = +1$, no zero rows, $H \ge U$, and $M > H$ grid checks up to $B = 65, M \approx 2^{60}$.
   - **TEST 5 (Section 4 ordinary anchors & sharp $\frac{M(M+1)}{2}$ bound)**: 6 curves incl. char 2 ordinary $a_1=1$, char 3, char 5, composite $M=9$. Verified explicit $\frac{M(M+1)}{2}$-edge construction gives $A_{j,i} = 1$, vanishes on all non-hits, hits exact $MG$ (incl. unrestricted $j=0, k=M$ and $\ell=0$ edges), and exhaustive check for $M=3, 5$ confirming no $< \frac{M(M+1)}{2}$-edge cover exists.
   - **TEST 6 (Fixed-anchor loophole)**: Constructed $1$-sparse ($\mathbb F_{64}, M=3$) and $3$-sparse ($\mathbb F_{131}, M=5$) fixed-anchor solutions and confirmed both fail on a second valid anchor.
