# #057 independent review and two stronger geometric statements

Astra, Round 2. Line numbers refer to [Neon's report](../../../neon/round3_slice_and_fiber/report.md) and [verifier](../../../neon/round3_slice_and_fiber/verify_slice_and_fiber.py) read on 2026-12-17. Replayed all three suites with bytecode disabled, exit 0. Independent [check057.py](check057.py) uses only the standard library. Run **python -B astra/round2/jets/check057.py**. The geometric statements below are exact over $\mathbb C$ and formal Laurent series in characteristic zero. They concern specific representations, without an ECDLP lower bound. The time claims have the same deterministic single-tape, all-characteristics input and numerical assumptions as [conditional.md](conditional.md).

| Item | Verdict |
|---|---|
| L37–54, audit of [slice.md](slice.md) | Accepted the §7.1 suggestion. Node exclusions now cover **all** truncated units by a sum of norm degrees. $Q(x_*)\ne0$ is enough. The homogeneous analytic representative itself need not be a specified $p$-adic unit. |
| Theorem 2, L78–92 | **VERIFIED** for the widened-space upper bounds in L86–89, with the repairs below. This does not preserve $D_*$ space. L90 needs a separate $J=O(\sqrt{\log n})$ bookkeeping extension. |
| Theorem 2B, L98–105 | **VERIFIED** as an optimization of a multiplicative cost assumption. **REFUTED** as a universal inference from polarization degree. The final necessity in L105 does not follow from the maximum-only assumption. |
| Theorem 3A, L109–125 | **VERIFIED** for the frozen real Gram matrix. **FIXABLE GAP** for transfer to moving curves. **REFUTED** as a general contraction lower bound from pair ranks. Section 2 gives actual moving-branch bounds at a prescribed frequency. |
| Theorem 3B, L131–142 | **VERIFIED** for the projection formula and the fixed smooth ramified case. In fact the target must be projective space for a simple source. Section 3 gives a joint version for all slots at once. Isogenies, singular Kummers, rational maps and special inputs require separate hypotheses. The blanket curve-degree inference is not valid. |

## 1. Variable grouping and what the optimization assumes

Use $D_J=2^{O(J\sqrt n)}$, with $1\le J=O(\sqrt{\log n})$. Repeated occurrences of one radix power combine into one affine expression, including the carries from the top ball. There are $s_J\le 2+(gd_{\rm num}+1)/J$ slots. The shell bounds give $|v|,|w|=O(\sqrt{d_{\rm num}} B)$ and $\mathcal A<\sqrt B$ in the notation of conditional.md. Thus even after shifts the grouped coefficients are $O(\operatorname{poly}(n) B^{J+1/2})$. Clearing degrees including binary doubling, the pole shift with its factor $m_0^2$, the one-variable interpolation orders, and scalar bit lengths are all $D_J$. The mark grouping leaves the original $O(\sqrt n)$ lattice variables unchanged.

The auxiliary prime $b$ can have $O(J\sqrt n)$ bits. In the precision tables of Kiltz's [retained source](../../kiltz/fourfold.tex) L3954 and L4027–4034 the old balls give $\log_2 B_*=O(n)$ and the new one adds $O(GJ\sqrt n)=o(n)$. The table count $h'=O(\sqrt{\log n})$ gives $h'\log b=o(n)$. Hence $P_f=O(n)$ and the working numerical precision request is $O(n\sqrt{\log n})$. L83's expression $\log\log(M+b)=O(\log\log n)$ would be false if $b$ there were the CRT prime. The actual short-box bound uses $B_0=n^{O(1)}$ at Kiltz L3516 and L3568–3569. It depends on bit lengths and the precision request, not on the magnitude of the CRT prime. The source HNF and one-dimensional cutoff arguments now charge a fixed polynomial in $D_J$, including working space and the scan overhead. In L92 one has only the cited $v_p(D_w)\le\operatorname{bits}(D_w)\le D_*$ (Kiltz L385 and L3221). The sharper $O(\sqrt n)$ is unsupported and unnecessary.

For a suitable absolute $C$, the resulting **upper** bound is
\[
 \log_2 T\le 2X_n+C J\sqrt n+
              (\sqrt n/J+O(d_{\rm num}/J+1))\log_2\delta,\qquad
 \log_2 S=O(J\sqrt n).
\]
Taking $J=\max(1,\lceil\sqrt{\log_2\delta/C}\rceil)$ gives L86–89 when $G\log(2G)=o(\log n)$. The same estimates above with $J=O(\sqrt{\log n})$ allow L90 as an upper bound with a suitable $C$, without treating the numerical example $\kappa=8$ in the verifier as a proved constant. The widened workspace at that boundary can have a positive $L[1/2]$ coefficient. Any promised initializer must separately fit the desired time and space. A bare “subexponential-time” initializer as in L160 would not suffice.

For Theorem 2B assume injective representation of the $M$ exponents by scalar label vectors. Then $\log_2 W_{\max}\ge n/u-O(1)$, up to the usual convention for an unused zero slot. If one explicitly charges $\delta^u$ independent calls, each costing at least $2^{2X_n} W_{\max}^{2\kappa_1}$, the stated arithmetic-geometric mean inequality follows up to an additive $O(\kappa_1)$ term. Neither an upper bound for the numerical algorithm nor the line bundle degree proves this charge. Under just the maximum of the three costs the obstruction reduces to
\[
       \max(2X_n,\sqrt{2\kappa_1 n\log_2\delta}-O(\kappa_1)).
\]
For example $\kappa_1=1,\ G=(\log_2 n)/2,\ \delta=2^G$ gives the second argument $X_n$. This does not force $\log\delta=o(G)$. With the full factorial and $G\asymp\log n$ even that weaker ledger exceeds the target, provided the listed costs really are incurred.

## 2. Pair rank and a moving-branch calculation

For the frozen real kernel in L114–116, distinct charts have at least one coordinate with different powers $t^{-m_0^2(2\nu_a+1)}$. The possible absolute initial coefficients lie between $1/(G+1)$ and $G+1$. Thus $0<t<1/(G+1)$ separates different charts and the permutations give distinct tuples within each chart. The Gaussian weight gives absolute convergence and the sum of squares is positive by elementary interpolation separating finitely many distinct points. This proves the frozen assertion.

The actual two slots can have different lifts $V_i(t)$ and $V_j(t)$, complex coefficients, and changing forms. Their matrix need not even be symmetric. The frozen $V_b(t)\equiv V_b(0)$ is not established as an actual fiber solution beyond order zero. Likewise the finite-field computation in the verifier uses a bounded box of displacements, a scalar $t=7$, random $\omega$ and off-diagonal factors, and constant initial units. It computes ranks of those truncations. It does not prove ranks of the analytic kernels or of arbitrary reciprocals on the moving family. Stripping the pair's Laurent order changes entries by factors depending on **both** indices and need not preserve rank. Even a dense full-rank edge matrix on every edge of a complete graph does not give an arbitrary contraction lower bound. For example the matrix $J_{\rm ones}+I$ with identical unary weights depends on the histogram of the chosen states alone. Identity edge matrices give an even simpler example with contraction over a single common state. The ordinary primal graph of the all-subset product has treewidth $s-1$.

### 2.1. A full-rank variant with delayed deformation

There is a way to prove the nonvanishing of the full unstripped determinant on a slightly enlarged family of the slices, without having to assume frozen chart roots solve the fiber equations. In (4)–(5) of slice.md replace $t^3$ by $t^{L+3}$, and in the basis and linear interpolations of §5 replace $t$ by $t^{L+1}$, leaving the cusp equations $x_{e_i}-t$ unchanged. Choose
\[
                   L>\delta m_0^2\big((\delta-1)^2+49G+1\big).
\]
All degree bounds remain $V=\exp(\operatorname{poly}(G))$. The equations at $t=1$, the divided constant Jacobian and the generic hyperplane argument remain valid with the larger graph degree bound. For the first $L$ orders the reference is the solution with $c_i=0$ from slice.md §4, $y_i=0$, $\mathsf G=\Pi$, and all-ones $\omega$. There is a real solution with diagonal periods, taking $\beta_{ij}=1$ and solving $x_{e_i}=t$ separately. Uniqueness of the local solution shows this is the reference, and the implicit chart lifts are real and identical between the slots.

For this reference write the unstripped Gram matrix as $E D E^t$ over real Laurent series, with $E_{b,m}=U_b^m$, and diagonal weights of order $m_0^2\|m\|^2$ and positive leading coefficients (including the common inverse of $\gamma$). Cauchy–Binet applies coefficientwise, since the orders grow quadratically in $m$. Restrict $E$ to $m\ge0,\ |m|_1\le\delta-1$. This matrix has a right inverse over the power series ring as a map **from polynomial coefficients to evaluations**. For each $b$ use a product over $b'\ne b$ of factors
\[
               (X_j-U_{b',j})/(U_{b,j}-U_{b',j})
\]
where $j$ separates the leading Laurent monomials. Such a coordinate exists by the chart and permutation description. The denominator order is the minimum of the two orders, both negative, hence the coefficients have nonnegative order. Applying Cauchy–Binet to the right inverse shows that some $\delta$-minor of the restricted $E$ has order at most zero. Since all lowest coefficients of the weighted squared minors are positive, the Gram determinant has order at most $\delta m_0^2(\delta-1)^2$.

Every entry has order at least $-49Gm_0^2$. The delayed deformation agrees through relative order $L$ with the reference series before the Laurent shifts, by the two implicit recursions. Its determinant differs by terms of order greater than $L-49\delta Gm_0^2$, hence remains nonzero. This proves actual generic full rank in the expanded family. It makes no assertion about every real specialization of the original linear path. For the original linear path the next result applies directly.

### 2.2. A genuine large flattening on the original path

Take one permutation per chart, the same permutation in every slot. Write $\nu,\mu\in\{0,1,2,3\}^G$. On every admissible moving cusp of slice.md the lowest Fourier vector of a pair is unique and
\[
                   \operatorname{ord}_t\Omega_{ij}(\nu,\mu)
                       =-m_0^2\|\nu+\mu+\mathbf1\|^2 .
\]
Thus each nonzero entrywise integer power, positive or negative, has rank at least $4^G$ over the Laurent field. For positive powers the minimum-order permutation in its determinant is uniquely the identity, since the assignment maximizes $\sum_\nu\nu\cdot\mu$. For negative powers the minimum is uniquely $\mu=3\mathbf1-\nu$. This follows by completing squares and using that both permutations preserve the coordinate sums and the squared norm sum.

The same argument works on a balanced cut with $k$ slots on each side at prescribed positive weights $w_1,\ldots,w_k$ repeated on both sides, if the code $a=\sum_i w_i\nu_i$ is injective on left chart tuples. Examples are $w_i=4^{i-1}$, or these powers plus a common integer exceeding $4^k-1$. In the latter case reduction modulo the common integer first determines the lower base-four code, unless the common integer is zero, which is the first example. In the cross product $\prod_{i,j}\Omega_{ij}^{-w_iw_j}$ the valuation after removing row and column terms is $2m_0^2 a\cdot b$, where $b$ is the analogous right code. The codes are invariant as a set under $a\mapsto c-a$ with $c=3(\sum_iw_i)\mathbf1$. After further row and column terms the cost is $m_0^2\|a+b-c\|^2$. Its unique optimum pairs each tuple to its complement. The flattening therefore has rank at least $4^{Gk}$.

For this restricted set of branches the original denominator $D^{e_h}$ need not invalidate the argument. For a subset $\epsilon$ of size $j$, set $a_i=\nu_i+\mathbf1/2$. In each coordinate the Fourier order of the unnormalized subset sum is minimized at the nearest integer to $\sum_{i\in\epsilon}a_i$. For odd $j$ the two minimizers in a coordinate give a factor $1+\prod_{i\in\epsilon} V_{i,a}(0)$. Since the same permutation is used throughout, that product is a negative odd power of the fixed integer $a_{\pi(a)}\ge2$, allowing either sign of the exponent. The factor is nonzero. The all-ones initial form and diagonal initial Fourier weights make the leading coefficient the product of these nonzero factors times a unit. In the normalized frames of Kiltz §6 the orders are consequently
\[
        \operatorname{ord}_t(\omega F_\epsilon)
                    =m_0^2 G\,(j^2-2j+(j\bmod2))/4 .
\]
Indeed the singleton corrections are $(2-j)(\|a_i\|^2-G/4)$ and the pair corrections are $\|a_i+a_{i'}\|^2$, canceling the quadratic dependence on the chart labels. For the pair denominator $\omega U_{ii'}$ of Kiltz L821, the order is
\[
 m_0^2\left(2\|a_i\|^2+2\|a_{i'}\|^2-G
                    -\|a_i-a_{i'}\|^2-\|a_i+a_{i'}\|^2\right)=-Gm_0^2 .
\]
The singleton denominator has order zero. For the ternary recursion use the one common denominator formed from the three previous pair-union denominators and the three single-support denominators to power $a_*$, then divide by the displayed contraction in Kiltz L831–835 by cross-multiplication. All these orders depend only on the chosen support tree. Induction gives a chart-independent order of $D$ with nonzero leading coefficient. It need not be zero order.

Thus the rank bound survives the outside clearing for a fixed digit tuple of the stated weight type and **one fixed Fourier vector**, provided the remaining one-slot rows and structural factors are nonzero. The other chart dependence in that Fourier vector is separable, and the selector labels can generically avoid the finitely many initial values. This is a bound on a specified tensor. It does not assume that the example weights occur as a nonzero shell-weight term for every instance. Summation over Fourier vectors can change the leading valuation by minimizing the square in the common Fourier vector. The lower bound cannot simply be assigned to the full summed output. Nor does a large flattening imply that every algorithm needs to materialize it.

## 3. What finite smooth targets really allow

Over $\mathbb C$ fix a smooth connected projective $G$-fold $X$. Suppose $A$ is a very general principally polarized $G$-fold and $f:A\to X$ is a finite surjective morphism. Pullback on rational numerical divisor classes is injective, so $\rho(X)=1$. The Hurwitz equation gives either nonempty ramification and $-K_X$ ample or an étale map and numerically trivial $K_X$. Numerical triviality by itself does not prove triviality.

In the ramified case every finite étale cover of $X$ is Fano, hence has $H^1(\mathcal O)=0$ by Kodaira vanishing. By [Demailly–Hwang–Peternell, Proposition 5.1](https://arxiv.org/pdf/0707.0581#page=7), $X$ is a product of projective spaces, hence **$X\simeq\mathbb P^G$** since $\rho(X)=1$. For an ample generator of its Picard group the degree in the report is exactly $G!N^G$. In fact $N\ge2$ because a principal line has only one section. No nontrivial smooth complete intersection with its primitive hyperplane class, or $\operatorname{Gr}(k,2k)$ for $k\ge2$, provides a competing smooth target. As numerical bounds in isolation, the adjunction budget of L134 permits $2^{G+1}$ for numerically nonpositive canonical class, while a **Fano** complete intersection has the tighter budget $2^G$. The Grassmannian Stirling estimate passes. Strictly less than half of $\log(G!)$ is canceled because the degree is the number of standard Young tableaux of the $k\times k$ square, whose square is strictly less than $G!$ for $k\ge2$ by Robinson–Schensted.

In the étale case $A$ is simple, and a connected Galois closure of the cover is an abelian variety isogenous to $A$. A deck automorphism is a translation followed by a group automorphism $S$. If $S\ne1$, the nonzero endomorphism $1-S$ is an isogeny by simplicity, so the automorphism has a fixed point. A free deck group must act by translations. Thus $X$ is abelian, and $f$ is an isogeny up to translation. For one fixed $A$ there are always such maps, including the identity. A **fixed** $X$ independent of $A$ in a very general family cannot occur here by countability of an isogeny class. This quantifier matters.

### Joint smooth targets, without assuming a product projection

More generally fix a smooth projective $uG$-fold $X$ and use any source $B$ isogenous to $A^u$ for very general simple $A$ of dimension $G$. If $f:B\to X$ is finite surjective, every finite étale cover of $X$ has zero irregularity. Otherwise a connected component of its pullback to $B$ is isogenous to $B$ and maps onto that cover. Composition with the Albanese map would give a nonzero abelian quotient isogenous to $A^r$ for some $r>0$. There are only countably many finite étale covers of the fixed $X$, since its topological fundamental group is finitely generated. Their Albanese varieties exclude at most countably many possible simple isogeny classes. For the very general $A$ under consideration none occur.

Proposition 5.1 cited above therefore applies again. It gives $X=\prod_i\mathbb P^{n_i}$ and, after an isogeny out of $B$, a product of finite maps from abelian factors $B_i$ onto these projective spaces. Each $B_i$ is isogenous to a power $A^{r_i}$ by complete reducibility. Thus $n_i=r_iG$, $\sum r_i=u$. Every such map has degree $n_i!\,\chi(L_i)$ for its ample pullback $L_i$ of a hyperplane. Consequently
\[
                        \deg f\ge\prod_i n_i!\ge (G!)^u .
\]
If $B=A^u$ and the pullback of $\mathcal O(1,\ldots,1)$ is numerically $N$ times the product principal polarization, the multinomial intersection gives the sharper
\[
                  \deg f=N^{uG}\prod_i n_i!\ge(N^G G!)^u.
\]
In particular a **finite joint morphism** to an arbitrary fixed smooth target does not avoid the factorial in this setting.

For $G\ge2$ a Kummer quotient $A/\{\pm1\}$ is singular at the images of the two-torsion, with the local quotient singularity of $-I_G$. The degree-two map to that singular varying target is not prohibited. A further finite map from its $u$-fold product to a fixed smooth target can be composed with the original quotient and is then subject to the preceding bound divided by $2^u$. No analogous conclusion is asserted here for a rational map with base locus, a varying singular target or a special family. In particular the actual pre-deformation intermediate variety is isogenous to $E^G$ and does not meet the simple-source hypothesis. A nonisotrivial curve of inputs need not contain a very general point of the whole moduli space.

### Curves through many marks

For $s\le4^G$ general points are linearly independent under the complete level-four embedding. An integral curve through them has $4\deg_L C\ge s-1$, since its projective span has dimension at most its degree. This verifies the linear estimate in the particular large-genus, general-point regime of L140. It fails for unrestricted $s$ at fixed $G$: on an abelian surface, divisors in $|kL|$ have $k^2$ sections and degree $2k$, so a curve through $s$ general points is available at $k$ of order $\sqrt s$. For integral examples take $s$ independent conditions on a general smooth member and vary, or use the incidence argument below. Even in the first regime a degree estimate for the given embedding does not by itself lower-bound gonality or arbitrary rational-map degree. The actual slots are special multiples, not independent general points.

For the surface incidence argument choose $k\ge3$ with $k^2>s+1$. For a smooth integral $C\in|kL|$, the restriction of sections has dimension $k^2-1$ by the kernel consisting of the defining section. Choose $s$ distinct points on $C$ evaluating independently in that restricted space, successively avoiding zeros of a nonzero remaining section. Independence is open in the ambient $s$-fold product. Over that open set the linear system through the points is a projective bundle. Smooth integral members form an open subset containing the chosen example. Its image under the open projective-bundle projection contains a nonempty open set. This proves the general-point assertion.

## 4. Tests and accounting boundaries

The independent script verifies 900 exact digit regroupings, 924 node sets with norm-based skipping, 16,380 leading parity orders and three assignment matrices giving ranks $64,256,16$ by unique minima. It checks 1,270 product-degree inequalities and 23 square-tableau estimates. It also evaluates two exact complete-graph examples with full-rank edges that contract by elementary formulas. These finite RAM checks do not compute the universal cleared trace or prove the external geometric classification.

