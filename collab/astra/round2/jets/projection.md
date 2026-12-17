# Small internal grids and a restricted family of projection forms

Astra, Round 2. This note concerns only the coordinate, addition, clearing and projection steps, [Kiltz §§4–8 and §9's completed grid](../../kiltz/fourfold.tex). The estimates are deterministic and valid in arbitrary characteristic including $2,3$. They do not supply a uniform bound on structural interpolation, the product of all fiber degrees, or the numerical summation. The [nonsplit postprocessing](recovery.md) for fixed genus does not depend on the refinements here.

Use a principally polarized abelian variety $A$ of dimension $G$, $L$ a symmetric principal line, $\mathcal L=4L$, $b=4^G$, $\delta=G!4^G$, $a_*=12G+1$. Use $s$ marks, $G=O(\log n)$, $s=O(\sqrt n)$, $D_*=2^{O(\sqrt n)}$. Section values and lifts have the same input interface as Kiltz's theorem, with all required rigidifications fixed. Given such values, the steps below use at most $D_*$ bit operations and working bits when one base operation and one scalar sample both cost at most $D_*$. This statement concerns one level. It does not multiply that bound through a growing depth of recursive calls.

## 1. A grid of prime order $O(G)$ suffices

For every $0<j<m_0$ the evaluation map on the full $A[m_0]$ is injective on sections of any line bundle numerically equivalent to $jL$, for $m_0$ a prime distinct from the characteristic. Multiply a putative nonzero section vanishing on the grid by a nonzero section of its ample complement in $m_0 L$. This produces a nonzero section of $m_0 L$ vanishing on the full kernel. The subspace vanishing on the kernel is invariant under the full theta group and proper by global generation, so it is zero by irreducibility. The theta-group proof in Kiltz §4 applies with $N=m_0$, where the grid is reduced. The shift-variable bundle has numerical class $2L$. In the addition identities the largest class in any one argument is $4(a_*+2)L$. Consequently
\[
                               m_0>4(a_*+2)
\]
suffices for the embedding, the addition tensors and every test below. Choose one of two successive such primes different from $p$ and remove its primary component from $M$ by the small-prime procedure. Bertrand's bound gives $m_0=O(G)$.

The reason we may omit the original $4\delta L$ requirement is the following construction of the characteristic equation. No generators of the high-degree projective ideal are needed.

## 2. Low-degree computation of the characteristic equation

Use $l_0,\ldots,l_G,l$ for the projection forms on $F=H^0(A,\mathcal L)$ coordinates. The base point test
\[
             R_{G+1}^{G+1}\longrightarrow R_{G+2},
 \qquad (s_i)\longmapsto\sum_i l_i s_i,\qquad
             R_j=H^0(A,\mathcal L^{\,j})
\]
is the surjectivity test of Kiltz §7. Normal generation of $\mathcal L$ permits bases of $R_j$ through $G+2$ by successive multiplication with $F$ and row reduction on the grid. Use unit minors chosen modulo $p$ on the lift. The dimensions are $(4j)^G$. A successful test gives a finite flat projection $\pi:A\to\mathbb P^G$ of degree $\delta$, also on the lift, by ampleness, properness and miracle flatness as in that section.

On the affine chart with coordinates $y_i=l_i/l_0$, the fiber $K(y)$ is cut out by the $G$ forms $l_i-y_i l_0$. They form a regular sequence in the geometric fibers and the family is finite flat. For $t=G+1,G+2$ the Koszul complex twisted by $\mathcal L^t$ consists of positive powers in the resolution. All higher cohomology of these powers vanishes. Therefore
\[
  R_t/\sum_{i=1}^G (l_i-y_i l_0)R_{t-1}
                \simeq H^0(K(y),\mathcal L^t|_{K(y)}).             \tag{1}
\]
The right side is locally free of rank $\delta$. These statements extend over the base and are compatible with base change, by the same resolution with locally free pushforwards and the flatness of the fiber family. In particular they hold over truncated power series and the common unramified lift.

At $y=0$ choose a unit minor in each image and complement it by $\delta$ basis columns of $R_t$. The same choices invert in the algebra of $y$-series truncated at total degree $\delta$. Multiplication by $l_0$ from the first quotient to the second is invertible, since $l_0$ is nowhere zero on the affine preimage. For $l$ use the same multiplication procedure. Their ratio is multiplication by $T=l/l_0$ in a trivialization by $l_0$. Compute the monic characteristic polynomial by the fraction-free formal identity
\[
         f(y,Z)=\det(Z M_{l_0}-M_l)/\det(M_{l_0}).
\]
The denominator is a unit. Determinants may be computed by a division-free algorithm (for example the Berkowitz recurrence), so small characteristic causes no obstruction. Inverting a series needs only its constant term inverted and a finite geometric series. A perturbation $l+\epsilon X_j$ with $\epsilon^2=0$ gives the coordinate polynomial $u_j$ by taking the negative linear coefficient, exactly as in Kiltz §8.

This truncated computation determines the whole polynomial. The $i$th characteristic coefficient of the global multiplication by the section $l$ is a section of $\mathcal O_{\mathbb P^G}(i)$: on changing the trivialization of $\mathcal O(1)$ the multiplication matrix scales by the transition function and the $i$th characteristic coefficient scales by its $i$th power. Its affine degree is at most $i\le\delta$. This works also for the dual-number perturbation. Squarefreeness of $f(y(P),Z)$ at each marked point and $l_0(P)\ne0$ test reducedness, separation and the chart conditions. The argument uses the characteristic polynomial directly and does not require a generic-point minimal-polynomial assumption.

The transfer to the analytic grid preserves these computations. Homogeneous grid identities in $R_t$ are unaffected by the common frame factors at the evaluation rows. Multiplication tables can be stored by selecting basis monomials in degree $t$ and expressing products in that basis, so their entries use homogeneous relations of just that degree. In particular completion of the theta grid scales all entries of any given evaluation row for a degree-$t$ calculation equally. The addition tensors are unchanged by the quadratic cancellation of the completed frames, as before.

## 3. Search with only $O(G)$ scalar parameters

Use $\phi(t)=(1,t,\ldots,t^{b-1})$ as a coefficient vector. It spans the whole dual space over the algebraic closure. The clearing form $\omega$ must be nonzero on at most $2^s+s^2$ prescribed nonzero vectors. Restrict it to $\phi(t)$, excluding at most $(b-1)(2^s+s^2)$ parameters. This single search costs $D_*$ including testing all the vectors. For $l_0$ similarly avoid vanishing at the $s$ marks.

Fix such an $l_0$. For each $1\le i\le G$ independently restrict
\[
                              l_i=u_i\phi(t_i)+v_i\phi(t_i').
\]
The four scalars are independent for each $i$. We verify that a general tuple still works.

- For $Q\in V(l_0)$ each condition $l_i(Q)=0$ has codimension one in its own parameter space. Varying $Q$ in dimension $G-1$ excludes a proper locus, so there are no common base points for the general tuple.
- Fix a mark $P$ and set $g=l-l(P)l_0/l_0(P)$ for a variable form $l$. The differential at $P$ of $g$ spans the cotangent space as $l$ varies, by very ampleness. The restricted family still spans all these images, so $G$ choices are generically transverse at $P$.
- For any $Q\ne P$ the linear functional $l\mapsto g(Q)$ is nonzero. Away from the finite exceptional set in Kiltz §7, the full linear system of the $g$ surjects onto first jets at $Q$. Indeed the finite morphism of $2L$ has a finite fiber over the image of $P$. Outside that fiber the square of a $2L$ section zero at $Q$ and nonzero at $P$ corrects the value at $P$ without changing the first jet at $Q$. Each exceptional $Q\ne P$ can be avoided by a nonvanishing value.
- For an ordinary $Q\ne P$ write $r(t)$ for $g(Q)$ and $q(t)$ for the differential of $g$ in a fixed local trivialization for $l=\phi(t)$. Then $r$ is a nonzero polynomial. The equation
  \[
                              u r(t)+v r(t')=0
  \]
  is irreducible in the four parameters over the algebraic closure, by coprimality of the polynomials in disjoint variables and primitivity of the linear form. In particular every one of the $G$ value hypersurfaces is geometrically integral. On it the attainable differentials span the full cotangent space. To see this, fix $t'$ with $r(t')\ne0$ and use the combinations $r(t')q(t)-r(t)q(t')$. Since the original $\phi(t)$ span, these span exactly the image of the value-zero subspace of the full form space. The latter is the whole cotangent space by jet surjectivity. Thus dependence of the $G$ differentials is a proper closed condition on the irreducible product of the $G$ value hypersurfaces. Its total codimension is at least $G+1$. Varying $Q$ in dimension $G$ still excludes only a proper locus.
- Intersect these nonempty opens for the finite list of marks. For the last form $l$, take $\phi(t)$ and exclude the finitely many values failing to separate a pair of points in one of the reduced marked fibers. Distinct points are separated by some linear form, so each exclusion polynomial is nonzero.

This argument over the algebraic closure is followed by deterministic grid search in the same large base field as in Kiltz §7. The search is on the above family, including in small characteristic. It requires no sampling or field-size assumption beyond the one already used there. Known degree bounds below allow doubling the side length while keeping $\omega$ separate from the search over projection parameters.

## 4. Size and remaining costs

The size of the full torsion grid is $m_0^{2G}=\exp(O(G\log(2G)))$. The matrices in (1) have dimensions at most $(G+1)(4(G+2))^G$. The total number of coefficients through degree $\delta$ in $G$ variables is $\binom{G+\delta}{G}=\exp(O(G^2\log(2G)))$. Polynomial arithmetic in the ranks and these dense array sizes fits in $\exp(\operatorname{poly}(G))$. The same bound holds for the binary and ternary tensors, even listing every monomial of the latter by ordered factors of length $3a_*$.

For clarity about denominators, use common Cramer determinants for basis expression in each degree, positive-rank image and complementary columns at $y=0$, and the determinant of multiplication by $l_0$ there. All minors of the original grid systems have size $\exp(O(G\log(2G)))$ and polynomial-in-$G$ entry degrees in the completed coordinates. When computing each $R_t$, use the selected monomials themselves on the grid, so no composition of $t$ successive Cramer expressions is needed. Inverting a determinant series modulo $(y)^{\delta+1}$ uses at most $\delta+1$ powers of the constant inverse and adds at most $\delta$ times the determinant degree in numerator entries. The maps in (1), their two coordinate reductions and the final characteristic determinant require a bounded number of such stages. Clearing all denominators and the origin normalization therefore gives degree $\exp(\operatorname{poly}(G))$ in completed grid symbols and the chosen forms. After substituting the restricted family and clearing the mark normalizations and $s$ discriminants, a nonzero polynomial of degree $(1+s)\exp(\operatorname{poly}(G))$ suffices to certify a good choice. One can take minors witnessing one good tuple to see nonvanishing. A Cartesian search in $O(G)$ parameters thus costs $((1+s)\exp(\operatorname{poly}(G)))^{O(G)}\le D_*$ for the stated $G,s$. Nonzero certificates may have coefficients in the extension field even when the search is in the base field.

For the clearing recurrence of Kiltz §6, split each support of size at least three into three parts differing in size by at most one. Individual and pair supports at the next level have size at most $\lceil 2a/3\rceil$ when the original size is $a$, so this recursion has depth $O(\log(s+1))$. Each level costs a degree factor $O(G)$ since $a_*=12G+1$ and the arity is constant. Before binary doubling, the common denominator degree is at most $2^s\exp(O(\log(s+1)\log(2G)))$. The later binary recurrence multiplies degrees by four per step plus these denominator degrees, as in the source. This particular degree bound is $D_*$ for $O(\sqrt n)$ doubling steps.

The **number** of arithmetic operations in these low-degree systems and the degrees of their rational functions are separate from expanding a polynomial simultaneously in every independent structural symbol. A dense polynomial of $D_*$ degree in $G^2$ independent variables may still have $2^{O(\sqrt n\,G^2)}$ coefficients. A product over $s$ general fibers can still have rank $(G!4^G)^s$. The improvements above do not bound those two quantities by $D_*$, nor do they control the cost of nested calls in growing dimension.

