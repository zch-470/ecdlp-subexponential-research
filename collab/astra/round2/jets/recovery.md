# Nonsplit quotients from small torsion, and a rational Pfister initializer

Astra, Round 2. Candidate for adversarial audit. The main conclusions are an unconditional **postprocessing** theorem given coherent section values, and a conditional deterministic fixed-genus reduction. The latter assumes the coherent summation theorem and numerical routines of [Kiltz, Hexagon 2612.03048v1](https://hexagonmath.org/2612.03048v1), with the fixed-genus substitutions in [genus8.md](../../jets/genus8.md). No uniform growing-genus summation bound is assumed in the postprocessing theorem.

## 1. Statements and accounting

Work over a nonsingular long Weierstrass curve $E/\mathbb F_q$ of arbitrary characteristic $p$, including $2,3$. Use $n=3+\lceil\log_2 q\rceil$, $X=\sqrt{n\log_2 n}$, $D_*=2^{O(\sqrt n)}$. Let $1<M<2^n$ be an odd annihilator coprime to $p$, $P\ne O$, $m=\operatorname{ord}(P)\mid M$, $c=M/m$, $Q=[x]P$. The membership promise will be removed below. No factorization of $M$ or value of $m$ is needed. Use geometric dimension $G=2h\ge4$ with $h$ even.

1. **Initializer.** Given $t$ modular squares with sum $-1\bmod M$, one can deterministically initialize an isotropic pencil at $G=\max(4,2^{\lceil\log_2(t+1)\rceil})$ in $\operatorname{poly}(G,n)$ bit time and space. Greedy squares always suffice with $G=O(\log n)$. This construction is rational on each unit chart. The bilinear Hurwitz–Radon bound does not apply.
2. **Postprocessing.** Suppose the final quotient in §3 supplies coherent values of its nonzero principal section on the small torsion labels specified there. Given their values, one can recover $m,x$ deterministically by $n^{O(G)}$ bit operations and bits of space for $G=O(\log n)$, including at most $n^{O(G)}$ section requests. All probe orders are polynomial in $n$ and only two auxiliary generators of $E$ are needed per probe. We first strip the primes up to $2G^2$ from the annihilator. No condition on the CM field, the geometric endomorphism ring, or the isometry class of the resulting odd unimodular lattice is required. This is an arithmetic and geometric reduction with a specified value interface, independent of the algorithm producing those values.
3. **Fixed genus.** For fixed $G$, given the input pencil or the above squares, the coherent summation lemmas imply deterministic single-tape bit time $2^{(2+o(1))X}$ and $D_*$ bits, for all curves above. In particular **eight modular squares suffice at genus 16**, including nonsplit rank-16 lattices. Any fixed number of supplied squares has the same conditional asymptotic bound, with constants depending on that number. One can use the sharper rank-eight recovery of genus8.md when applicable.
4. **Growing genus.** The initializer and postprocessing cost $\exp(O(\log^2 n))$ for general inputs via greedy squares. No bound of this size is asserted for the individual coherent sums. Even $2^{O(\sqrt n)}$ recursive requests at each of $\Theta(\log n)$ levels would give an upper bound with an extra $2^{O(\sqrt n\log n)}$ factor, too large. There are also high-dimensional fiber and structural interpolation costs. The [projection note](projection.md) treats two of the ancillary costs.

All bit costs here concern deterministic exact arithmetic. Scanning the entire working tape for each operation squares the postprocessing bound at worst, still $n^{O(G)}$. For a single fixed-genus coherent call with the assumed $D_*$ workspace it changes time by at most $D_*$.

## 2. A rational negative similarity and the pencil

Write $R=\mathbb Z/M$. Include a leading $1$ among the given coordinates and pad by zeros to length $G$. Their total squared norm is zero over $R$. Start with any partition into equal halves. If the first norm is zero, try one swap across the partition at a time, always from the original partition. If all such norms vanished, all squared coordinates would coincide with $1$ and $h$ would vanish in $R$. This is impossible because $h$ is a power of two. Thus we obtain a nonzero norm $a$ and opposite norm $-a$. Every nonzero nonunit needed below gives a proper gcd split.

For a dyadic list of length $d$ and norm $b$, construct a square matrix $C$ of size $d$ with $CC^t=C^tC=bI_d$. For a zero norm return the zero matrix. For a singleton use its entry. Let $A,B$ be the matrices from the halves, with norms $b_1,b_2$. If one norm vanishes, duplicate the other block on the diagonal. Otherwise both norms are units, and use
\[
 C=\begin{pmatrix}A&B\\-B^t&(B^{-1}AB)^t\end{pmatrix}.
\]
Indeed the off-diagonal product is $-AB+B(B^{-1}AB)=0$, and conjugating by a similarity preserves the similarity multiplier. We only use the diagonal construction or this formula at a unit parent norm. At the **top** use the two half-matrices of norms $a,-a$ and return $R_0=AB^{-1}$. Then
\[
                          R_0 R_0^t=-I_h .
\]
The input vector need not be a specified column of a returned matrix. This is why isotropic sublists cause no difficulty.

On encountering a proper split $d=\gcd(b,M)$, remove all primes of $d$ from $M/d$ by repeated gcd division, calling the remaining coprime part $e$. Recurse on $d$ and on $e>1$ with the original supplied coordinates. On $s=d$ extend the answer to $\gcd(s^2,M/e)$ by reducing
\[
 R'_0=\left(I+\tfrac12(I+R_0R_0^t)\right)R_0 .
\]
The new error $I+R'_0(R'_0)^t$ is divisible entrywise by $s^2$ in the ring with 2 inverted. Repeat until the modulus is $M/e$ and use CRT. The child moduli have product at most the parent. There are $O(\log M)$ leaves and each path has length $O(\log M)$. Matrix inversion uses the transpose divided by the norm. This proves the deterministic bound without a factoring assumption.

Greedily subtracting the largest square from $M-1$ sends a positive remainder $u$ to a remainder below $2\sqrt u$. Write $j=\lceil\log_2 n\rceil\ge1$. After $j-1$ steps any positive remainder has binary logarithm below $2+2^{1-j}n\le4$. Thus it is at most 15, and after the next step it is at most 6. At most three further steps suffice. The intermediate upper bound 7 alone would require allowing four further steps. This gives the stated logarithmic genus. With an explicit eight-square modular representation one could also use octonion multiplication.

For any even $h$ and negative similarity $R_0$ define row lists
\[
 e=(I_h\mid R_0),\qquad d=(I_h\mid -R_0)/2,\qquad
 f=S d,\qquad u_i(X)=e_i+Xf_i
\]
where $S$ is block diagonal with blocks $\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. In the hyperbolic basis $(e,d)$ both halves are isotropic and $e_i\cdot d_j=\mathbf1_{i=j}$. Modulo every divisor $m$ of $M$ the row span $V_x$ of $u_i(x)$ is a split maximal isotropic summand equal to its orthogonal. Every prefix span $W_b$ is split. The class of $f_1$ in the quotient by $V_x$ is primitive over $\mathbb Z/m$, by its coordinates in this basis. For labels $j_i$ the two vectors $\alpha=\sum j_i e_i$, $\beta=\sum j_i f_i$ have
$\alpha^2=\beta^2=\alpha\cdot\beta=0\bmod M$. These identities permit the three common multipliers of the joint net formula in Kiltz §23.2.

## 3. What the section values describe

The first part recalls the composition input to the new recovery theorem. It also fixes the unknown scalar and the polarization class in the nonsplit setting. Let $H=\langle P\rangle$, $\eta:E\to E'=E/H$, let $D'$ complete $P$ to a basis of $E[m]$, and choose $[m]\widetilde P=P$. Write $L_E=\mathcal O_E([O])$. For $W_b$ the first $b$ rows, the partial quotient has kernel
\[
 K_b=H^G+D' W_b^\perp+\widetilde P W_b .
\]
The first two summands together have size $m^{2G-b}$ and the last increases the size by $m^b$, by applying $[m]$. Kiltz §§16–19 give the compatible splitting of $([m]^*L_E)^{\boxtimes G}$ and nonvanishing of the partial trace section, with the composite-order extension in [genus8.md §5](../../jets/genus8.md#5-coherent-sums-with-four-directions). The proof uses $m$ odd and prime to $p$, the perfect commutator on $E[m^2]$ and the direct summand descriptions above. Principal degree follows from $m^{4G}/|K_b|^2=1$. Neither this calculation nor the joint frame comparison uses a product splitting of the polarization. At the final step $W_h=V_x$.

Write
\[
 \Lambda=\{z\in\mathbb Z^G:z\bmod m\in V_x\},\qquad
 A A^t=mB,\qquad J=B^{-1},
\]
where the rows of $A$ are any integral basis of $\Lambda$. Thus $|\det A|=m^{G/2}$ and $B$ is positive integral unimodular, since all pairings in $\Lambda$ lie in $m\mathbb Z$. The **underlying abelian variety** of the final quotient is
\[
                        Y=E'^G,\qquad
                   \pi=\eta^{\times G}\circ A .
\]
Indeed the displayed map kills all three parts of $K_h$, using $A V_x=0\bmod m$ on column representatives. Its degree is $m^G(\det A)^2=m^{2G}$ and it is separable. The numerical class of the descended principal line $L$ on $Y$ is represented by $J$ relative to the product principal polarization. Pullback gives $m A^t J A=m^2 I$, the numerical class of the original bundle. Pullback by an isogeny is injective on numerical classes over $\mathbb Q$. The integral symmetric matrix $J$ defines a class by products of coordinate pullbacks and pairwise addition pullbacks, even when there are extra endomorphisms. A positive definite such matrix is ample by rational diagonalization and clearing denominators via an isogeny. We do not presume a particular symmetric representative of the descended bundle or a theta divisor made of hyperplanes.

For the actual algorithm at annihilator $M$, choose lifts as in [the composite composition argument](../../factor/composition.md) or genus8.md §5, with $[c]\widetilde P_M=\widetilde P$. The normalized $M$-translation on the pullback along $[c]$ is the pullback of the $m$-translation, by inversion and the prescribed $M$th power. Its net on the section is periodic modulo $m$. Each of the $h$ partial sums over $M$ supplies the unit $c$, and each step doubles the marks. In particular the **interface used in the sequel** is a nonzero principal section $\theta$ of $L$, evaluated with a single coherent frame on the free list of $2G$ small marks, at points
\[
                          [2^h c]\,\pi(Z)
\]
for arbitrary integer labels $Z$ on that list. A common factor $c^h$ can be included in the section. These marks place a basis of $E[t]$ in the individual coordinates of $E^G$, for a probe order $t$ prime to $2pM$. Integer labels retain their frame information even when geometric points coincide. All subsequent arguments only require these values on the special fiber.

Choose a grid prime $m_0>4$ prime to $pM$ and distinct probe primes $s,s_0$ avoiding $2pM m_0$. For a single probe use $t=m_0s$ and for a mixed probe use $t=m_0 s_0s$. If the summation engine uses a larger permissible $m_0$, the same grid can be used. The images of the grid generators form a basis of $Y[m_0]$ by the coprimality conditions. For a nonzero column $z\bmod s$, varying $T$ over **all** of $E[s]$ produces exactly the subgroup
\[
         \Gamma_{z,s}=(Az) E'[s]\quad\text{of order }s^2 .
\]
The scalar $2^hc$ and $\eta$ are isomorphisms on this torsion. This full two-generator test is essential below. It avoids exceptions for elliptic subgroups with nonintegral endomorphism directions. The mixed probe gives $\Gamma_{z_0,s_0}+\Gamma_{z,s}$.

## 4. Obtaining ranks on the finite subgroups

Use the complete embedding by $F=4L$ in additive notation. For each grid triple $a,b,c'$ take the product of four values
\[
        \theta(y+a)\theta(y+b)\theta(y+c')\theta(y-a-b-c').
\]
Use the negative of the **sum of the integer labels** for the last shift. By the cube identity the result is a section of $F$ evaluated at $y$ up to a nonzero factor depending on the column (the shifts) and a common row factor (the frame at $y$). Such row and column scalings preserve the ranks below. Over the algebraic closure the products with unrestricted shifts span $H^0(Y,F)$ by the full theta-group argument of [Kiltz §4, lines 565–620](../../kiltz/fourfold.tex), including the group scheme at $p=2$.

Here is a useful grid bound. For any line bundle $N\equiv jL$, $0<j<m_0$, evaluation on $Y[m_0]$ is injective. Otherwise multiply a nonzero section vanishing on the grid by a nonzero section of $m_0 L-N$, which is ample and has sections by Riemann–Roch. The product is nonzero and vanishes on the grid. This is impossible since the kernel of restriction of $H^0(Y,m_0L)$ is stable under the whole theta group, this representation is irreducible, and $m_0 L$ is globally generated. Here $m_0\ne p$, so the kernel scheme of the polarization is precisely the reduced grid. Global generation also follows directly from products of translates with total shift zero. In each shift variable the bundle of the fourfold product has numerical class $2L$. Applying the grid bound successively in the three shifts shows that the grid products suffice.

For a finite subgroup $\Gamma$ let $h_\Gamma(k)$ be the rank of the restrictions of degree-$k$ homogeneous polynomials in these coordinates. Compute it by starting with the constant column and repeatedly taking the span of coordinatewise products of the last basis with the original columns. After each step retain only an independent basis of at most $|\Gamma|$ columns. This avoids enumerating all monomials. The answer is unchanged by any admissible choices of frames and torsion bases. All field extensions for this linear algebra can be performed by the finite étale algebra construction of Kiltz §23.4. The algebra of pairs of nonzero $t$-torsion points has rank at most $(t^2-1)^2$ over $\mathbb F_q$. Restrict to basis pairs, and if a later pivot or chart choice splits the algebra, keep one nonempty component set and restart the entire probe. The rank strictly decreases. No general deterministic field factoring routine is presumed.

## 5. Uniformly short bases and a second moment

The Euclidean lattice $\mathcal A=m^{-1/2}\Lambda$ is integral unimodular, hence self-dual. Write $\Theta(t)=\sum_{a\in\mathcal A}e^{-\pi t\|a\|^2}$. For any vector $v$, differentiating the Gaussian Poisson formula at $I$ in direction $vv^t$ gives
\[
 \sum_{a\in\mathcal A}(a\cdot v)^2 e^{-\pi\|a\|^2}
                       =\Theta(1)\|v\|^2/(4\pi).
\]
Indeed differentiating $\det(U)^{-1/2}$ contributes $-\Theta(1)\|v\|^2/2$, while the derivative through $U^{-1}$ is the negative of the left derivative. For $\|a\|^2>2G$ the tail is bounded above by
\[
 \|v\|^2\,2G e^{-\pi G}\Theta(1/2)
 \le \|v\|^2\, 2G e^{-\pi G}2^{G/2}\Theta(1)
 <\Theta(1)\|v\|^2/(8\pi)
\]
for $G\ge4$ and $v\ne0$. Thus vectors of squared length at most $2G$ span the real space. Choose independent such vectors $v_1,\ldots,v_G$. In the saturated flag $\mathcal A_i=\mathcal A\cap\langle v_1,\ldots,v_i\rangle_\mathbb R$, choose a generator of each infinite cyclic quotient $\mathcal A_i/\mathcal A_{i-1}$. Its perpendicular component to the previous span has length at most $\|v_i\|$. Subtract integer multiples of $v_{i-1},\ldots,v_1$ in descending order, rounding its coefficients in their orthogonal Gram–Schmidt directions. This leaves each coefficient at most $1/2$ in absolute value. These adjusted generators give an integral basis of squared lengths bounded by $2G(1+(G-1)/4)\le d_0$, where
\[
                              d_0=2G^2.
\]
Choose the hidden row basis $A$ accordingly, so $B_{ii}\le d_0$. The proof uses this basis for estimates. The computation does not know it.

Writing the second moment for $a=b^t A/\sqrt m$ and $v=\sqrt m A^{-1}w$, one obtains the further consequence
\[
 w^tJw\ \le\ 8\pi\max_{b\in\mathbb Z^G,\ b^t B b\le 2G}|b^t w|^2. \tag{1}
\]
This is what lets the small-prime test work without a height bound on entries of the inverse Gram matrix.

## 6. A polynomial-size probe detects exactly the short elliptic directions

Use the following intentionally loose polynomial bounds.
\[
 \ell=4d_0,\quad R=(G+1)^2d_0,\quad r=4(\ell+1)(R+d_0),\quad
 k=r(R+d_0),\quad H_0=\lceil\sqrt{2r}\rceil,\quad S_0=1024 k H_0^6 .
\]
Take a probe prime $s>S_0$ as above. For $v=Az\ne0\bmod s$ we claim
\[
 h_{vE'[s]}(k)\le k\ell
 \quad\Longleftrightarrow\quad
 v\propto w\bmod s\ \text{for a primitive }w\in\mathbb Z^G,\quad
                                w^tJw\le d_0.                     \tag{2}
\]
Here proportionality is projective over $\mathbb F_s$. For any primitive integral column $w$, the map $w:E'\to Y$ is a closed embedding since an integral left inverse exists. The restriction of $L$ has degree $d=w^tJw$. The reverse implication of (2) follows from Riemann–Roch on $wE'$.

### 6.1. Force short rational ratios on every bounded projection

Assume the rank bound and choose $j$ with $v_j\ne0$. For each integral $b$ with $b^t B b\le R$ write $p_b:Y\to E'$ for the corresponding linear combination, and $p_j$ for the $j$th projection. Consider the product map $f=(p_j,p_b):Y\to E'^2$. For $D_E=[O]$ put $U=\operatorname{pr}_1^*D_E+\operatorname{pr}_2^*D_E$. The bundle $kF-f^*(rU)$ is a square of an ample bundle. In fact
\[
 b b^t\preceq(b^t B b)J,\qquad
 4kJ-r(e_j^{\rm std}(e_j^{\rm std})^t+b b^t)
                  \succeq (4k-r(R+d_0))J>0 .
\]
The inequalities follow from Cauchy–Schwarz and $B=J^{-1}$. Both coefficients are even. The square of any ample line bundle is globally generated by products of opposite translates. Over the algebraic closure choose a section of the difference bundle nonzero at every point of $vE'[s]$.

Pull back all $r^2$ independent sections of $rU$ and multiply by this section. By normal generation of $F$ in arbitrary characteristic, as used in Kiltz §4 and [Caucci, Corollary 1.2](https://arxiv.org/pdf/1902.07774), they are restrictions of homogeneous polynomials of degree $k$. Since $r^2>k\ell$, a **nonzero** section on $E'^2$ vanishes on
\[
                \Delta=(1,\lambda)E'[s],\qquad
                   \lambda=b^t v/v_j\bmod s .
\]
This holds even if $f$ has rank one or zero on one coordinate.

By pigeonholing the residues $a-\lambda t$ for $0\le a,t\le\lceil\sqrt s\rceil$, take a nonzero difference with $a=\lambda t\bmod s$. Necessarily $t\ne0\bmod s$. Divide by the gcd and take $t>0$. The primitive line $(t,a)E'$ contains $\Delta$ with $s^2$ distinct points. The restriction of a divisor of class $rU$ to the line has degree $r(t^2+a^2)\le 2r\lceil\sqrt s\rceil^2<s^2$. Thus the divisor contains the entire line. Intersecting the divisor with $U$ gives
\[
                    t^2+a^2\le r U^2=2r.
\]
Consequently $\lambda$ has a unique reduced rational representative $\rho_b$ of numerator and denominator bounded by $H_0$, denominator positive. Uniqueness follows by cross multiplication and $s>2H_0^2$. A cyclic test on only $s$ points would not justify the strict degree comparison.

### 6.2. Control the simultaneous denominator and the full degree

Set $\rho_i=\rho_{e_i^{\rm std}}$, so $\rho_j=1$. Three fractions of height at most $H_0$ satisfying an additive relation modulo $s$ satisfy it over $\mathbb Q$, since the cleared numerator has absolute value at most $3H_0^3<s$. Every subset sum of the $\rho_i$ has height at most $H_0$. Indeed all the indicator vectors of partial subsets have $B$-norm at most $G\sqrt{d_0}$, so we can use the representatives above and exact addition one step at a time.

Let $D$ be the lcm of the denominators of the $\rho_i$. For a uniform random subset, each prime power exactly dividing $D$ survives in the reduced denominator of its subset sum with probability at least $1/2$. Condition on all choices except one index $i$ for which $D\rho_i$ is nonzero modulo that prime. At most one of the two choices gives zero modulo the prime. The expected log denominator is thus at least $(\log D)/2$ and at most $\log H_0$. This proves $D\le H_0^2$. The argument is existential and the algorithm uses no random bits. The column $w=D\rho$ is integral and primitive because $\rho_j=1$ and $D$ is minimal.

For every integral $b$ with $b^t B b\le2G$ one also has $b^t\rho=\rho_b$ over $\mathbb Q$. Follow the segment $u b$, $0\le u\le1$, rounding each coordinate toward zero. At simultaneous jumps change the coordinates one by one. Every node differs from a point on the segment by at most one in each coordinate, hence has $B$-norm at most $\sqrt{2G}+G\sqrt{d_0}\le\sqrt R$. Every step adds or subtracts one coordinate, so the same exact three-fraction argument proves the claim. This path is used only in the proof. The algorithm need not list its potentially many steps.

Equation (1) now gives
\[
                          d=w^tJw\le8\pi H_0^6.                  \tag{3}
\]
Moreover $v\propto w\bmod s$, since $s> D$. Thus $vE'[s]$ lies on the integral elliptic line $C=w E'$ with a polynomial bound on its degree.

### 6.3. Sharpen to the exact cutoff

The curve $C$ has degree $D_C=4d$ in the complete embedding by $F$. Since $s^2>kD_C$ by (3), restriction of the degree-$k$ coordinate space of $C$ to the test subgroup is injective. Write $h_C(i)$ for the Hilbert function of this embedded integral curve. A general hyperplane meets it in $D_C$ distinct points. This follows by avoiding tangent hyperplanes, whose incidence has dimension strictly below the dual projective dimension. Multiplication by the defining linear form is injective on the homogeneous coordinate ring. The successive differences $h_C(i)-h_C(i-1)$ therefore dominate the degree-$i$ Hilbert function of those points. For any $a\le\min(i+1,D_C)$ of the points, products of $a-1$ linear forms separate them, padding by a form nonvanishing at the selected points. Thus
\[
 h_\Gamma(k)=h_C(k)\ge\sum_{i=0}^k\min(D_C,i+1).
\]
If $d>d_0$ then $D_C\ge\ell+4$ and the right side is at least $(k+1)(\ell+4)-(\ell+4)(\ell+3)/2>k\ell$. This contradicts the rank bound and proves (2).

### 6.4. Mixed tests

For two accepted rays at distinct primes $s_0,s$, let their corresponding lines be $C_0,C$. If equal, their sum subgroup still has rank at most $k\ell$. Otherwise every degree-$k$ equation vanishing on the sum subgroup vanishes first on each translate of $C$ by the first subgroup, since $s^2>4kd_0$. Varying along $C$ and using $s_0^2>4kd_0$ then gives vanishing on $C_0+C$, an abelian surface. Its coordinate ratios on any nonempty affine chart generate a field of transcendence degree two, so two are algebraically independent. Their monomials of total degree at most $k$ are independent, giving rank at least $\binom{k+2}2>k\ell$. Hence the mixed test is exact.

## 7. Recovering the order, the lattice directions and the logarithm

The primitive $w$ in (2) are unique up to sign for each accepted ray. Indeed $\|w\|^2\le\lambda_{\max}(B)d_0\le Gd_0^2<s$, so a minor witnessing two distinct rational lines has absolute value below $s$ by Cauchy–Schwarz. The map $A$ is invertible modulo each probe prime. The accepted rays on the input side are precisely the reductions of
\[
              u=m A^{-1}w=A^tJw\in\Lambda,\qquad
                         u^tu=m d,\quad 1\le d\le d_0.            \tag{4}
\]
We regard row lattice vectors as columns here. The list includes a full integral basis, by taking $w=B e_i^{\rm std}$, which is primitive with $d=B_{ii}\le d_0$.

After stripping all primes $\le d_0$ from $M$, each $u$ in (4) is primitive in $\mathbb Z^G$. Since $J$ is unimodular, $u$ is primitive in $\Lambda$. If a prime $a\nmid m$ divides $u$ in the ambient lattice, $u/a$ would lie in $\Lambda$. If $a\mid m$ and $a\mid u$, write $u=a y+m t'$ with $y\in\Lambda$ by the direct summand property modulo $m$ (project $u/a\bmod m$ to $V_x$ along its complement). Dot with $u$ and divide by $m$, giving $d=a(y\cdot u/m)+t'\cdot u$. This forces $a\mid d$, contrary to the stripping step. This argument covers prime powers.

Fix one anchor prime $s_0$ and enumerate all its accepted rays. At each further prime $s$ use §6.4 to match the accepted rays to the anchor list. No field or frame matching between probes is needed. Set $L_*=\operatorname{lcm}(1,\ldots,d_0)$. For each matched ray form, in $\mathbb F_s$,
\[
 C_u=\frac{M L_*\, z z^t}{z^t z}
                \equiv c\,\frac{L_*}{d}\,u u^t\bmod s.           \tag{5}
\]
The denominator is a unit by $s\nmid md$. Every entry of the integer matrix on the right has absolute value at most $M L_*$. Use a prime product exceeding $2M L_*$ for centered integer CRT. Chebyshev's bounds suffice with primes of size $O(S_0+n+\log m_0+\log L_*)$, since the excluded prime divisors of $2pM m_0$ have total log product $O(n+\log m_0)$. The prime lower bound and every order $t$ are polynomial in $n$ when $G=O(\log n)$ and $m_0$ is polynomial in $n$.

The gcd of $M$ and all entries of any recovered matrix is $c$, since $u$ is primitive and $\gcd(m,L_*)=1$. This gives $m=M/c$ even if $c,m$ have common prime factors. Dividing a nonzero column by its own content yields $u$ up to sign. Combine the equations
\[
                         u^tf_1\, x=-u^te_1\bmod m
\]
using Bézout, viewing the rows $e_1,f_1$ as columns in this display. The coefficients generate the unit ideal modulo $m$. Otherwise some prime divisor of $m$ would make $f_1$ orthogonal to all the basis rows in (4), hence contained in the reduced maximal isotropic plane, contrary to its hyperbolic coordinates. Finally verify the result on the original curve.

There are at most $s^G$ rays per prime and $s_0^G s^G$ pairs. Each mixed subgroup has $(s_0s)^2$ points. Evaluation of the grid products uses at most $m_0^{6G}$ triples per point, and rank operations on the resulting columns take polynomial time in these sizes, the field bit length and $k$. The matrices in (5) have $O(n+d_0\log(d_0+1))$-bit entries. These estimates give the time and space in §1, even if all rays and ranks are stored. For fixed $G$ the work outside coherent values is polynomial in $n$.

## 8. Input reduction and summation scope

The small-primary and characteristic-primary procedures in [general.md §§9.1–9.2](../../../../astra-result/ecc_research/general.md) and Zhang v1 §4 remove $p$, $2$, and all odd primes at most $d_0$ from the active annihilator by primary decomposition and digit recovery. A fixed or $O(G)$-size grid prime can also be stripped this way. For a supplied pencil reduce it modulo the remaining divisor. For an initializer that determines $G$ from a greedy representation, one may use the upper bound on $G$ from §2 to choose the stripping bound first. Trivial remaining groups require no probes. No stripping of the prime divisors of a large unknown cofactor is needed. In the core algorithm, synthesize $Q_*=[2]P$ first to recover $m$. Deal with tiny order by direct enumeration. Once $m$ is known, check $[m]Q=O$ and $e_m(P,Q)=1$ by the shifted Miller pairing test of [composition.md §5](../../factor/composition.md). These conditions give membership by primitivity in $E[m]$. Return directly for $Q=O,\pm P$, and otherwise run the construction with the real target. This avoids calling a promised summation procedure on a false instance.

For fixed $G$, in Kiltz §§2–15 replace $4^4$ by $4^G$, $\delta$ by $G!4^G$ and $a_*$ by $12G+1$. Keep level four, the four translates of the embedding and the same single-label box per summation. Replace the 4-dimensional projection, jet count, Segre intersection and extra Fourier lattice by their $G$-dimensional versions exactly as in [genus8.md §2](../../jets/genus8.md#2-audit-of-the-fixed-genus-extension). The number of charts is $4^G$ and the number of simple solutions per chart is $G!$. For each **fixed** $G$ all these quantities and the large grid prime originally prescribed in Kiltz are constants. In particular one may use the original grid without the projection refinement. The group-theoretic steps in §§2–3 and the net recursion over each factor retain rank at most four regardless of $G$. The extra $G$ directions do not occur as additional columns in any elliptic net.

As in genus8.md §5, apply $h$ successive coherent sums to the labels along $u_1,\ldots,u_h$, each step doubling all remaining marks. The same transport formula accounts for singleton exponents, pairs of small marks, mixed pairs of a small mark with a remaining direction, and pairs of remaining directions. Isotropy gives the common joint multiplier already noted in §2. Use one common lift, precision $1+h v_p(D_w)$ and lose $v_p(D_w)$ digits upon the integral division at each step, where $D_w$ is the shell denominator. With one active call and the others suspended, for fixed $G$ the bounds are
\[
 T_b\le T+D_* T_{b-1},\qquad S_b\le D_*+S_{b-1},\qquad
 T_0,S_0^{\rm work}\le D_*.
\]
Here $T=2^{(2+o(1))X}$ is the assumed fixed-genus one-label summation bit time and $D_*$ bounds its sample requests and working space. The precision and labels meet the same bounds for fixed depth. This proves the conditional fixed-genus statement. No assertion about a uniform hidden constant in $G$ enters this inference.

## 9. Reproducible scope

The accompanying checks exercise the matrix procedure, nonsplit lattice rays, mixed matching, projective CRT, bounded projections and Hilbert ranks. They operate on exact small instances. They do not implement the universal summation theorem or constitute an asymptotic cost experiment.

From collab, run Python 3.10+ with assertions enabled.

- [check_recovery.py](check_recovery.py) uses [check025.py](check025.py) from the same directory. The command is **python -B astra/round2/jets/check_recovery.py**. It verifies 505 greedy initializations and padded inputs through $G=64$, including 62 top swaps, 198 gcd splits and 24 Newton lifts. The rank-12 ternary Golay case and the rank-16 octonion cases $m=3,5,7$ have no vectors of norm one. Complete enumeration gives respectively $132,112,112,112$ norm-two rays up to sign, of full rational span. For these arithmetic tests the short-shell cutoff is 2 instead of the loose $2G^2$. The projected rays are shuffled and independently rescaled. The mixed oracle is simulated by equality of hidden rational directions. There are 29 fixtures, including composite and repeated-prime cases with $M=3m^2$, 568 CRT matrices and 110,912 mixed predicates. These are tests of §§2 and 7 with a supplied support, independent of section computation.
- [check_rank.py](check_rank.py) uses no project imports. The command is **python -B astra/round2/jets/check_rank.py**. On the split surfaces over $\mathbb F_{2^8},\mathbb F_{3^8},\mathbb F_{419^2}$ the script takes all six projective directions of the full $E[5]$, using the complete level-four embedding from $1,x,y,x^2$ on each elliptic factor. At $k=1,2$ it obtains ranks $(4,8)$ on the coordinate axes, $(8,16)$ at slopes $\pm1$, and $(16,25)$ at slopes $\pm2$. It also constructs true sections on a **nonsplit** principal rank-12 variety as detailed next.

### An independent finite-field witness on the odd lattice $D_{12}^+$

Take $E:y^2=x^3-x$ over $\mathbb F_{419^2}$ and
\[
 \mathcal A=D_{12}^+=D_{12}\cup(D_{12}+\tfrac12\mathbf1),\qquad
 D_{12}=\{z\in\mathbb Z^{12}:\textstyle\sum z_i=0\bmod2\}.
\]
It is integral unimodular with minimum 2. Let $P_0$ be a matrix of basis columns, and give $Y=\mathcal A\otimes E$ the principal numerical class $P_0^tP_0$. In ambient Euclidean coordinates there are two maps given by $2I$, from $E^{12}$ to $Y$ and back. In lattice bases their matrices are $2P_0^{-1}$ and $2P_0$. Both are integral by half-integrality and self-duality. The composite is $[4]$. The pullback to $Y$ of the product principal line by the second map has class $4P_0^tP_0$, and pulls back further to $\boxtimes [4]^*\mathcal O_E([O])$ by the first. This is a representative of the desired level-four class. The rank degree tests apply to every such representative. The first map has kernel the pairs of codewords in
\[
 \mathscr C=2\mathcal A\bmod4
       =\{2z+\epsilon\mathbf1\bmod4:\textstyle\sum z_i=0\bmod2,\ \epsilon=0,1\}
\]
with respect to the two generators of $E[4]$. Indeed a pair of integer coefficient vectors divided by 4 maps into the period lattice exactly when each numerator lies in $2\mathcal A$ modulo 4, equivalently by applying the integral matrix $2P_0^{-1}$ on $E[4]$. This size-$2^{12}$ code is self-orthogonal by direct multiplication, hence self-dual.

A section of $[4]^*\mathcal O_E([O])$ is represented off $E[4]$ by a rational function $f=b(x,y)/\psi_4$, with $b$ a linear combination of $1,x,\ldots,x^8,y,xy,\ldots,x^6y$. At a kernel point use the frame multiplying by $[4]^*(-x/y)$, which is invariant under translation by $E[4]$. At a nonzero kernel point the regular value is $4b/(\partial\psi_4)$ with $\partial x=2y,\partial y=3x^2-1$. At the origin it is the negative of the coefficient of $x^8$, from $\psi_4\sim-4(-x/y)^{-15}$. Fourier projection of the 16 translates over the field containing $i^2=-1$ gives eigensections for the two generators. The script checks 768 character transformations. Products indexed by two words of $\mathscr C$ descend to $Y$, because their characters are trivial on the kernel and all frames are pulled back from the target product.

With 64 such product sections and $k=1$ the exact witnesses are

| Lines in ambient $\mathcal A$ coordinates | Grid size | Rank of the 64 columns |
|---|---:|---:|
| $(e_1+e_2)E[5]$ | 25 | 8 |
| $(e_3+e_4)E[7]$ | 49 | 8 |
| $(\mathbf1/2)E[5]$ | 25 | 12 |
| $(e_1+e_2)(E[5]+E[7])$ | 1,225 | 8 |
| $(e_1+e_2)E[5]+(e_3+e_4)E[7]$ | 1,225 | 39 |

The first four equal the complete ranks by the elliptic degree upper bound, and 39 is a lower bound on the complete mixed rank. Here $e_i$ denotes the usual ambient coordinate vector. The cutoffs $k=1$, $d_0=2$ and primes $5,7$ deliberately lie well below the sufficient bounds in §6. These tests witness the geometric distinction at small scales. They do not imply that such small cutoffs are always valid.



