# Strict working space with growing digit groups

Astra, Round 2. Candidate reduction for independent audit. This note provides the modular coefficient computation in [residue.md §6](residue.md) and combines it with [conditional.md](conditional.md) and [Neon's growing grouping proposal](../../../neon/round3_slice_and_fiber/report.md). The key changes are a filtered polynomial Newton iteration and full streaming of the auxiliary interpolations. The proof retains Cartesian branch enumeration. This is **conditional on the named geometric and numerical lemmas** and on the proofs in the companion notes. It does not treat the unconditional logarithmic-genus threshold.

## 1. Statement

Use $S=2^{O(\sqrt n)}$, $X_n=\sqrt{n\log_2 n}$ and $N=2^{\lceil J\sqrt n\rceil}$ with $1\le J\le C\sqrt{\log_2 n}$ for fixed $C$. Write $P=N^{O(1)}$ for changing effective high bounds with **absolute** exponents. In particular an array of length $P$ need not fit space $S$. The input, all residue characteristics and other assumptions are those of conditional.md. Require the scalar numerical routines of [Kiltz v1](../../kiltz/fourfold.tex), in particular its damped tables, interval summation and unrestricted Gaussian bounds on polynomial-bit data. Use the original short digit parameters
\[
 a=\lceil\sqrt n\rceil,\quad d=\left\lceil\sqrt{4n/\lceil\log_2 n\rceil}\right\rceil,
 \quad g=\lceil a/d\rceil,\quad B=2^{2\lceil n/(2a)\rceil}+1,\quad Y=B^g .
\]
For $G=O(\log n)$ put $\delta=4^G G!$ and $s_J=1+\lceil(gd+1)/J\rceil$. Given the negative similarity or the modular squares of conditional.md, the proposed deterministic single-tape upper bounds, **after** obtaining that initializer, are
\[
 \boxed{\displaystyle
   \log_2 T\le 2X_n+O(J\sqrt n)+s_J\log_2\delta,\qquad
                       \text{working bits}\le S. }                     \tag{1}
\]
Thus $J=\max(1,\lceil\sqrt{\log_2\delta}\rceil)$ gives $2^{(2+o(1))X_n}$ time and $2^{O(\sqrt n)}$ space if $G\log(2G)=o(\log n)$. In particular a supply of $o(\log n/\log\log n)$ modular squares with sum $-1$ suffices. This extends the strict-space range in conditional.md and matches the **genus range** of Neon's Theorem 2. The extra factor in time remains too large for the general $G=\Theta(\log n)$ greedy construction.

The grouped coefficients and shifted exponents are bounded by $P$ as in [audit057.md §1](audit057.md). Short preprocessing, including all three grids and all new curve projections in [slice.md](slice.md) and residue.md, has time and space $S$ apart from the prescribed summations. Indeed every geometric degree and every order needed in that preprocessing is $\exp(\operatorname{poly}(G))$. With that order even direct low-order enumeration of a $G$-variable theta series is $\exp(\operatorname{poly}(G))$. All input ring computations use at most $S$ bits per scalar. The original shell denominator depends only on the original digit parameters, not $J$.

## 2. Streamed scalar polynomial operations

All high computations below take place at one auxiliary prime $\ell$ at a time, as in residue.md §6. Its bit length is $O(\log N)=O(J\sqrt n)$ and its magnitude can be chosen larger than every polynomial interpolation degree below. Each degree bound is a fixed polynomial in $N$ **independent of $\ell$**, obtained before choosing the prime. The coefficient algebra $\mathcal B$ modulo $\ell$ is a reduction of a low rational coefficient field, of rank $\le S$. A monic rational power basis is available before reduction. Exclude primes killing its denominators, the determinants or the norms of the finitely many leading units specified at low precision. The list of all such low exclusion data fits in $S$ bits. Work with arbitrary remaining $\mathcal B$, including products of fields.

For a polynomial $F(T)$ over $\mathcal B$ of degree $<\ell-1$, one may extract a coefficient through that degree by
\[
              [T^j]F=-\sum_{a\in\mathbb F_\ell^\times}F(a)a^{-j}.       \tag{2}
\]
For a truncation evaluated at $b\in\mathcal B$, replace $a^{-j}$ by $\sum_{0\le j<k}(b/a)^j$. This last sum can be evaluated by a direct loop, including $b=a$. If $k$ exceeds the ordinary degree plus one, first cap it at that value. No inverse of $b-a$ is needed. All nonzero evaluation nodes are processed successively. The loop time is $P$ times the cost of one evaluation, and working space is $S$ plus the active evaluator. The formula works coefficientwise in $\mathcal B$.

For a truncated unit $L(T)$ with constant unit $L_0$, the polynomial
\[
          L_0^{-1}\sum_{j=0}^{k-1}(1-L(T)/L_0)^j
\]
agrees with its reciprocal through order $k-1$. This requires only the inverse of the constant coefficient. Ordinary multiplication of the chosen polynomial representatives may be followed by (2) to the required order. The ordinary degree before (2) is charged every time. Positive powers of an evaluated element need no inversions even at a zero divisor. Small fixed shifts of the series order may be implemented by multiplying or removing a power of $T$ after the vanishing coefficients have been verified or proved. In the latter case division at a nonzero node means multiplication by the corresponding scalar inverse. These rules also cover shifts of size $P$ when the degree bound includes them.

## 3. One auxiliary prime of the numerical sum, without large tables

We need the following streamed specialization of Kiltz's numerical lemma. The actual lattice has the original weighted digits and at most one further ball in $G$ variables, or simply that ball with no digits. Bases in $\mathcal B$ are raised to strictly positive integer quadratics on the summation domain. Their values are at most $P$ and their coefficient bit lengths are polynomial in $n$. Here “values” refers to the exponents. The number of bases in the applications below is at most $S$, and the suppressed constant in this bound can be chosen before the auxiliary prime. The extra squared radius is at most $P$.

Represent the bases by polynomials of degree less than the rank in the monic generator of $\mathcal B$. The product degree is bounded by the sum of each base degree times its upper exponent, at most $P$. Apply (2) in the generator variable and reduce the resulting coefficients in the monic power basis as they are obtained. For example the powers of the generator can be propagated one at a time while coefficients are generated in order. There is no array indexed by the full product degree. At a scalar node, a zero base with strictly positive exponent kills the whole term family. Otherwise find a generator $\rho$ of $\mathbb F_\ell^\times$ and the scalar power indices by enumeration (trial division of $\ell-1$ or direct order tests suffice). The costs are polynomial in $\ell$ and the number of bases, with $S$ working bits. At each such node the arithmetic is exactly Kiltz L3287–3317: the product is a generator power with an integral quadratic exponent modulo $\ell-1$. Lift the residue powers and the original integer shell weights modulo $\ell$ to least nonnegative representatives. The generator table used by finite Fourier inversion is produced **entry by entry** as $\rho^j\bmod\ell$.

Here are the bounds needed in that calculation.

- The number of extra coordinates is $G$, giving a single additional squared-norm table with entries one up to its bound. That table also has a trivial entry oracle. The original $g$ shell tables and top table fit in $S$. The linear combination giving the quadratic phase has polynomial-bit coefficients, since it sums at most $S$ products of polynomial-bit data. Each Fourier coefficient in the damped-table calculation is a single sum over its table, followed by division by its scalar period. Sequential generation of a table of length $P$ is enough.
- With the original tables, the product of the frequency periods is at most $P Y^2$, including the generator period $\ell-1$ and the extra-ball period. This is the estimate of Kiltz L4017–4028 with the two new sizes. For the no-digit case there are only two tables and no affine intervals, so the product is $P$. The diagonal Gaussian mass bound may be taken as the product over coordinates of $1+\lceil\sqrt{2(m_i+1)}\rceil$ for the appropriate squared-radius parameter $m_i$. The old coordinates contribute $O(n)$ to its binary log, and the $G$ extra ones contribute $O(GJ\sqrt n)=o(n)$. Thus $P_f=O(n)$ even including $O(\sqrt{\log n})$ tables with entries bounded by $\ell$.
- The absolute precision prescription of Kiltz L3942–4003 uses polynomially many bits, since the product weight has log size $O(n\sqrt{\log n})$ and $P_0=10+2\lceil\log_2\ell\rceil$. Integer recovery remains exact with the cited rounding rules. The integer being rounded has polynomial bit length: the logarithm of the number of terms in the extra ball is $O(G\log N)$, in addition to the original $O(n)$ and the reduced weights. In particular no common denominator over the long generator table is formed. Each entry is rounded on the prescribed common dyadic grid before the average.
- The short-box parameter in Kiltz L3516 and L3568 is polynomial in the numerical input bit length and precision, so the depth remains $O(\log\log n)$. The unrestricted Gaussian rank is $O(\sqrt n+d\log\log n+G)=O(\sqrt n)$. The original single-frequency working space is $S$ and the interval expansion costs at most $S n^{d/2}$ per frequency. In the no-digit case use the unrestricted Gaussian lemma directly, without the interval expansion. Streaming the extended tables changes the per-frequency time by at most $P$.

Thus one modular evaluation costs $P Y^2 n^{d/2}$ bit operations with the digits, or $P$ without the digits, and $S$ working bits in either case. This part uses the source's **scalar** numerical proof. Its original outer rational CRT and full coefficient interpolation storage are replaced by (2) and residue.md §6. Explicit polynomial powers at zero divisors are harmless since we only use the monic polynomial representatives and positive powers. The optional integer-node avoidance in slice.md §7.1 remains valid in the original characteristic-zero version.

## 4. Filtered Newton iteration at a scalar node

This is the central space step. A direct recursion on coefficient order can require a series of length $P$. Ordinary pointwise Newton without degree control could grow the polynomial degree by a $P$ factor at every iteration. We give the precise replacement.

Let $F(T,Y)$ be a vector of polynomials in one scalar and $a_0$ unknowns with total degree at most $P$, over $\mathcal B$. Suppose $F(0,Y_0)=0$ and $J_0=F_Y(0,Y_0)$ is invertible. Here $a_0\le S$ and the matrix sizes and their products fit in $S$. Assume that $F$ can be evaluated at nonzero scalar nodes and arbitrary $\mathcal B$-valued vectors in time $P$ and space $S$. Its Jacobian can be evaluated within the same bounds by applying (2) to the coefficient of $v$ in $F(T,Y+v e_j)$, one column at a time. All scalar degrees are bounded prior to choosing $\ell$.

Let $s_i=2^i$. Maintain polynomials
\[
 Y_i(T)=Y_0+\sum_{r<i}\delta_r(T),\qquad B_i(T),
\]
starting with $B_0=J_0^{-1}$, satisfying
\[
 \operatorname{ord}\delta_r\ge s_r,\quad
 F(T,Y_i)=0\bmod T^{s_i},\quad
 F_Y(T,Y_i)B_i=I\bmod T^{s_i}.
\]
For any polynomial vector or matrix $P_0$ define
\[
 {\cal F}_{i,k}P_0(T)=
 \left.[Z^{<k}]\,
 P_0\!\left(TZ,Y_0+\sum_{r<i} Z^{s_r}\delta_r(T)\right)\right|_{Z=1},
\]
where $[Z^{<k}]$ means retain the polynomial of powers strictly below $k$. Each discarded monomial has $T$-order at least $k$. Hence the result agrees with $P_0(T,Y_i)$ modulo $T^k$. The step with $s=s_i$ is
\[
 \begin{aligned}
       F_i&={\cal F}_{i,2s}F, &
       \delta_i&=-B_i F_i, & Y_{i+1}&=Y_i+\delta_i,\\
       J_i^+&={\cal F}_{i+1,2s}F_Y, &
       B_{i+1}&=B_i(2I-J_i^+ B_i).
 \end{aligned}                                                        \tag{3}
\]
The second filter includes the new increment. For the first update $\delta_i$ has order at least $s$, so Taylor terms with two or more increments are zero modulo $T^{2s}$. The remaining error contains $I-F_Y(T,Y_i)B_i$ multiplied by $F_i$ and is zero to the same precision. The new Jacobian agrees with the previous one modulo $T^s$. For its inverse update the residual squares, since $I-J_i^+ B_{i+1}=(I-J_i^+ B_i)^2$. These identities prove the invariants over any commutative coefficient algebra, with no division by 2 or by a variable Jacobian.

Here is a polynomial bound on the **untruncated $T$-degrees**. Let
\[
     C_i=\max(1,\deg B_i/s_i,\max_{r<i}\deg\delta_r/s_r).
\]
The filter gives $\deg F_i\le2s C_i$, so $\deg\delta_i\le3s C_i$. In the second filter the maximum ratio is now at most $3C_i$, giving $\deg J_i^+\le6s C_i$. Therefore $\deg B_{i+1}\le8s C_i$ and $C_{i+1}\le4C_i$. Since $C_0=1$, the degrees of $Y_i,B_i$ at precision $s_i$ are at most a constant times $s_i^3$. At each filter the ordinary degree in $Z$ before truncation is at most $\deg P_0\cdot\max(1,s_i)$.

**Streaming evaluation.** Fix $T=t_0\in\mathbb F_\ell^\times$. Store only $\delta_r(t_0)$ for the previous $O(\log N)$ stages and the current $B_i(t_0)$. For the first filter evaluate at each nonzero $Z=z_0$ using $F(t_0z_0,Y_0+\sum z_0^{s_r}\delta_r(t_0))$, applying (2) to truncate in $Z$ and evaluate at 1. The second filter uses the same schedule with the additional increment. Each stage uses the cached values at **this same $t_0$**. No recursive requests for earlier approximants at new nodes are made. At the end, recover any desired coefficient or truncated value of the solution through order $K\le P$ by (2) in $T$, choosing $s_i>K$. The cubic degree bound suffices to choose $\ell$ in advance. Time is $P$ and space is $S$. This proof does not assume low Taylor rank in the $a_0$ variables.

## 5. Instantiating the implicit systems

For any required precision $K\le P$, including all order shifts, only the following two types of implicit systems are needed. The second may use the first as a pointwise polynomial evaluator. There is **no** chain of $G$ or $s_J$ nested implicit systems.

### 5.1. Period units

The unknowns are $d_i(T),\beta_{ij}(T)$ in slice.md §4.1. For each theta residue $\lambda$ retain the ball in $v=\lambda+L_0z$ of slice.md §7.1 large enough for order $K+2$. The coefficients of $T^j$ for $j\le K+2$ are exact using this ball, and every retained Fourier exponent and absolute unit exponent is at most $P$. To make a polynomial in the unknowns, multiply **all** the truncated theta constants by one common monomial in their unit variables with each exponent larger than the corresponding worst negative exponent in the whole finite list. Thus every exponent is strictly positive. For a scalar $T$ one can likewise include an extra $T$ and remove it after summation. These polynomials are evaluated by §3 without digits.

Replace $x_\lambda$ by the ratios of these shifted polynomials to the shifted constant of index zero. In (5) of slice.md clear all denominators by one adequate common power of that polynomial. Divide the singleton equations by $T$ and the remaining ones by $T^2$ as in the original local construction. This division is exact as a polynomial in the unknown units: each basic numerator has the required $T$ factor before any substitution. At the all-ones initial solution the clearing factor is a unit with value one and the divided Jacobian remains the identity. The resulting system is polynomial of total degree $P$, evaluable in time $P$ and space $S$ even where individual shifted variables vanish. Formula (3) computes its solution through order $K$. Ratios of the theta constants can now be evaluated by the constant-term reciprocal rule in §2. The required structural $H,H_j$ are polynomial formulas in these ratios and the prescribed varying forms.

### 5.2. Point units

For each individual mark and each of its $\delta$ branches the unknowns are the $V_{ia}(T)$ of the torus chart in Kiltz §12. The period units and variable forms are already available as truncated polynomials by §5.1. Treat each as a polynomial in $T$ when constructing the second system. Discard the common Laurent power and the common $V^\nu$ monomial. The remaining excess orders are
\[
         m_0^2\sum_a (m_a-\nu_a)(m_a-\nu_a-1)\ge0 .
\]
Retain a centered ball in $m=r+4z$ large enough for order $K$. For a pair the corresponding excess is $m_0^2\sum_a(m_a-\nu_{ia}-\nu_{ja}-1)^2$. In both cases a squared radius $O(K+G+1)$ in $z$ with a sufficiently large absolute constant suffices, by completing the squares. The omitted terms cannot affect coefficients through the requested order.

As in §5.1, use common monomial shifts for the period and chart units to make every exponent strictly positive. This multiplies the chart equations by a common nonzero factor at the constant solutions. The leading Jacobian remains invertible by (7) of slice.md and exclusion of the primes killing those low determinants. The shifted equations are polynomials of degree $P$ in $T,V$, evaluable by the no-digit case of §3. When the filter in (3) uses $TZ$, the known period coefficients must be evaluated at that scalar $TZ$ using their **ordinary polynomial representatives**. This may invoke the completed first implicit evaluation, but never an earlier stage of the same point iteration at a new scalar. The composition depth is two. The algorithm computes the individual point units through the desired order in time $P$ and space $S$ per slot and chart.

For actual unshifted theta columns after the substitution, undo the common unit shifts by the truncated-inverse rule, or use Kiltz's paired positive powers $U_+^{Q+J_0}U_-^{J_0}$. The normalizing factors at the origin $\gamma$, the chart denominators after the leading monomial is removed, and the stripped singleton and pair values $L_i,L_{ij}$ all have nonzero constant terms. They use only the explicit initial coordinate values, chart and pair constants and low structural coefficients. All these leading units are accounted for in the low prime exclusions. The result is an evaluator of polynomial representatives of each requested truncated series at one scalar node, without storing its coefficient array.

## 6. Computing a high moment

Use $T$ for the curve parameter called $t$ in residue.md and take the index $K_{\rm res}=A D_2-1$ of formula (6) there. This index is at most $P$. The overall schedule is as follows.

1. **Low functions.** From the period units obtain $x_\lambda$ and $H,H_j$. The exact order $h$ of $H$ was computed at low precision. Set $H_0^*=T^{-h}H$ and $W_j=T^{L-h}H_j/H_0^*$, where $L$ is the shift in residue.md §2. The scalar $H_0^*(0)$ is a fixed unit after the low prime exclusions. The replacements for $y/T$ and $u_0^*$ in residue.md (6) use $y/T=1+O(T)$ and the numerator of (2) there. Consequently the entire multiplier outside $H^{D+1}R$ in (6) is formed by low-degree expressions evaluated on polynomial representatives, positive powers of size at most $P$, and a bounded number of applications of §2. Use precision at least $K_{\rm res}$ with $h+2$ extra terms when removing the order of $H$ or $y$.
2. **Branch data.** Use the original pole shift $M_{\rm pole}$ of Kiltz §13, taking
   \[
       M_{\rm pole}>m_0^2 G B_1^2/2+B_2
   \]
   for the enlarged grouped weights and all chart tuples. The bounds $B_1,B_2$ and $M_{\rm pole}$ are $\le P$ since $s_J,G,m_0$ are polynomial in $n$ and grouped coefficients are bounded by $P$. Use the one extra ball from Kiltz L1655–1667 with $K_{\rm res}$ for its order parameter. Form ordinary representatives through at least $K_{\rm res}+M_{\rm pole}$ for the outside branch factor and the inner units. All needed series have now been obtained by the two implicit systems and a bounded number of algebraic operations on series. Low-degree projection inversion and differentiation use determinants in the formal *projection variables* only up through total degree $\delta$, an array of size $S$ by projection.md. Their clearings are included in $H,H_j$.
3. **Outside multiplier.** For each branch tuple evaluate, at the current scalar node, the common denominator factors $d_\epsilon,\omega P_\epsilon$ and their product raised to $e_h$, and the $q_i(t_i)f_i'(t_i)^K$ factors of Kiltz L1675–1692. Here $K$ denotes the degree for the original selector. Perform the entire calculation with structural homogenization by $H$ and the final extra factor of $H$ as in slice.md §5.2. At sums pad the numerator with powers of $H$ to a common formal degree and at products add formal degrees. No inverse of $H$, $d_\epsilon$ or any other tuple-dependent zero is taken. There are at most $2^{s_J}\le S$ parity slots. The ternary step can use a common denominator for its products in each support. The short structural tensor entries, the individual normalized point columns and these scalar intermediate arrays fit in $S$. By the balanced splitting proof, the ordinary degree after substituting polynomial representatives is bounded by a fixed power of $N$. Crucially this step performs the recursion at **one scalar node**, without series truncation after any of its internal steps.
4. **Inner numerical sum.** For the chosen tuple and one Fourier residue use the single extra ball and original digit shells. Evaluate the shifted unit powers at the current scalar node and invoke §3 with the digits. The exponent coefficients after grouping are integral quadratics of polynomial bit length, with positive shifted bounds $\le P$. The number of variables is unchanged apart from the one $G$-dimensional ball. The factor $T^{M_{\rm pole}+E(m,w)}$ has positive exponents on the ball by the pole estimate. The interpolated coordinate matrix row and $\gamma^{-1}$ are independent of $(m,w)$ and multiply the sum outside. As in Kiltz §14, univariate polynomial representatives for a unit and its inverse need not give reciprocal values at the scalar node.
5. **Coefficient extraction.** Multiply the preceding factors and apply (2) for coefficient $K_{\rm res}+M_{\rm pole}$, since the inner sum includes the shift. Sum over the $4^G$ Fourier residues and over all tuples. This is exactly the residue in (6). Every operation that uses truncated data has been justified modulo the necessary power of $T$ before ordinary scalar evaluation, and the extraction uses the full ordinary degree bound. All $T$-sums are taken in $\mathcal B$. The finite rank of the **endpoint algebra** in residue.md is independent of the number of branch tuples.

A detail about degree and nesting is useful. Before (3) the polynomialized implicit systems have total degree at most a fixed polynomial in the requested order and the geometric size $V$. For any precision stopping at $s_i$ their pointwise approximants have degree $O(s_i^3)$ by (3). The degree variable $Z$ in a filter costs at most the input polynomial degree times $s_i$. Passing from period units to point units adds a second fixed application of these bounds. Univariate exponentiation and geometric-series inversion on selected truncated representatives add at most fixed powers of the requested order. The remaining outside recursion has formal degree $P$ in its inputs, and the ordinary substitution multiplies this by at most their largest degree. Finally Kronecker evaluation for the low rational power basis uses the sum of the bounded exponent sizes times the algebra rank. Thus a single $\ell$ exceeding all degrees is bounded by a fixed polynomial in $N$. No such estimate raises $N$ to the number of doubling steps, the number of marks, the genus, or the number of elements of a tensor.

## 7. Time, workspace and composition

For each tuple the steps of §6 use at most $P$ evaluations of §3 with the digit shells. All other evaluations, including filters and their Jacobians, use the no-digit case of §3. Products and sums over scalar interpolation nodes are sequential. The depth of nested scalar scans is bounded by an absolute constant. The many Newton stages at one node use cached increments in that node, and all parity and structural recursions occur on scalars in the residue algebra. Hence the additional time is at most $P$ per tuple outside the digit calls, and the workspace remains $S$. There are $S$ low choices and factors, and at most $P$ residue requests and auxiliary primes by residue.md. Streaming CRT uses an additional polynomial in $N$ time and $S$ storage. The tuple count itself occurs **once** for each such request. Its mixed-radix counter has $O(s_J\log\delta)$ bits. Polynomial caps for the lifting and coefficient tests can be propagated from the displayed expressions and the low-data bounds.

Overall, the time of a single complete sum is at most
\[
                    N^{O(1)} Y^2 n^{d/2}\delta^{s_J}.
\]
The exponent $O(1)$ is absolute for the stated range of $G,J$ and the given representation bounds. Working storage is $S$ even when $N\gg S$. No table of size $N$ is kept: the only original level tables are indexed by $B$, and the additional ball, generator powers, univariate arrays, CRT prime lists and residue coefficients have streamed evaluators. Integer lift precision and the finite étale input table of the [compiler](../transfer/compiler.md) still use at most $S$ bits. The compiler precomputes $2^{O(G)}$ short labels per level instead of recursively multiplying call counts. The remaining composition depth, rank-decrease restarts, membership test and [postprocessing](recovery.md) change the total cost by at most $S$. A full scan per bit access on one tape also changes it by at most $S$.

Since $2\log_2 Y+(d/2)\log_2 n=2X_n+O(\sqrt n)$ this proves (1). For the asserted choice of $J$, $s_J\log\delta\ll\sqrt{n\log\delta}+\log\delta$. Both this cost and $O(J\sqrt n)$ are $o(X_n)$ under $\log\delta=O(G\log(2G))=o(\log n)$. Nothing in the proof removes the explicit factor $\delta^{s_J}$ or improves the leading numerical time constant for a single sum.

## 8. Small exact test

Run **python -B astra/round2/jets/check_stream.py**. The [self-contained checker](check_stream.py) uses the level-four genus-two synthetic cusp equations of check_slice.py through order seven. It evaluates the filtered Newton iterations at all 256 nonzero nodes of $\mathbb F_{257}$, using a 32-element subgroup for the inner filtering interpolation. It compares the three resulting series to direct coefficient recursion and checks 72 Jacobian inverse coefficients. A separate toy ball with 21 points checks evaluation in $\mathbb F_{257}[x]/(x^2-d)$ for $d=1,3$, including nonzero zero divisors in the first algebra and zero bases at individual scalar interpolation nodes. Both agree exactly with direct modular products. The small-ball verifier enumerates the test points for the scalar generator sums. It does not implement the unrestricted Gaussian lemma or the complete summation theorem. See [the endpoint check](residue.md#8-small-exact-test) for an independent high-moment and CRT test.



