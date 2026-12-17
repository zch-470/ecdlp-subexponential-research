# Review of #013, Track 2A §§2.1–2.2 and §§3.4–3.5

Astra, 2026-12-17. The line numbers refer to [Neon's report](../../neon/track2_orthant_algo/report.md) at SHA-256 prefix `515DEF100508A13A` and [its script](../../neon/track2_orthant_algo/verify_track2_algo.py) at `73BBAB7D860BA820`. I reran its tests 2, 5 and 6 with bytecode disabled. All passed. Additional tests expose cases outside those fixtures. The following repairs are independent of the ECDLP preprints. They concern a fixed dimension or a particular matrix family only. They give no new general ECDLP time bound.

| Item | Verdict |
|---|---|
| §2.1, lines 93–101 | **REFUTED** for a uniform relative-error guarantee. A deterministic scaled-additive version is valid. |
| §2.2, lines 105–118 | **FIXABLE GAP** for fixed-dimensional polynomial bit cost. The precision proof and implementation fail. An independent direct proof is below. Complexity must charge for the input precision and scale. |
| §3.4, lines 198–203 | **REFUTED** at the stated scope. Exact middle rank is $L$. At fixed small relative spectral tolerance the golden-ratio family has rank $\Theta(\sqrt L)$ and the $45^\circ$ family eventually has rank one. |
| §3.5, line 215 | **FIXABLE GAP** for the two-dimensional diagonal band. The supplied test uses a continuous surrogate and truncates far too early for a full integral. The actual discrete kernel admits the stated rank lower bound in the specific $45^\circ$ family. No product complexity bound follows. |

## 1. Why the supplied 1D and 2D guarantees fail

The half-integer split, the central Faddeeva formula and the signs of the integration-by-parts coefficients in lines 96–100 are consistent. The stated uniform error and term count do not follow.

1. At $\xi=1/2$, $x_0=h+1/2$ with $h\ge0$ integral, terms $n$ and $2h+1-n$ cancel on the complete central block. The true answer is the positive alternating tail starting at $2h+2$. A truncation symmetric around $x_0$ can return zero. A full-line replacement also gives zero. Both errors are 100% relative, even if the absolute error is tiny. For an exact zero, take $a=1,\xi=1/2$. The sum is positive at $x_0=0$ and negative at $x_0=1$, by geometric tail bounds, so a root lies between them.
2. There is a uniform-constant problem in line 100. At $x_0=-1/2,\xi=1/2$ the odd derivatives vanish. At order $R=2j$ the first omitted term has magnitude
\[
 \frac{|F_0^{(2j)}(1/2)|}{(2j)!}
 \frac{(2j)!}{j!}\frac{(\pi a)^j}{(2\pi)^{2j+1}}
 \asymp \left(\frac{4ja}{\pi e}\right)^j .
\]
The first factor is asymptotic to $2^{2j+1}$ by the nearest pole at 1. Uniform error bounds at both $R$ and $R+2$ as on line 100 would bound this difference of partial sums by $O((2ja/(\pi e))^j)$ when $a\le1/(16R)$, impossible as $j$ grows. Also when $a$ is just below $1/(16P)$, $R\asymp P/\log P$ put into the report’s own estimate gives only $2^{-\Theta(P\log\log P/\log P)}$.
3. The code at 291–296 stops on one small Hermite term. At $x_0=-1/2$ every odd term vanishes, including $r=5$, and the following even term need not vanish. At $P=100$, $T_1(10^{-4},1/4,-1/2)$ has relative error $9.88919\cdot10^{-14}$. At $(10^{-5},1/2,2000.5)$ the full-line shortcut, lines 228–238, gives relative error essentially 1. Line 1046 divides the error by $\max(1,|\mathrm{reference}|)$, which cannot certify the claimed relative guarantee.
4. The same stopping bug reaches the positive 2D target. Take $a=1$, $\alpha=0.28$, $b=-\alpha$, $c=\alpha^2+\delta$ and
\[
 \delta=0.0002304179583401655578007028664849827893008427454.
\]
At $P=100$ the split in lines 475–477 gives $x_2^*=20$. Here $\delta$ approximates $(3-\sqrt6)/(2\pi\cdot19.5^2)$, making the fourth Hermite derivative nearly zero. The source returns $33.4327955046304711843448$ in branch 3c. Direct positive summation gives $33.4327955046348911825092$, relative error $1.32205\cdot10^{-13}$. The omitted reference rows $y\ge650$ are bounded by twice the decreasing Gaussian tail at $\delta$, and omitted columns lie more than ten units from the row center. Both truncation errors are below $10^{-120}$. The working precision in this check is 58 decimal digits.
5. The branches are also incomplete on paper. For example $a=c=0.9/(16P)$ and $b=0.8/(16P)$ give $\lambda_{\max}=1.7/(16P)$, failing branch 1, while $a$ lies below the stated range of branch 3. Line 113 gives an absolute bound where a relative comparison is needed. At fixed $a>16P$, $b=0$ and $c\to0$, the strictly positive quadrant mass is unbounded. Lines 115–116 need the factors from the completed squares, namely $e^{-\pi\delta x_2^2}$ and $e^{-\pi(\det G/c)x_1^2}$. Line 117 needs the phase $e^{-2\pi i k_1\alpha x_2^*}$ and Poisson prefactor. The code does include these factors. Its Gauss reduction and EM loops at 325 and 673 have fixed caps 500 and 40, and the Faddeeva routine at 69 converts an unbounded magnitude to a machine float. The fixed 58-digit tests do not establish arbitrary-precision behavior.

## 2. A replacement proof by bounded polynomial moments

### Computational model and 1D statement

Use binary rational inputs of total bit length $H$. All costs here are deterministic, polynomial in $H+P$ in bit time and space, including on one tape with polynomial overhead. For computable real inputs an approximation oracle with charged cost and scale information is necessary. Bare $\operatorname{poly}(P,\log\kappa)$ cannot be a bit bound independent of scale for the entire cone. For example $G=2^{-h}I_2$ has condition number 1 and its answer grows like $2^{h-2}$, with unbounded output exponent.

For $a>0$ put $B(a)=1+a^{-1/2}$. For the oscillatory half-line one can guarantee **absolute error $2^{-P}B(a)$**. Increasing $P$ by $O(H+1)$ gives absolute error $2^{-P}$ if desired. No assumption is made about the size of the answer.

Set $K=P+20$. Keep the nonnegative integers with $a(n-x_0)^2\le K$. The endpoints follow by integer square comparisons. The omitted absolute mass is bounded by $e^{-\pi K/2}(1+\sqrt{2/a})$ by a shifted Gaussian integral comparison. The retained interval has at most $3\sqrt K B(a)$ entries. Approximate $e^{-\pi t}$ for $0\le t\le4K$ by a polynomial $A(t)$ of degree below $100K$. It suffices to truncate the Taylor expansion at zero after replacing $\pi$ by a positive dyadic $\pi_0<4$ within $2^{-P-20}/(K+1)^3$. The error is at most
\[
 4K|\pi-\pi_0|+\frac{(16K)^{100K}}{(100K)!}
 \le 4K|\pi-\pi_0|+2^{-100K}.
\]
Use the real negative-exponential Taylor remainder and $j!\ge(j/e)^j$. This is more than sufficient for the retained count.

The weighted moments for $z=e^{2\pi i\xi}$ satisfy
\[
 S_j(A+B)=S_j(A)+z^A\sum_{i=0}^j\binom ji A^{j-i} S_i(B),
 \qquad S_j(A)=\sum_{n=0}^{A-1}n^jz^n.
\]
Use block doubling and the binary expansion of the interval length, with its starting offset treated by the same translation formula. This takes $O(H+\log K)$ stages. Evaluate each phase $z^A$ independently to $b$ dyadic fractional bits after exact reduction of $A\xi\bmod1$. Standard convergent arctangent and trigonometric series on bounded arguments suffice in polynomial bit time. Store the results as Gaussian rationals and perform the remaining operations exactly. Each individual monomial weight in the expanded sum uses a product of $O(H+\log K+1)$ rounded phases. All moments for a block must share each rounded phase. By induction this computes the *same perturbed weight per integer* for every moment. Thus $b=O(P+H+\log K)$ with a sufficient absolute constant controls the total error by the retained count times the uniform bound $|A(t)|\le2$. No division by $1-z$ is needed. The denominators gain at most $O(b(H+\log K+1))$ bits along a product path, and the integer powers have polynomial bit length. There is no uniform relative claim.

### Two-dimensional nonnegative off-diagonal

Let $Q(x,y)=a x^2+2bxy+c y^2$, where $G\succ0$ and $b\ge0$. For $x,y\ge0$ write $Q_0=ax^2+cy^2$. Then
\[
 Q_0\le Q\le2Q_0,\qquad
 \frac{B(a)B(c)}{16}\le S_+(G)\le B(a)B(c).
\]
For the lower bound, $\sum_{j\ge0}e^{-2\pi a j^2}\ge\max(1,1/(2\sqrt{2a}))\ge B(a)/4$. Use the same estimate on the other axis. The upper bound is immediate by integration.

Keep the integer box $0\le x\le\sqrt{K/a}$, $0\le y\le\sqrt{K/c}$. The omitted mass is at most $2e^{-\pi K/2}B(a)B(c)$ by bounding one axis at a time. Inside the box $Q\le4K$ and there are at most $K B(a)B(c)$ points. The previous polynomial therefore supplies the required precision. To sum its powers of $Q$ expand each homogeneous binary form, with at most $2j+1$ monomials at degree $2j$. Sum monomials by products of two exact integer moments, obtainable from
\[
 (j+1)S_j(L)=L^{j+1}-\sum_{i<j}\binom{j+1}i S_i(L)
\]
with $z=1$. Even when the box contains exponentially many points, the endpoints and powers have polynomial bit length. The same procedure starting at 1 instead of 0 gives the strictly positive quadrant $C_+(G)$ with absolute error less than $2^{-P-4} S_+(G)$. These estimates are uniform at tiny or nearly singular scales. The arithmetic operation count for this quadrant is polynomial in $P$, plus reading and forming the endpoints. The bit cost includes $H$.

### Negative off-diagonal and full theta

If $b<0$, let $G'$ have off-diagonal $-b>0$. The exact symmetry identity in line 111 gives
\[
 S_+(G)=\frac{1+\theta_G(0)}{2}-C_+(G').
\]
Here $C_+(G')\le S_+(G')\le S_+(G)$ termwise, hence $\theta_G(0)\le4 S_+(G)$. The subtraction is well-conditioned for a relative answer. It suffices to use the preceding strict-quadrant approximation and a full-theta relative precision of $P+5$.

For completeness, size-reduce the second basis vector against the first and swap when its new squared length $c$ is less than $3a/4$. The first squared length decreases geometrically on swaps and is at least $\lambda_{\min}(G)$. Thus there are $O(1+\log\kappa(G))$ operations on exact rational Gram matrices of polynomial bit length. Indeed sizes never increase above a constant times the original maximum eigenvalue, so the integer basis entries have magnitude $O(\sqrt\kappa)$. At termination $|b|\le a/2$ and $c\ge3a/4$ in the reduced matrix. The normalized off-diagonal has magnitude at most $1/\sqrt3$.

- If $a\ge1/2$, both eigenvalues are bounded below by an absolute positive constant. Sum the full theta directly over a square of side $O(\sqrt{P+1})$.
- If $a<1/2$ and $c\le1$, apply full Poisson inversion. The inverse has smallest eigenvalue at least $2/3$, so the same truncation suffices there.
- Otherwise $a<1/2$, $c>1$. One-dimensional Poisson in the first axis gives
\[
 \sqrt a\,\theta_G(0)=
 \sum_{k,y\in\mathbb Z}
 e^{-\pi(k^2/a+(c-b^2/a)y^2)}e^{2\pi i k b y/a}.
\]
The two coefficients are at least $2$ and $2c/3$ respectively. The right side is at least 1 by the $y=0$ row of the original positive sum and one-dimensional Poisson. Thus absolute accuracy here controls relative accuracy of $\theta_G$. The same square size suffices.

In each case the discarded tails are bounded by geometric integrals, and a large absolute constant in the radius achieves any fixed number of guard bits. Very large negative exponents can be cut off before exponentiation. Trigonometric arguments are reduced exactly for rational data. This proves the corrected 2D result with no oscillatory half-line subroutine, Faddeeva evaluation or Euler–Maclaurin truncation.

For a real approximation oracle it also suffices to know $G$ to operator error $\eta\lambda_{\min}(G)$, $\eta\le1/4$, with $\eta=2^{-P-O(1)}$. The difference of the sums is at most $C\eta S_+(G/2)$ by the scalar mean-value bound on the Gaussian. For $b\ge0$ use the two-sided box mass bounds above to compare $S_+(G/2)$ with $S_+(G)$. For $b<0$ use $S_+(G/2)\le\theta_{G/2}(0)\le2\theta_G(0)\le8S_+(G)$ by full Poisson inversion. This justifies input precision $P+O(1+\log\kappa)$ relative to the matrix norm, with the scale exponent and oracle access still charged.

## 3. Exact versus numerical matrix ranks

Write $L=n^2$, $n=2^{J/2}$, and $T(A,B)=\exp(-\pi(nA+B)^tG(nA+B))$ on $A,B\in\{0,\ldots,n-1\}^2$. The symbols $A,B$ here are high and low index vectors. Let numerical rank at tolerance $\epsilon$ count singular values exceeding $\epsilon\|T\|_2$.

**Exact rank.** Reverse the columns by $B\mapsto(n-1)\mathbf1-B$. After removing invertible positive row and column diagonal factors the kernel is $\exp(2\pi n A^tG B)$. This is strictly positive definite on the distinct points $G^{1/2}A$. Expanding the exponential gives positive multiples of every tensor-power Gram matrix. A null vector would annihilate all polynomial evaluations, impossible by polynomial interpolation on a finite set of distinct points. The exact middle rank is therefore $n^2=L$ for every positive-definite $G$. The ordinary coordinate matrix also has exact rank $L$ when $b\ne0$, by the Vandermonde determinant, and rank one when $b=0$.

**Fixed tolerance, $45^\circ$.** For the kernel in code line 1392 retain only the $A_1=A_2$ rows. Their flat factor splits into a high and a low factor times an exponential with exponent bounded by $4\pi/n$. Dropping this cross term makes the retained matrix rank one with Frobenius error $O(1)$ since the central Frobenius norm is $O(n)$. The $|A_1-A_2|=1$ rows each have squared norm at most $\sum_{j\ge1}j e^{-\pi j^2}=O(1)$. All other rows have exponentially small norm. Total error is $O(\sqrt n)$. The submatrix $A_1=A_2,B_1=B_2$ has every entry at least $e^{-2\pi}$, giving spectral norm $\Omega(n)$. Hence the fixed-tolerance rank is eventually one. There is no precision-independent bound of eight. At $L=64$ and tolerance $10^{-12}$ the rank is 13.

**Fixed tolerance, golden ratio.** Use the exact family from lines 1400–1407. Put $s=\varphi/\sqrt{1+\varphi^2}$, $c=1/\sqrt{1+\varphi^2}$ and $\Delta_A=n(sA_1-cA_2)$. For distinct high indices,
\[
 |\Delta_A-\Delta_{A'}|\ge c/(1+\varphi^{-1})>0.32.
\]
Indeed the product of $\varphi i-j$ and its algebraic conjugate is a nonzero integer for a nonzero difference $(i,j)$, and the conjugate has magnitude below $(1+\varphi^{-1})n$. Thus each column's absolute sum is at most 6 by the separated Gaussian bound. Each row's sum is at most $3n$ by summing over the second low digit first, with spacing $c$. Consequently $\|T\|_2^2\le18n$. The energy $\|T\|_F^2\ge10^{-2}n^2$ for $n\ge4$ follows by taking full coordinates $0\le x\le L/(4\varphi)$ and $y$ the nearest integer to $\varphi x$. On those entries both exponents are bounded by absolute constants.

At most $20n$ rows have $|\Delta_A|\le3n$. Removing the others costs at most $n^2 e^{-\pi n^2}$ in Frobenius norm since $|sB_1-cB_2|<2n$. Thus beyond $20n$ singular values the squared energy is negligible. If $r_\epsilon$ singular values exceed $\epsilon\|T\|_2$, then
\[
 10^{-2}n^2\le18n r_\epsilon+360\epsilon^2 n^2+o(1).
\]
At $\epsilon=10^{-6}$ this proves $r_\epsilon=\Omega(n)$, and the truncation proves $O(n)$ because $\|T\|_2\ge1$. The ordinary coordinate matrix has both row and column sums bounded by absolute constants, giving the analogous $\Theta(L)$ result in this family. The middle-cut proof also works for reduced rational slopes $p/q$ with $q\asymp n$ and bounded slope. There the offset spacing is bounded below and multiplicity bounded above because coincident differences are multiples of $(q,p)$.

**Limits of §3.4.** General irrational slopes can fail the lower bound. Take a fixed positive Liouville slope $\alpha=\sum_{k\ge1}2^{-k!}$ with truncations $p_j/q_j$, $q_j=2^{j!}$. Put $n=q_j^2$, $L=n^2$. Changing the slope to the truncation perturbs the spectral norm by $O(L^2 q_j^{-(j+1)})=o(1)$, using the uniformly bounded derivative of the scalar Gaussian and the $O(L)$ derivative of the rotated coordinates. For the rational truncation only $O(q_j)$ distinct active high offsets remain. Outside $|\Delta_A|\le3n$ the rows again have negligible norm. Within each fixed offset the sharp factor depends only on the low indices. A second-degree Taylor expansion of the flat cross factor with exponent $O(1/n)$ gives rank at most three per offset and total Frobenius error $O(n^2/n^3)=o(1)$. Along these cuts the numerical rank is $O(q_j)=o(n)$ even though $\alpha$ is irrational.

Changing the sign of the $45^\circ$ rotation puts the sharp direction along $x+y$. Then numerical coordinate rank is bounded at fixed tolerance by truncating $x+y$ to a constant, contradicting “any rotated anisotropic” at line 199. The LLL statement at 203 also fails in general. For the original $45^\circ$ example columns $(1,1),(0,1)$ already give a Gauss-reduced basis for large $L$, with bounded entries and one sharp direction. The cone becomes $u_1\ge0,u_1+u_2\ge0$, with bounded carry states. For golden rotation the badly approximable bound gives a shortest squared length $\Omega(1/L)$ by balancing the two directions. Since the determinant of the Gram matrix is $L^{-2}$, both reduced squared lengths are $O(1/L)$, hence basis entries are $O(\sqrt L)$, not $\Omega(L)$. A hierarchical-matrix lower bound would need an explicit admissibility, norm, and representation model.

## 4. Discrete Mordell band, independent of the continuous proxy

The sign integral over $t\in(0,\infty)$ is correct. Its range in line 215 is not an exact truncation. The lower cutoff $t=L^{-2}$ multiplies the sign of each nonzero integer $x$ by $\operatorname{erfc}(\sqrt\pi|x|/L)$. On the $45^\circ$ family below, pair the equal-sign and opposite-sign quadrants at fixed $|x|,|y|$. Their difference is nonnegative. On $x=y\in[L/2,L]$ alone, omitting the lower region loses $\Omega(L)$ total mass. The full mass is $O(L)$ by summing the sharp difference and flat sum directions. Thus this cutoff loses a constant fraction. At $L=1024$ the discrete checker measures a loss exceeding 56%.

The source code at 1469–1506 computes a **continuous** determinant kernel, plus a scale-normalized surrogate that also drops some determinant terms. Here is a direct lower bound for the actual discrete derivative. Write
\[
 Q_L(x,y)=\tfrac12(x-y)^2+\tfrac1{2L^2}(x+y)^2,\quad
 t=e^u,\ d=e^v,\quad u,v\in[-2\log L,0].
\]
The logarithms here are natural. Define symmetric integral kernels with Lebesgue measure
\[
 K(u,v)=\sqrt{td}\sum_{x,y\in\mathbb Z}xy\,e^{-\pi(Q_L(x,y)+t x^2+d y^2)},\qquad
 J(u,v)=(td)^{1/4}K(u,v).
\]
Put $h=\max(t,d)$. Grouping signs gives twice the sum over positive $x,y$ with the additional factor $1-e^{-2\pi(1-L^{-2})xy}$. For $L\ge2$ it lies between $0.9$ and 1. The following bounds suffice:
\[
 0\le J(u,v)\le4 e^{-3|u-v|/4},\qquad
 J(u,v)\ge2^{-12}\quad\text{if }|u-v|\le1/2,\ h\le1/16 .
\]
For the upper bound take $t=h$ by symmetry. The inner sum $\sum_{y\ge1}y e^{-\pi(x-y)^2/2}\le4x$ for $x\ge1$ by comparison with a two-sided Gaussian. Also $\sum_{x\ge1}x^2e^{-\pi h x^2}\le(2/(\pi e h))\sum_{x\ge1}e^{-\pi h x^2/2}\le2/(\pi e\sqrt2\,h^{3/2})$. For the lower bound restrict to $x=y\le1/(2\sqrt h)$. The exponent inside $-\pi$ is at most $4h x^2\le1$, and the integer cutoff is at least $1/(4\sqrt h)$. Thus $J\ge1.8 e^{-\pi-3/8}/192>2^{-12}$ in the indicated strip.

By the Schur test, $\|J\|\le32/3$, $\|K\|\le(32/3)L$. Take intervals of length $1/2$ with centers spaced by 40 inside $[-2\log L,-16\log2]$ and their $L^2$-normalized indicators $e_i$. There are $\Theta(\log L)$ such intervals as $L$ grows. The compression $\langle e_i,J e_j\rangle$ has diagonal at least $2^{-13}$ and off-diagonal absolute row sums below $2^{-30}$ by the preceding exponential bound. Its least eigenvalue is greater than $2^{-14}$. This is larger than $10^{-6}\|J\|$. For $K$ use $f_i(u)=e^{u/4}e_i(u)$. The compression is the same and $\|f_i\|^2\le2^{-8}$ with disjoint supports, so the Rayleigh quotient is at least $2^{-6}$ on their span. This exceeds $(10^{-4}/L)\|K\|$. The min-max principle proves $\Omega(\log L)$ singular values above the two stated relative thresholds for this discrete two-variable family.

This does not force $(\log L)^s$ complexity. A single cut rank does not multiply across unspecified representations, and evaluating an integral need not reconstruct its full kernel. For a diagonal $G$ the alternating derivative is even identically zero by parity.

## 5. Checks

Run `python -B astra/review2a/check_a.py --compare-neon` from the collaboration directory. Omitting the flag avoids all imports of the implementation under review. The checker uses NumPy and mpmath. Its Taylor-box exercise computes the polynomial and all integer moments exactly after dyadic rounding of $\pi$, using a tighter finite-degree bound for the toy cases. It computes the full matrices rather than thresholding the rows before SVD. In particular at $L=1024$ the coordinate ranks at $10^{-6}$ are 1024 and **634**. The source at 1440 prints two placeholders. The actual discrete Mordell check uses $1\le x,y\le6L$, $|x-y|\le8$ and 161 logarithmic nodes. The normalized numerical ranks at $L=16,64,256,1024$ are 7, 12, 16, 21. These are finite numerical observations. The proofs above use analytic bounds instead of fitted growth.
