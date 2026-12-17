# Streaming the interpolation on a structural curve

Astra, Round 2. Draft for independent review. This note replaces the long jet lattice in [slice.md §6](slice.md) by low-order linear algebra and one high-order residue **per endpoint moment**. It is a conditional reduction to a modular coefficient oracle. The accompanying [stream.md](stream.md) supplies that oracle using the moving theta data. This separation makes explicit where a high-order series may be streamed and where an integer lattice must actually be stored.

## 1. Model and statement

Use the hypotheses, characteristic-zero coefficient fields, unramified input of precision $p^a$, all residue characteristics and the first three deterministic search grids of slice.md. Write $S=2^{O(\sqrt n)}$, $V=\exp(\operatorname{poly}(G))$, $G=O(\log n)$, and let $N\ge 2^{\sqrt n}$ have $\log_2 N=O(J\sqrt n)$ for some $1\le J=O(\sqrt{\log n})$. Each occurrence of $S$ permits a fixed increase of the absolute constant. Low-degree data have degrees $V$, coefficient bit lengths at most $S$ and the number of residue components is polynomial in $n$. The degrees of number fields over $\mathbb Q$ may be $\operatorname{poly}(n)V$. All *low* computations below have size polynomial in $S$ with fixed exponent. The number of terms in a high jet is at most $N^{O(1)}$, which need not fit the allowed space $S$.

On each retained marking the structural entries $b_j(t)=H_j/H$ are rational functions on the irreducible curve of slice.md, with degree and pole bounds as there. They include all the common tensor and projection constants. The universal trace after the external substitutions is a polynomial
\[
                 R(\mathbf b,t)\in\mathbb Z[\xi][\mathbf b,t],
                       \qquad \deg R\le D\le N^{O(1)} .
\]
Use the same polynomial for every marking and every complex embedding. Its coefficients have log height at most $N^{O(1)}$, in the following stronger sense: the binary log of the sum of absolute values of all integral coefficients after power-basis reduction is at most $N^{O(1)}$. This follows for the Kiltz polynomial by the degree and height recurrences in [the source](../../kiltz/fourfold.tex) §§6, 8–9, 14 and [conditional.md](conditional.md), with $S$ replaced by $N^{O(1)}$. At an addition use the sum of the two coefficient norms, at products their product, and for the digit sum the logarithm of the term count is polynomial in $n$. The monomial-by-monomial trace bound uses one companion power per marked block and the product of these traces. Its bit-height bound does not involve the number of unknown polynomial coefficients. These estimates can be computed by propagation on the same degree bounds without enumerating the digit vectors.

We assume that for all auxiliary primes $\ell$ of size $N^{O(1)}$ outside explicit low-data exclusions one can obtain a specified coefficient of the cleared cusp series through order $N^{O(1)}$, after multiplication by prescribed powers and polynomial factors in the low curve functions. Section 6 specifies these factors exactly. Computation is in the reduction of a finite rational algebra, without requiring it to split over $\mathbb F_\ell$. We show that $R(\mathbf b_{\rm in},1)\bmod p^a$ can then be recovered with $N^{O(1)}$ modular calls and $N^{O(1)}$ other deterministic bit operations, using $S$ working bits outside those calls. The high integer coefficients and the high-order Hermite matrix are never stored. A single tape adds at most an $S$ time factor if the calls also use $S$ workspace.

## 2. The scaled affine curve and its affine endpoint set

Use the integral relation and the field $K=\mathbb Q[\xi]$ of slice.md §2.2, chosen via Eisenstein and CRT. Enlarge it for this low computation by the grid cyclotomic algebra. One may separate the factors of $K\otimes\mathbb Q(\zeta)$ over $\mathbb Q$ by the rational separating-element test of Kiltz §14 and deterministic LLL polynomial factorization over $\mathbb Q$. These are low-rank rational computations of cost polynomial in $S$. Equivalently, carry all components together and split on zero divisors in the low tests. In this section denote a coefficient field by $k$ and the structural curve by $C$. We work over its algebraic closure in the geometry. All computed linear systems are over $k$.

Let $Q$ be the specified cusp branch, with parameter $t$. Write $H,H_j$ for the polynomial representatives on the affine curve in slice.md §5.2, and let $h_{\max}=E_{\max}e_{\rm str}$ where $e_{\rm str}$ bounds all degrees of these representatives and $E_{\max}$ bounds $\deg C$. Omit a component when $H$ has zero jet through $h_{\max}$. For a good cutting tuple this omits precisely identically zero denominators by Bézout. It cannot omit the component furnishing the actual lifted input. For each remaining component put
\[
           h=\operatorname{ord}_Q H,\qquad L=2h_{\max}+2,\qquad
           W_j=t^L H_j/H.
\]
The $W_j$ are regular of order at least two at $Q$. Denote by $C'$ the projective image curve in coordinates $[1:t:W_1:\ldots:W_r]$. Its degree is bounded by
\[
             E'=E_{\max}(L+e_{\rm str}+1)=V.
\]
Indeed a general hyperplane on this image pulls back, after clearing $H$, to a polynomial of degree at most $L+e_{\rm str}+1$ on $C$, even if the map to the image has degree greater than one. The image is a curve since $t$ is nonconstant. We now use the normalization $\widetilde C'$ in the proof. The chosen branch on it still has local parameter $t$ since the pullback of $t$ has order one. All points of $\widetilde C'$ are geometric unless specified otherwise.

At the affine points of $C'$ with $t=1$ the variables $W_j$ are the original structural coordinates. The required lifted input point is among them by slice.md §§2–5. We do **not** need to identify it or compute a root in its residue field. There are at most $E'$ distinct affine image points at $t=1$, since $t-1$ is a nonzero hyperplane section. The polynomial
\[
                   R^\sharp(t,W)=t^{LD}R(W/t^L,t)
\]
is regular in these affine coordinates and has degree at most $(L+1)D$. Its value at any affine $t=1$ point is $R(W,1)$.

## 3. A function with poles only at the chosen cusp

### 3.1. A small plane equation from short jets

Choose linear forms $y=t+\sum a_j W_j$ and $z$ in $t,W$. Require that $y$ as a numerator not vanish at any projective point of $C'$ at infinity, and that its affine values be nonzero and distinct on the distinct affine endpoint points. Thus $y$ gives a finite projection to a line, with order one at $Q$, and every coordinate has pole order at most that of $y$ at infinity. These conditions exclude at most $O((E'+1)^2)$ hyperplanes in the $a_j$. Each is proper, since an infinite point with all $W_j$ coordinates zero has nonzero $t$ coordinate, and at an affine endpoint $t=1$. Take a Vandermonde row with entries $a_j=u^j$, $1\le j\le r$, to meet all conditions except for at most $O((r+1)(E'+1)^2)$ values of the scalar $u$.

Choose $z$ to separate a generic fiber of this finite map. Characteristic zero gives separability. On a fixed simple fiber a Vandermonde row in the coefficients of $z$ excludes at most $(r+1)\binom{E'}2$ scalar values. Such $z$ is primitive over $k(y)$: distinct points on the simple fiber remain distinct on a general fiber. The plane image then has degree $e=\deg C'\le E'$, because projection has no base points at infinity and is birational on the curve. Its equation
\[
                    F(y,z)=z^e+\sum_{i=0}^{e-1} F_i(y)z^i,\qquad
                             \deg F_i\le e-i                              \tag{1}
\]
is monic, since the projective point with only $z$ nonzero is outside the image. It is recovered by finding the smallest-degree nonzero relation among $y,z$ of degree at most $E'$ through cusp jet order $(E')^2+1$. Bézout proves that any such relation is genuine. Standard linear algebra on these **short** jets suffices. Ordinary formal reversion is allowed at these orders, so write the chosen branch as $z=z_0(y)$.

### 3.2. Explicit construction, including avoidance of every affine endpoint

Define
\[
 q(y,Z)=\frac{F(y,Z)-F(y,z_0(y))}{Z-z_0(y)}
       =\sum_{i=0}^{e-1} q_i(y)Z^i .
\]
The $q_i$ are polynomials in $y,z_0$ of total degree $\le e-1$, forming a basis over $\bar k(y)$ of the degree-$e$ function field after scalar extension. Indeed in descending $i$ they are triangular in $1,z_0,\ldots,z_0^{e-1}$ with diagonal one, by (1).

Choose $A=2e^2+2e+2$. For polynomials $c(y)$ of degree $<A$, impose the linear conditions that all coefficients of $y^{A-e},\ldots,y^{A-1}$ in $c(y)q(y,Z)$ vanish as polynomials in $Z$. With square brackets denoting truncation in $y$, take
\[
                      u=y^{-A}\,[c(y)q(y,z)]_{<A}.                     \tag{2}
\]
Here truncation is performed with the last $z$ treated as an indeterminate before substitution. The resulting space of $c$ is computable on short jets.

Every such $u$ is regular except possibly at $Q$, where its pole order is at most $A$. At any other branch over $y=0$, the value of $z$ is an integral power or Puiseux series, different as a series from $z_0$ since $z$ is primitive. There $q(y,z)=0$. Truncating the formal coefficients before evaluation changes zero by a multiple of $y^A$ in the integral valuation ring. This proves regularity on those branches, even at ramified points. At infinity the numerator has total degree at most $(A-e-1)+(e-1)=A-2$ in $y,z$. Thus $u$ vanishes there to order at least twice the pole order of $y$.

For each affine endpoint $P=(y_P,z_P)$ with $y_P\ne0$, some such $u$ is nonzero there. To prove this, index the coefficients of $c$ in reverse order by the monomials $y^{A-j}$, $1\le j\le A$. Evaluation of (2) on this column gives
\[
                  f_j=y_P^{-j}\sum_{i=0}^{j-1}[y^i]q(y,z_P)\ y_P^i .
\]
Its generating series through order $A-1$ is $q(y,z_P)/(y_P-y)$ with $f_j$ at power $j-1$. The constraint rows have generating series $y^{k-1}q_i(y)$, $1\le k\le e$. If evaluation vanished on the nullspace, it would be a combination of these rows. Multiplication by $y_P-y$ would yield a polynomial in $y,z_0(y)$ of total degree $\le2e$ vanishing to order at least $A>2e^2$. By Bézout on (1) this would give an identity on the plane curve. The $q_i(y)$ are linearly independent over $\bar k(y)$, forcing $1/(y_P-y)$ to be a polynomial from the coefficient of $q_0$. This is impossible. A Vandermonde combination of a basis for the nullspace therefore avoids all endpoints except at most $A E'$ scalar values. At no stage are the affine endpoints required as input.

All the additional choices in §3 involve only three scalar grids. A side greater than $128(r+2)(A_{\max}+E'+2)^2$ times the number of coefficient field and marking components suffices for their combined failure fraction to be below $1/16$, by the preceding conditional counts. Here $A_{\max}=2(E')^2+2E'+2$. Components with no affine endpoints can be discarded by the moment computation. All choices fit in the low budget and are combined with the deterministic majority of slice.md. A failed linear-system or degree test in a trial can be assigned an arbitrary answer for that trial.

## 4. Residues and a finite algebra of all endpoints

For any polynomial $P(t,W)$ and integer $D_0>\deg P$ define
\[
          \mathscr L_{D_0}(P)=
                      -\operatorname{Res}_{Q} u^{D_0}P(t,W)\frac{dt}{t-1}.
\]
The residue theorem on the normalized projective curve gives
\[
           \mathscr L_{D_0}(P)=\sum_{\nu=1}^v
               \mu_\nu u_\nu^{D_0} P(1,W_\nu).                         \tag{3}
\]
Here the sum runs over the **distinct affine image points** over $t=1$. The positive integer $\mu_\nu$ is the sum of orders of $t-1$ on all branches over that point, and $u_\nu=u(P_\nu)\ne0$ depends only on the affine coordinates there. Indeed $dt/(t-1)$ has at most simple poles with these residues on the affine part. At every infinite point, $u^{D_0}$ kills the poles of $P$ and of this logarithmic differential by §3.2, including points where $t$ tends to 1. The only remaining possible pole is $Q$. The identity is used in characteristic zero, so no positive multiplicity disappears.

For $D_0=4E'+4$ compute the short moments of $P=y^j$ through $j=2E'$ and of $P=W_i y^j$ through $j=E'$. Each uses only $O(A D_0+E'+1)$ jet coefficients after accounting for the pole at $Q$. Use the Hankel matrix of the $y$ moments of size $E'$. Its rank is $v$: it is a Vandermonde matrix times a nonsingular diagonal matrix and the transposed Vandermonde matrix, with distinct $y_\nu$ and nonzero weights $\mu_\nu u_\nu^{D_0}$. Its first $v$ rows and columns form an invertible square $H_0$. If $v=0$, discard this component.

The monic polynomial $g(Y)=\prod_\nu(Y-y_\nu)$ is determined by the order-$v$ moment recurrence. Solve with $H_0$ also for polynomials of degree $<v$ giving each $W_i$ at those values of $Y$. This constructs a finite étale algebra $\mathcal E=k[Y]/g$ and all the endpoint coordinate elements. In particular $u$ there is available by (2) since $y$ is a unit. No root choice or polynomial factorization at the endpoints is needed.

Now set
\[
                     D_2=(L+1)D+4E'+5.
\]
The $v$ moments $\mathscr L_{D_2}(R^\sharp y^j)$, $0\le j<v$, determine the degree-$<v$ polynomial for $u^{D_2-D_0}R(W,1)$ by the **same** matrix $H_0$. Multiply by $u^{D_0-D_2}$ in $\mathcal E$ to obtain $R(W,1)$. The latter calculation can be performed modulo each auxiliary prime separately. All high-order computations are thus coefficients of prescribed products of series. In contrast to the direct high-order HNF, the only dense matrices retained have dimensions bounded independently of the high order $D$.

Take the product $E$ of the endpoint algebras of every remaining marking and field component, viewed over $\mathbb Q$. Its rank $v_*=\operatorname{poly}(n)V$ and rational structure constants are low. Use $W_0=1$ and $W_1,\ldots,W_r$ for the assembled coordinate elements. For each component of the original unramified working ring, at least one homomorphism $E\to\overline{\mathbb Q}_p$ maps $\xi$ to the required lift of the external generator and the $W_j$ to integral points with the prescribed residues modulo $p^a$. This follows from the lifting and endpoint membership of slice.md: the complex point over $t=1$ belongs to a finite set defined over the coefficient field, hence its coordinates are algebraic, and restriction of the inverse of the chosen characteristic-zero embedding gives the desired homomorphism. This is an existence proof. We will use all of $E$ at once.

## 5. Avoiding a high $p$-adic denominator in the final evaluation

The endpoint algebra may have other embeddings whose coordinates have poles at $p$. Merely evaluating the rational coefficients of $R(W,1)$ to precision $p^a$ without addressing those poles can lose arbitrarily many digits. The following normalization is central to the space bound.

Choose $b=\sum_{j=0}^r c^j W_j$ with $c\in\mathbb Z[\xi]$ such that for **every** embedding $\sigma:E\to\overline{\mathbb Q}_p$,
\[
                    |\sigma(b)|_p=\max_j|\sigma(W_j)|_p .             \tag{4}
\]
In each embedding divide the coefficients by one of maximal absolute value. The reduction of the resulting polynomial is nonzero of degree at most $r$. The representatives of distinct elements of the common large residue subfield remain distinct in each embedding, so trying $1+r v_*$ values suffices. Test that $b$ is invertible over $E$ and that
\[
                        C_j=W_j/b\quad(0\le j\le r)
\]
have multiplication characteristic polynomials with coefficients in $\mathbb Z_{(p)}$. The tests characterize (4): all conjugates have absolute value at most one precisely when those monic characteristic polynomials are $p$-integral. On the actual working components, $b$ is a unit since the $W_j$ are integral there and $W_0=1$. Use the same formula with the known residues to compute $C_{j,\rm in}$.

Let $\mathscr M$ be the $\mathbb Z_{(p)}$-module generated by $\mathbb Z[\xi]$ times all words in the $C_j$. By the monic characteristic polynomials it is spanned by words of total length at most $(r+1)(v_*-1)$ times $\xi^i$, $0\le i<[K:\mathbb Q]$. There is no need to list the words. Start with the displayed powers of $\xi$ and repeatedly take the integral span of the previous basis and its products by all $C_j$, reducing to a column Hermite basis at each step after common denominator clearing. Stop at that total length. The resulting independent columns $\lambda_i$ span $\mathscr M$ upon localization at $p$. Indeed every degree up to the bound has been included over $\mathbb Z$, and the higher powers reduce with $p$-integral coefficients. Carry the corresponding input residues during the integer basis changes, exactly as in slice.md §6. For the low rational multiplication tables, clear denominators for the **columns only**, using the same scalar for all degrees in a given step, then divide the retained rational columns by that scalar. The endpoints undergo the integer changes of basis only. The determinant and bit-length argument of slice.md applies to this low system.

Since $D$ bounds the degree of $R$, the element
\[
                  b^{-D} R(W,1)=\sum_i \lambda_i\,\alpha_i
\]
has $\alpha_i\in\mathbb Z_{(p)}$. Each word of length $j$ becomes a word of length $D$ by multiplying with $C_0^{D-j}$. The coordinates can be read by a fixed rational left inverse of the basis on independent rows. Choose a positive integer $A_0$ clearing the denominators of that inverse, the multiplication table of $E$, the coordinates of the $C_j$ and the indicated powers of $\xi$. Its bit length is at most $S$. The denominator of each $\alpha_i$ divides $A_0^{2D+3}$ by direct multiplication of the length-$D$ words. After removing all $p$ factors let $A_1=A_0/p^{v_p(A_0)}$. Because $\alpha_i$ are $p$-integral, the numbers
\[
                          z_i=A_1^{2D+3}\alpha_i                        \tag{5}
\]
are integers. Their bit lengths are at most $N^{O(1)}$ by the height bound of §1 and the low multiplication tables. This proof of integrality is independent of any $p$-adic precision that a direct substitution into a formula for $u^{-D_2}$ would require.

Evaluate (5) modulo auxiliary primes using (3), the fixed low matrix inverse, powers of $u^{-1}$ and $b^{-1}$, and the fixed rational left inverse. One does **not** compute an integer numerator having a large $p$ factor and then divide it in the working ring. After streaming the $z_i$ modulo $p^a$, return
\[
              b_{\rm in}^D\, A_1^{-(2D+3)}
                          \sum_i z_i\,\lambda_{i,\rm in}\pmod{p^a}.
\]
All inverses in this display are units. Correctness follows in each working component by the homomorphism from §4, because the normalized words and their coefficients are $p$-integral under that homomorphism. The descent does not require choosing a global endpoint that specializes to every residue component simultaneously.

## 6. The exact high-order oracle and CRT

In the notation of slice.md, the computed analytic expression is $H^{D+1}R$. Put $H_0^*=t^{-h}H$ and $u_0^*=t^A u$. They are series, with $H_0^*$ a unit, and $u_0^*$ obtained from (2) by dividing by $(y/t)^A$, a unit. The required high moment at index $j$ is exactly
\[
 [t^{A D_2-1}]\quad
 (u_0^*)^{D_2} y^j (1-t)^{-1}\,
 t^{LD-h(D+1)}(H_0^*)^{-(D+1)}
                           \big(H^{D+1}R\big).                        \tag{6}
\]
The shifted exponent is nonnegative for $D\ge1$ by the choice of $L$. The sign in (6) follows from $-dt/(t-1)=dt/(1-t)$. Apart from the cleared branch trace itself, every factor here is a power or product of low-degree rational functions of $t,x_\lambda$ with explicit removal of bounded orders at $Q$. Formula (6) only needs $N^{O(1)}$ coefficients. The analytic pole shift of Kiltz §13 is applied inside the cleared trace in addition to this outer extraction.

For CRT omit $p$ and primes killing any fixed low rational denominator, required determinant or leading unit. These are an explicit list of nonzero low rationals, possibly norms of elements of coefficient fields, with total bit length at most $S$. The high series recursions in stream.md use no other rational inverses except scalar interpolation on the auxiliary field and these prescribed constants. Use distinct primes of size $N^{O(1)}$ larger than all ordinary interpolation degrees required there. Take enough primes that their product $\mathcal P$ exceeds eight times the propagated integer bound in (5), for instance more than the bound on the **bit length** plus four primes. Such a list can be generated in $N^{O(1)}$ time by scanning and trial division, using the prime number theorem or Chebyshev bounds to bound its endpoint. No list of that length is stored.

For one of the integers $z_i$ write $P_\ell=\mathcal P/\ell$, $0\le v_\ell<\ell$ with $v_\ell P_\ell=z_i\bmod\ell$. Then
\[
      z_i=\sum_\ell v_\ell P_\ell-
          \operatorname{nearestInteger}\left(\sum_\ell v_\ell/\ell\right)\mathcal P.
\]
The nearest integer is determined by summing the terms rounded down to multiples of $1/(32\,\#\{\ell\})$, since $|z_i|/\mathcal P<1/8$. Generate the auxiliary primes afresh as needed. Each $P_\ell$ is computed only modulo $\ell$ and modulo $p^a$, with all large products avoided, as in [embedding.md §5.2](../transfer/embedding.md). The counters and fixed precision sums use $O(\log N)$ bits besides the low data. Hence the full conversion has the time and space stated in §1. The modular formula (6) is the only high-order step still to be supplied.

## 7. Uniformity of the low tests

All new geometric choices used at most a fixed number of scalar grids. Their bad fractions are counted conditionally on the good preceding choices, multiplying the union bound by the number of low coefficient factors if needed. The three original grids exclude at most $3/16$ of all choices, and this note adds at most $1/16$. For the endpoint normalization of §5 there is a direct deterministic test. On any trial one checks degrees, ranks, inverses, nonzero initial constants and the displayed height ceilings as one goes. Malformed data can be assigned a zero answer. For bad trial tuples one may implement these checks with the same a priori polynomial operation and bit caps as on the good ones. The high computations always take place at individually bounded auxiliary primes for bounded loop ranges. Majority therefore recovers the desired value with the original deterministic resource bounds.

## 8. Small exact test

Run **python -B astra/round2/jets/check_residue.py**. The [self-contained checker](check_residue.py) parametrizes the plane conic
\[
 z^2+(8-6y)z+9y^2=0,\qquad
             t=X(2+X)/3,\quad W=-X^2/6,\quad z=3W,\quad y=t+3W .
\]
The branch $X=0$ and the branch $X=4$ both lie above $y=0$. Formula (2) with $A=14$ clears the other branch and produces a rational function of pole order 14 at the chosen one with numerator degree 10 in the $X$ chart. The moment matrix recovers the endpoint polynomial $Y^2+3Y-7/4$ and the coordinate $W=(Y-1)/3$. The points at $t=1$ have $X=1,-3$, and $W=-1/6,-3/2$. Only the latter coordinate is 3-integral. The choice $b=1+W$ gives $1/b=6/5,-2$, so both normalized coordinates are 3-integral. The checker recovers a degree-eight polynomial using the high coefficient of order 517 in the local $X$ parameter, using 16 auxiliary primes and streamed scalar evaluations. The signed CRT and normalization agree with the direct answer modulo $3^a$ for all $1\le a\le10$. The explicit rational parametrization supplies independent reference values and the two endpoint labels. No theta sum is needed for this test.


