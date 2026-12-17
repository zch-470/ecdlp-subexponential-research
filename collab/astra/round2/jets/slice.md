# One algebraic curve for the structural interpolation

Astra, Round 2, draft for adversarial review. Reference implementation of the underlying mathematics is [Kiltz v1, §§3–15](../../kiltz/fourfold.tex). This note replaces dense interpolation in the structural entries by interpolation of integral polynomial values on a bounded-degree curve. The curve varies with the input. Its endpoint is a genuine characteristic-zero point having the required congruences. The argument uses the [small-grid projection refinement](projection.md) and the theta cutoff and numerical lemma as stated in the source. It is independent of the [nonsplit quotient recovery](recovery.md).

## 1. Precise scope

Take $n=3+\lceil\log_2q\rceil$, $D_*=2^{O(\sqrt n)}$, $X_n=\sqrt{n\log_2 n}$. Use $G=O(\log n)$, $s=O(\sqrt n)$ marks, a prime $m_0=O(G)$ larger than $4(12G+3)$, $m_0\ne p$, and the coherent sample hypothesis of Kiltz §3 at working precision $p^a$, $a\le D_*$. The question here is to specialize the **integral trace polynomial** of Kiltz §§8–9 at the input, given an algorithm for its cleared univariate branch traces. Every extension used in interpreting the input can be unramified. The arguments include residue characteristics 2 and 3.

The claim is a deterministic bit reduction with $D_*$ working bits, $D_*$ elementary bit operations outside the following calls, and at most $D_*$ calls of the following kinds.

1. Coherent sample evaluations at the source precision, as in the preparation of the original summation theorem.
2. The numerical lemma of Kiltz §2 with one extra ball on $G$ variables. This includes evaluating high-order theta series with **no** nontrivial digit variables. This special case may use the length-one box and divide out its known total mass over characteristic zero.
3. A cleared branch sum as in Kiltz §§12–14 on the **one-parameter** families specified below. All its scalar parameters are now univariate truncated series of degree at most $D_*$ and polynomially bounded bit size in $D_*$. The leading Fourier orders are unchanged. The initial points of the individual chart fibers can be given explicitly over $\mathbb Q$.

Consequently the structural interpolation step does not require $D_*^{G^2}$ scalar parameters or dense arrays. For fixed $G$ the third call is covered by the original enumeration and the numerical lemma; for growing $G$ the original algorithm still has $(4^G G!)^s$ branch tuples. **This note has no bound of $D_*$ on that tuple count.** The reduction does not by itself establish uniform deterministic $L_q[1/2,2]$ for general curves. If both numerical types of calls have time $2^{(2+o(1))X_n}$ and space $D_*$ on the stated families, the same time and space hold for one complete summation. Single-tape scans of $D_*$ bits preserve those estimates.

Write $V=\exp(\operatorname{poly}(G))$ for changing effective bounds of much smaller size than $D_*$. In particular $V^{\operatorname{poly}(G)}=V$, and $\operatorname{poly}(D_*)=D_*$. When a degree estimate below is $V$, we explain how to bound it without computing an implicit moduli ideal. This distinction matters because an exponent $G^2$ on $D_*$ would not satisfy the advertised space bound.

### Idea

Let $\mathscr T$ be the projective closure of the level-$4m_0^2$ theta constants. We will use an irreducible curve of degree $V$ in $\mathscr T\times\mathbb A^1$ (in the affine coordinate chart specified below). At $t=0$ it has a formal branch with diagonal parameters $t(1+\cdots)$ and off-diagonal parameters $1+\cdots$. At $t=1$ its closure contains the normalized input to working precision. A polynomial of degree $D_*$ on its coordinates is determined, as a function on the curve, by a single jet of length $D_*$. We generate the lattice of attainable jets by successive products of coordinates and Hermite normal form, carrying the corresponding input values modulo $p^a$. The selected curve need only be good on more than half of a bounded deterministic search grid. Absolute irreducibility and the good endpoint are certified in the proof. No computation of Chow forms or of the unknown point in complex periods is needed.

## 2. Removing the arbitrary projective basis

Put $b=4^G$ and $\mathcal L=4L$ on the input principally polarized abelian variety. Start with the level-four coordinates supplied by Kiltz §4, including $\theta(2z)$, or with any computed basis and the linear functional giving $\theta(2z)$. Make the following projective normalization on the labeled $A[m_0]$.

1. Select $b$ grid vectors forming a basis modulo $p$, and transform them to the coordinate axes.
2. For each $i>1$ take a grid point at which coordinates 1 and $i$ are both units. Such a point exists, because their nonzero product is a section of $8L$ and restriction to the full grid is injective by [the small-grid bound](projection.md#1-a-grid-of-prime-order-og-suffices). Rescale coordinate $i$ to agree there with coordinate 1.
3. Normalize the common scalar of the basis by a chosen nonzero coordinate $c$ at the origin. For storing the projective grid itself, divide each column by a specified unit coordinate in it.

These chart choices use only nonzero minors and entries on the special fiber and remain valid on the lift. Step 2 fixes all diagonal ambiguities from Step 1. In particular the resulting **projective** configuration $\mathcal X=(X_1,\ldots,X_U)$, with $U\le b m_0^{2G}$ affine entries, is intrinsic to the marked polarized variety on this chart. It is independent of individual evaluation frames. Denote by $F$ the basis of actual sections after Steps 1–3, with $F_c(0)=1$. Recovering the original distinguished section requires only a known row acting on $F$ computed in the input ring. We can run the trace for each of the $b$ coordinate rows and take this linear combination at the end.

For addition and projection choose minors in this normalized basis exactly as in [projection.md](projection.md). The entries $\mathbf b$ consist of the two addition tensors, $F(0)$, and the characteristic and coordinate polynomials of the low-degree projection. In a universal complex basis $F=\mathsf G\Theta/\gamma$ they are ratios $H_j/H$ of polynomials in completed grid entries, $\mathsf G$ and projection forms. The chart data, degrees, heights of the integer formulas and circuit sizes are bounded by $V$, by the determinant constructions of projection.md. No full monomial expansion in $\mathsf G$ is performed. These entries depend on the rigidified level-four bundle and normalized basis. For the binary and ternary identities all changes of coherent frames cancel by the quadratic law on the free grid labels. Homogeneous coordinate relations use only a common row scaling.

### 2.1. A smooth input chart to first order

The moduli of principally polarized $G$-folds with a raw ordered full level-$m_0$ basis are smooth of relative dimension
\[
                              d=G(G+1)/2
\]
over $\mathbb Z[1/m_0]$. See [Katz, proof of Theorem 11.0.3, p. 323](https://web.math.princeton.edu/~nmk/RMFEM.pdf#page=332). We use the raw level scheme because the ordering does not fix a symplectic pairing. The level-four line is intrinsic: for a principal polarization $\lambda$, the square of the pullback of the Poincaré bundle by $(1,\lambda)$ gives the rigidified $4L$ by the square formula for symmetric $L$. Thus deforming a marked polarized variety does not require deforming a chosen theta characteristic, even at $p=2$.

**Claim.** The configuration map on the chart just constructed has injective tangent map at every special-fiber point of the chart.

Indeed consider a first-order deformation over algebraically closed dual numbers with the same normalized projective grid. The kernel of evaluation of ambient quadrics on the grid is the degree-two part of the embedded ideal. Normal generation gives the surjection onto sections of $8L$, and restriction has a unit full-rank minor by grid injectivity. These assertions lift by the same minors and base change of sections of ample line bundles on abelian schemes. The quadrics therefore remain constant as a submodule. The embedding by $4L$ has ideal generated by quadrics in every characteristic, by [Caucci, Corollary 1.2 with syzygy index 1](https://arxiv.org/pdf/1902.07774), since the basepoint-freeness threshold is at most $1<4/3$. These quadrics cut out the constant embedded variety also to first order: in each degree the homogeneous ideal commutes with reduction by normal generation and local freeness of the section module, and Nakayama applies to generation by quadrics. Equivalently all constant defining quadrics vanish on the deformation and a closed subscheme of the constant flat scheme with the same reduction and flat quotient must coincide with it. The origin and marked points are fixed by the labeled grid. The abelian group law is fixed by rigidity of pointed isomorphisms of abelian schemes. The polarization homomorphism has no infinitesimal variation on a fixed abelian scheme, by the same rigidity. This proves the claim.

Consequently a generic $d$-tuple of linear combinations
\[
                  \rho_i=\sum_{j=1}^U h_i^{j-1} X_j,\qquad i=1,\ldots,d       \tag{1}
\]
has invertible differential at the input in the residue field. The Vandermonde rows span over the algebraic closure. The determinant has degree at most $d(U-1)$ in the $h_i$. Take the $h_i$ from a grid of at least $16d(U+1)$ distinct elements of the large common residue field. At most a $1/16$ fraction of tuples fail. This is a counting argument for the proof, so the unknown tangent map need not be computed.

### 2.2. Exact lifting of the endpoint constraints

Fix an integral monic relation for the external generator $\xi$ of the working unramified power-basis ring, of degree $n^{O(1)}$ as in the input hypothesis. One may take an integral monic lift of its separable residual relation and lift its chosen generators by Hensel. If desired choose the lift Eisenstein at a different prime by CRT, so $K=\mathbb Q[\xi]$ is a number field. Its $p$-adic realization may have several components. The coefficient representation in $\mathbb Z[\xi]$ surjects onto the working residue algebra through precision $p^a$. Lift the $h_i$ and all input scalars in this representation. Use the same representatives in every marking. Fix
\[
              a_i=\widehat{\rho_i(\mathcal X)}+p^a z_i,\qquad z_i\in\mathbb Z . \tag{2}
\]
These are characteristic-zero constants, polynomial in the external power-basis generator. The integers $z_i$ will be varied over a grid of side $V$.

If (1) has invertible differential on a given residue component, then for **every** choice (2) there is a characteristic-zero marked principally polarized variety lifting the working input modulo $p^a$ on that component and satisfying $\rho_i=a_i$ exactly. The map to the $d$ affine coordinates (1) is étale at the point by smoothness and the invertible differential. Use Hensel lifting over the complete unramified base, enlarged to the finite unramified extension interpreting the original geometric data if needed. Begin at the original mod-$p^a$ point, so the normalized basis, structural entries and marked grid have the correct congruences. The projection forms used to compute the structural entries at the endpoint are the fixed external representatives of the ones chosen on the input.

Only the structural entries are lifted by this device. The $s$ projected marks, the scalars of the mixed frames, the coefficients of $\omega$, and the final row giving the distinguished coordinate can be lifted as arbitrary external representatives. Kiltz's cleared polynomial is integral in these data before specialization. In particular there is no demand that the $s$ projected marks remain actual points of the perturbed abelian scheme. This is exactly where the subsequent branch trace is still needed.

## 3. A bounded-degree theta variety

Put $N=4$, $L_0=N m_0^2$, $B=L_0^G$ and define
\[
 \vartheta_\lambda(\tau)=\sum_{v\equiv\lambda\bmod L_0}
                   \exp(\pi i\,v^t\tau v/L_0),
 \qquad \lambda\in(\mathbb Z/L_0)^G .
\]
Let $\mathscr T\subset\mathbb P^{B-1}$ be the complex projective closure of these theta columns. It is irreducible by the identity principle on the Siegel domain, and has dimension $d$ and degree at most $V$ by the following quantitative argument.

By the theta cutoff in Kiltz §§10–11, a nonzero homogeneous polynomial of degree $h$ restricted to $\mathscr T$ has a nonzero Fourier coefficient of trace $\le C_0 h$, where $C_0=G(4/3)^G|\mathcal U|/4$. Here $|\mathcal U|\le V$: the normalized finite Heisenberg group has size $2L_0 B^2$ and at most $2G+1$ generators, so its automorphism group has size at most $(2L_0 B^2)^{2G+1}$. The kernel of conjugation is scalar. The determinants of the generating translation, permutation and Fourier matrices have orders dividing $4L_0$, so the scalar kernel has at most $4L_0 B$ elements. These bounds replace a generic permutation-group estimate. Since indices are positive semidefinite with denominators dividing $2L_0$, there are at most $(1+4 L_0 C_0 h)^d$ coefficients of this trace range. The Hilbert function is bounded by that many, proving dimension at most $d$ and, in dimension $d$, degree at most
\[
                              \Delta=d!(1+4 L_0 C_0)^d.                   \tag{3}
\]

For the lower dimension use local Fourier parameters $q_i=\exp(\pi i\tau_{ii}/L_0)$, $\beta_{ij}=\exp(2\pi i\tau_{ij}/L_0)$, $i<j$. On the affine chart $\vartheta_0\ne0$ put $x_\lambda=\vartheta_\lambda/\vartheta_0$. The ratios $x_{e_i}$ and $x_{e_i+e_j}/(x_{e_i}x_{e_j})$ extend near the formal corner $q_i=0,\ \beta_{ij}=1$ with leading terms $q_i$ and $\beta_{ij}$ respectively. This follows by extracting the common factors $q_i$ or $q_iq_j$ term by term. They have invertible Jacobian there. Near a sufficiently small nonzero choice of the $q_i$, all these parameters vary independently in an analytic open set and the period matrices have positive imaginary part. This gives dimension at least $d$.

For every grid marking $\sigma\in\mathrm{GL}_{2G}(\mathbb F_{m_0})$, the completed level-four values on the grid are linear combinations of the $\vartheta_\lambda$ over a cyclotomic field, by Kiltz's completed-grid identity. There are at most $m_0^{4G^2}$ markings. Apply the prescribed projective normalization to these columns symbolically, using the selected labels. This gives a rational projective change of basis with a polynomial representative $M_\sigma(x)$ after clearing denominators. On the selected open chart, it gives $F$ after division by the origin coordinate. In (1) write the resulting projective-coordinate functions as
\[
                              \rho_i=P_i(x)/Q(x)
\]
with one common denominator, also keeping homogeneous versions in the projective theta coordinates. The degrees and sizes of the straight-line expressions for $P_i,Q,M_\sigma$ are $V$. More explicitly the first matrix inverse uses minors of size $b$, the diagonal normalization uses at most $b$ additional coordinate ratios and the grid point normalization at most $m_0^{2G}$ more. Taking products to clear these denominators has degree polynomial in $b,m_0^{2G}$. The marked component of the lifted input satisfies every required open condition. Formulas can be cleared symbolically even for a different marking whose chosen chart is empty.

### 3.1. Ensuring a finite endpoint fiber

For a marking with nonempty chart let $\mathscr Z_\sigma$ be the closure of the graph of $\rho$ in $\mathscr T\times\mathbb A^d$. It is irreducible of dimension $d$. In projective theta coordinates we exclude $\vartheta_0=0$ at the endpoint. To bound the bad locus, embed both factors projectively by the Segre embedding and take the projective graph closure. If the homogeneous numerators and denominator have degree at most $D$, made equal using homogeneous formulas for the projective normalization, the graph degree is at most $\Delta(D+1)^d$: the Segre coordinates of the graph are given by homogeneous polynomials of degree $D+1$ on $\mathscr T$. Cutting by general hyperplanes and applying Bézout on the domain gives this bound, including in the presence of a base locus.

The graph intersection with $\vartheta_0=0$ has dimension at most $d-1$, since $\vartheta_0$ is generically nonzero on $\mathscr T$. Its image in the endpoint parameter space is contained in a proper closed subset of degree at most $\Delta(D+1)^d$. One may use the corresponding multidegrees of the graph, or cut the image by general complementary hyperplanes and cut any remaining positive-dimensional fiber by hyperplanes on the first factor. Each resulting mixed intersection contributes to the Segre degree. Such a subset is contained in a nonzero hypersurface of degree at most the same bound, by a general linear projection to one dimension above each component's dimension followed by taking the product. Outside it the projective fiber contains no point with $\vartheta_0=0$. Therefore the fiber is finite, possibly empty, because a positive-dimensional closed projective subset of the first factor meets every hyperplane. In applying this argument the homogeneous formulas for $\rho$ must be defined on the input even if $\vartheta_0=0$ there. Use the ratios of homogeneous grid minors themselves, with equal-degree numerator and denominator, before passing to $x_\lambda$.

Take a grid for (2) with side exceeding $16m_0^{4G^2}\Delta(D+1)^d$. The shift and scale in (2) preserve nonzero polynomials in characteristic zero. By counting zeros over a fixed embedding of $K$ into $\mathbb C$, at most $1/16$ of these tuples are bad for any of the markings. A characteristic-zero lift from §2.2 can be represented over a finitely generated field over $K$ and embedded in $\mathbb C$ extending the chosen embedding, just as in Kiltz §10. The symplectic choice of periods gives one of the enumerated markings. For a good tuple the resulting theta point is in the finite affine fiber with $\vartheta_0\ne0$ and $Q\ne0$.

## 4. Joining the cusp to the endpoint

Fix a marking. Use the affine coordinates $x$ of §3 and a scalar parameter $t$. Introduce $d$ functions indexed first by $i$ and then by $i<j$,
\[
                  c_i=x_{e_i}-t,\qquad
                  c_{ij}=x_{e_i+e_j}-x_{e_i}x_{e_j}.
\]
Relabel them $c_1,\ldots,c_d$. Put
\[
 N_i(x,t)=(1-t)c_i(x,t)+t^3(P_i(x)-a_iQ(x)),\qquad
                       r_i=\frac{N_i(x,t)}{t^3(1-t)} .                   \tag{4}
\]
On $t\ne0,1$ take the graph with projective coordinates $[1:t:x:r]$ and let $Y$ be its projective closure. This is an irreducible variety of dimension $d+1$ and degree at most
\[
                       E_{\max}=\Delta(D+6)^d.
\]
Indeed start from the affine theta chart times $\mathbb A^{1+d}$ and impose the $d$ equations $t^3(1-t)r_i=N_i$. The graph is a component of the expected dimension, and affine Bézout gives the bound. Set $E=\deg Y$. The number of ambient coordinates $B'$ is at most $B+d+2$.

Intersect $Y$ with $d$ hyperplanes whose coefficient matrix on the $r$ columns is invertible. Row reduction gives equations $r_i+L_i(x,t)=0$ with affine linear $L_i$. Hence the curve in the original variables satisfies
\[
                      N_i(x,t)+t^3(1-t)L_i(x,t)=0.                      \tag{5}
\]
We will ensure that the projective section is irreducible. Its image in $[1:t:x]$ has degree at most $E$, by linear projection. On the section the $r_i$ are already determined by the affine linear equations, so the projection is an isomorphism onto its image. Denote that curve by $C$.

### 4.1. The explicit branch and the endpoint

In the theta series substitute
\[
                   q_i=t d_i(t),\qquad \beta_{ij}=\beta_{ij}(t),
                   \qquad d_i(0)=\beta_{ij}(0)=1.
\]
Divide the equations (5) for singleton indices by $t$ and those for pairs by $t^2$. Their initial left sides are $d_i-1$ and $d_i d_j(\beta_{ij}-1)$ respectively. The coefficient Jacobian in the unknowns $d_i,\beta_{ij}$ is the identity at the stated initial point. Thus there is a unique recursively computable power series solution with these initial coefficients. The series also converge in a small complex disc: the Fourier terms converge normally there for bounded units in a neighborhood of 1 by the positive diagonal quadratic exponents, and the ordinary implicit function theorem applies after the indicated division. On a punctured disc the resulting $x$ belongs to the affine theta variety and this branch is on the graph. It follows that it lies on $C$ including its limit. The parameter $t$ has order one, so this is a genuine primitive branch on the normalization. No parametrization of the other branches at the cusp is needed.

At $t=1$ every target point $x_*$ from §3.1 satisfies (5). It belongs to $C$, for the following reason. Near that point the $d$ equations on the $(d+1)$-dimensional theta chart times the line have a component of dimension at least one through $(x_*,1)$. No such component can be contained in $t=1$, since the fiber with $Q\ne0$ is finite. It therefore meets $t\ne0,1$ densely. On that open set (5) describes the graph section exactly. Taking the closure proves the assertion, without assuming smoothness of the projective theta-null variety at the endpoint.

### 4.2. Quantitative irreducibility with few parameters

The following elementary certificate argument is included to justify the deterministic search bound, in particular to avoid a Cartesian grid in $B'$ coordinates.

Take $r=2d+4$ independent scalar parameters $\alpha_j$ and the $r$ vectors
\[
                       \phi(\alpha_j)=(1,\alpha_j,\ldots,\alpha_j^{B'-1}).
\]
For generic parameters the corresponding projection of $Y$ has center disjoint from the closed secant variety of $Y$. That variety has dimension at most $2d+3$. A fixed projective point on it annihilates each row for only finitely many values of that row's parameter. Hence the incidence of a center meeting the secant variety has dimension smaller than the parameter space. The projection is then base point free, finite and injective on geometric points, hence birational in characteristic zero. Take the $d$ cutting hyperplanes and three further forms $A_0,A_1,A_2$ in the span of these $r$ rows with independent coefficients. The generic first $d$ sections have invertible submatrix on the $r_i$ columns, by the Vandermonde span. The generic section is an irreducible curve of degree $E$, by successive Bertini irreducibility on the projected image and finite injectivity on the original variety. For the degree, projecting by the base point free linear system preserves the hyperplane class, and the map is birational. The generic three further forms give a base point free birational projection of this curve to a plane. For instance the coincidence of images of any two given distinct points imposes codimension two on triples, and pairs vary in dimension two. Thus there are generically at most finitely many coincidences and the projected curve has degree $E$.

Write $\mathrm{Ch}_Y$ for the Chow form in $d+2$ hyperplane arguments and $H_i'$ for the chosen $d$ cutting forms. Consider
\[
 f(X,Z)=\mathrm{Ch}_Y(H'_1,\ldots,H'_d,A_1-X A_0,A_2-Z A_0).
\]
The Chow form has degree $E$ in maximal brackets, equivalently multidegree $E$ in each hyperplane, and detects nonempty intersection. See [Dalbec–Sturmfels on Chow forms, §§1–2](https://math.berkeley.edu/~bernd/chowforms.pdf). The last two rows have the same $A_0$, so every bracket is affine linear in $X,Z$. Thus $\deg f\le E$ and its coefficients have degree at most $(d+2)E B'$ in the scalar search parameters. Generically $f$ is an irreducible polynomial of degree $E$, by the preceding plane projection and the intersection property of the Chow form. Conversely, if $f$ is irreducible of degree $E$, the section is irreducible. A component of dimension at least two or a base point of the three further forms would make $f$ identically zero. Every component has dimension at least one. The degree-$E$ plane image must be dominated by a component of degree at least $E$, leaving no room for another component by Bézout.

Here is an explicit bound for the irreducibility condition in characteristic zero. For polynomials $g,h$ of total degree at most $E-1$ consider
\[
                   f(g_Z-h_X)+h f_X-g f_Z=0 .                          \tag{6}
\]
For irreducible $f$ of degree $E$ the kernel is spanned by $(f_X,f_Z)$. Indeed the form $(g\,dX+h\,dZ)/f$ is closed. At a smooth point use coordinates $v=f,u$ and write it as $(A\,dv+B\,du)/v$. Closedness gives $B(0,u)=0$ and then $\partial_u A(0,u)=0$. Hence the residue is a constant on an analytic open arc. Subtract that constant times $df/f$. Both numerator coefficients now vanish along this arc, so are divisible by $f$ and vanish by degree. For two distinct irreducible factors the two logarithmic differentials are independent solutions after multiplying by $f$. For a repeated factor $P$ the additional differential $d(1/P)$ gives an independent solution since $P^2\mid f$. This is the closed-form criterion underlying [Gao's differential method](https://www.math.clemson.edu/~sgao/papers/fac_bipoly.pdf).

There are $E(E+1)$ scalar unknowns in (6). A nonzero minor of rank $E(E+1)-1$, one nonzero top-degree coefficient of $f$, and the determinant on the $r_i$ columns suffice. Their product has degree at most
\[
                  L_{\rm cut}=8(d+2)B'(E_{\max}+1)^3
\]
in the sparse scalar parameters, and is not identically zero by genericity. We never need to determine $E$ or compute the Chow form. Search a grid of side greater than $16m_0^{4G^2} L_{\rm cut}$, including the three auxiliary forms if desired. The fraction of bad tuples for any marking is at most $1/16$. The number of scalar parameters is $O(d^2)$, so the grid size remains $V$. This degree count is conditional on each preceding choice of (1)–(2); it need not hold via a single certificate involving all stages at once.

## 5. Structural functions and the explicit projective fibers

We now choose a family of section bases and forms on $C$. All target ring coefficients in this paragraph have representatives in $\mathbb Z[\xi]$. Permute the initial basis so its $c$th row is the theta coordinate of index zero. Let $\Pi$ denote this permutation. Use
\[
                \mathsf G(t,x)=(1-t)\Pi+t M_\sigma(x).
\]
At the cusp the normalizing $\gamma$ has constant term 1. At the endpoint the result is exactly the prescribed projective normalization with the fixed origin scalar. Interpolate the chosen projection forms $l_0,l_1,\ldots,l_G,l$ linearly in $t$ from the initial forms below to their target representatives. Similarly interpolate $\omega$ from the all-ones form. Use $y_i(t)=t\,\widehat y_i$ for the $s$ projected marks, so **all their initial projected values are zero**. The primitive-element labels $\hat t_i$ and external frame bases may use constant representatives. The integral polynomial of Kiltz §§8–9 then has the form
\[
                     R(\mathbf b,t)\in \mathbb Z[\xi][\mathbf b,t].
\]
After substituting $t=1$ it is the desired trace modulo $p^a$. The same polynomial works for all markings. The $t$-dependence of $y_i,\omega$ is counted when propagating its degree. In particular the variable projection forms enter through the structural polynomials $f,u_j$ as usual. The source degree calculation gives a bound $D_1\le D_*$ for total degree in $\mathbf b,t$: $\delta=G!4^G\le V$, the parity recursion uses the balanced splitting in projection.md, and each external representative used before tracing has $t$-degree at most one.

### 5.1. Explicit chart roots at the cusp

After accounting for $\Pi$, take $l_0$ to be all ones and for $1\le j\le G$ take the coefficient of the ambient index $r\in(\mathbb Z/4)^G$ in $l_j$ to be
\[
                       a_j^{\,\#\{i:r_i\text{ odd}\}},\qquad a_j=j+1 .
\]
In chart $\nu$ of Kiltz §12, at $q_i=t d_i(t),\ \beta_{ij}(0)=d_i(0)=1$ the leading coordinate vector has support $\nu+\epsilon\bmod4$, $\epsilon\in\{0,1\}^G$, and entries $V^\epsilon$ after removing the common monomial. Thus the $j$th equation on the Segre variety has initial form
\[
            \prod_{\nu_i\ {\rm even}}(1+a_j V_i)
            \prod_{\nu_i\ {\rm odd}} (a_j+V_i)=0.                      \tag{7}
\]
Every coordinate can satisfy a factor for at most one $j$. All solutions are therefore given by assigning the $G$ distinct $a_j$ bijectively to the $G$ coordinates, taking $V_i=-1/a_j$ or $-a_j$ as dictated by parity. These $G!$ solutions are rational, without boundary points, and simple by the diagonal Jacobian up to a permutation. At every solution $l_0=\prod(1+V_i)\ne0$. A last form $l$ on a Vandermonde row can be chosen at an integer avoiding at most $(b-1)\binom{\delta}2$ values to separate all the initial points, since different charts have distinct supports and the roots in a chart are distinct. This costs $V$. The initial $\omega$ agrees with $l_0$, so the singleton leading values are nonzero. For a pair of points the leading Fourier index is unique, and its value against the all-ones row is also nonzero. All remaining Laurent orders and the positive pole shift are as in Kiltz §13. The analytic bases need not be specified at the actual input by a period matrix.

### 5.2. Clearing the analytic denominators and the jet bound

Substitute the above polynomial family and completed theta coordinates in the structural determinant formulas, normalizing by $\vartheta_0$ throughout. This produces
\[
                    \mathbf b_j=H_j(x,t)/H(x,t)
\]
where $H,H_j$ are polynomials of degree $\le e=V$. Compute bounds by propagating homogeneous degree through the selected grid minors, the low-degree multiplication tables and the truncated determinants in projection.md. Include in $H$ all the selected open conditions, including the base-point test, and include the extra multiplicities for derivatives. If an additional factor is inserted, multiply every numerator by the same factor. The analytic completed basis uses a common normalization, so these expressions in theta ratios are valid on the chart.

Take
\[
                     K_0=1+E_{\max}(e+1)(D_1+1) .                     \tag{8}
\]
For two integral polynomials of degree at most $D_1$ in $\mathbf b,t$, the difference of their cleared values after multiplying by $H^{D_1}$ has total degree at most $(e+1)D_1$ on the affine curve. If its coefficients through order $K_0$ vanish on the cusp branch, it vanishes on the entire irreducible curve by Bézout. Indeed homogenize and pull back to the normalization. A nonzero section has at most $E(e+1)D_1$ zeros counted with multiplicity, and the affine $t$ is a local parameter on this branch. The same argument ensures $H$ has a nonzero coefficient within the bound on the good component, since $H$ is nonzero at the endpoint.

Use the slightly larger clearing factor $H^{D_1+1}$ and all markings, including their conjugate components. Whenever $H$ is nonzero as an analytic series on the branch, the determinant formulas and characteristic equation are valid over the Laurent series field. For generic small nonzero $t$ the projection is base point free, its degree is $\delta$, and the $\delta$ simple analytic lifts of (7) per mark exhaust the fiber. This justifies the cleared branch expression of Kiltz §13, including trials where the global curve is reducible. Enlarge $D_1$ as in the source to also cover the degree of its outside product. If $H$ vanishes identically on a branch, the extra factor $H$ forces both the cleared polynomial and the computed outside product to vanish there without testing or division. The univariate coefficients of the $\mathsf G$ row and $\gamma^{-1}$ are analytic factors outside the inner lattice sum.

## 6. Compressing the integral interpolation system

All series in this step are jets through $K_0$. Use the rational algebra
\[
 \mathcal J=\prod_{\sigma}
     \left(K\otimes_\mathbb Q\mathbb Q(\zeta)\right)[t]/(t^{K_0+1}),
\]
where $\zeta$ has the fixed grid cyclotomic order for this dimension. A product of fields in the coefficient ring is allowed. We need only its rational multiplication table, of size $D_*$, and do not need a chosen embedding of its factors for computation. The number of jet coordinates $J_{\rm dim}$ over $\mathbb Q$ is at most $D_*$. The $H,H_i$ are elements of $\mathcal J$, with all markings stacked. Use the alphabet
\[
                  \mathcal U_0=\{H,tH,H_1,\ldots,H_b'\},
\]
where the final list here denotes **all** numerator entries of the structural vector, regardless of its length. The corresponding endpoint multipliers are $1,1$ and the actual structural entries in the working ring. To avoid any ambiguity, products use the same formal alphabet across all the markings.

Clear rational denominators by a single integer $A>0$ making the vectors $AH\xi^j$, $0\le j<[K:\mathbb Q]$, and multiplication by every $A U,\ U\in\mathcal U_0$, integral in the displayed rational basis. The following induction produces exactly the desired image lattice.

- At degree zero take the integer span of the columns $AH\xi^j$ with endpoint values $\xi^j\bmod p^a$.
- Given an integral basis for the degree-$i$ image lattice, multiply each column by every $AU$ and multiply its carried endpoint by the corresponding endpoint multiplier. Reduce the new columns to a lattice basis by column Hermite normal form with transformations, applying the same integer combinations to the endpoint entries. Discard zero columns.
- After $D_1$ steps solve the integer column membership problem for
  \[
                                A^{D_1+1} H^{D_1+1}R .                  \tag{9}
  \]
  Its jet is the cleared right side obtained from the analytic branch calculation. Return the same combination of the carried endpoint entries.

Endpoint evaluation **does not** multiply by $A$ or $H$. Those factors act only in jet space. The initial columns and successive products grant each retained basis vector some representation by an integral polynomial in the formal variables $\mathbf b,t$ with coefficients in $\mathbb Z[\xi]$. Its endpoint entry is the evaluation of that polynomial at the input, $t=1$. No inverse of a rational denominator, or of $A$, is taken in the residue ring.

At every degree the image span is exact: multiplication by $AU$ is $\mathbb Z$-linear and deleting a zero jet cannot change the next jet span. Keeping one polynomial representative per basis vector suffices. At the final degree the resulting lattice contains (9) because $R$ is such a polynomial of total degree at most $D_1$, with padding supplied by $H$. In particular (9) is an integer jet in the chosen coordinates. For a good tuple, any two such representations of the right side agree at the actual endpoint. Indeed their difference has zero cleared jet for the component supplied by the lift of §2.2, after mapping the rational coefficient algebra into $\mathbb C$. By (8) the difference vanishes on the irreducible curve after clearing. At the endpoint the clearing factor is nonzero. Pull the resulting identity back along the characteristic-zero embedding, reduce modulo $p^a$, and use integrality and the endpoint congruences. This proves that the returned value is the desired specialization of $R$. In particular one does not need to store a dense polynomial or the individual representation of a jet basis column in all original monomials.

Integer Hermite normal forms and transformations use deterministic polynomial bit complexity by [Kannan–Bachem](https://epubs.siam.org/doi/10.1137/0208040). To make this a uniform bound through $D_1$ stages, note that every original word vector has bit length at most $D_*$ per entry by at most $D_1$ products of fixed integral matrices of dimension $J_{\rm dim}$ and bit length $D_*$. The lattice at a stage is generated by such words. All its ranks are at most $J_{\rm dim}$. On a set of independent pivot rows the lattice determinant is bounded by any nonzero full-rank word minor there. This is at most $2^{D_*}$ by Hadamard. The reduced triangular Hermite basis on those rows has entries bounded by the determinant. The remaining rows are rational linear combinations of pivot rows with numerator and denominator bounded using the same independent word columns and Cramer's rule. Thus one may maintain reduced basis entries of bit length $D_*$ at every step. The transformations at the **current** step act on endpoint residues and are then discarded. No bound on the dense product of all transformation matrices is required.

### Deterministic majority

Run through the three grids in §§2.1, 3.1 and 4.2. If a chosen $r_i$ coefficient matrix is singular, count that tuple as an arbitrary value. The good proportion is at least $1-3/16>1/2$ since each bad proportion applies to a fixed choice of the preceding parameters. All roots of unity and markings are included in the simultaneous equations. For a finite étale residue algebra of rank $d_0'$ over its common subfield, multiply the first grid side by $d_0'$ to ensure the good differentials on all factors by a union bound. This changes its total size to at most $\exp(\operatorname{polylog} n)$, since $d_0'=n^{O(1)}$ in the stated application. Use distinct elements of the common residue subfield, as in Kiltz §23.4. In the other two trials the single fixed characteristic-zero embedding of $K$ suffices even for several residue components: embeddings of the data on each individual component may be chosen to extend it. The counting bound over all markings is already simultaneous. Trial results can be stored or a majority vote computed in two passes. Dividing by the unit selector and applying the original precision loss is done only after this reconstruction. If the large-field requirement fails for bounded $n$, direct summation remains the source fallback.

## 7. Evaluating the moving theta data and charging the remaining work

### 7.1. One-variable recursions

Let $K_1=K_0+M_{\rm pole}$, where $M_{\rm pole}$ is a positive integer larger than the magnitude of the pole bound in Kiltz §13. Here $M_{\rm pole}\le D_*$. Compute the coefficients of $d_i(t),\beta_{ij}(t)$ up through $K_1$ successively. To find the order-$j$ terms for $j>0$, substitute the lower orders in (5), after the prescribed divisions by $t$ or $t^2$, and negate the order-$j$ error since the constant Jacobian is the identity. This requires theta series through at most order $K_1+2$. Compute $x_\lambda$ by dividing by $\vartheta_0$, whose constant term is 1. All other operations on the curve chart are polynomial. Similarly one computes the series $V_i(t)$ of each individual point of (7) by the corresponding constant invertible Jacobian. These computations use only univariate truncated series. In particular one does not expand a dense Taylor polynomial in the $d$ unknowns.

The following precaution is essential for growing dimension. Direct enumeration of the terms of $\vartheta_\lambda$ through order $K_1$ could cost $K_1^{G/2}$. Instead use the numerical lemma of Kiltz §2 for one extra ball. For instance the terms of a theta constant are
\[
               t^{\|v\|^2}\prod_i d_i(t)^{v_i^2}
                           \prod_{i<j}\beta_{ij}(t)^{v_i v_j},
 \qquad v=\lambda+L_0 z,\quad z\in\mathbb Z^G .
\]
A centered ball in $z$ with squared radius $\lceil 2(K_1+2+\|\lambda\|^2)/L_0^2\rceil$ contains every term needed. Keep all points in it and truncate by the $t$-order after interpolation. The individual initial-chart series and their pair values use $v=r+4z$ instead, with the order shifted to its nonnegative excess as in Kiltz §§12–13. Its sublevel set is still contained in one centered ball with squared radius $O(K_1+G+1)$ by the explicit quadratic formula. The extra unit powers of the $V_i$ have integral linear exponents.

For each series unit $U(t)$ with exponent $Q$ replace it and its inverse by their ordinary polynomial truncations through the requested precision and use shifted powers $U_+^{Q+J} U_-^J$ with $J>\max |Q|$ on the ball. Shift nonnegative $t$-orders by one to ensure strict positivity and remove this factor after summing. All exponents are positive quadratics with coefficients of polynomial bit length in $n$ and bounds $\le D_*$. The resulting polynomial products have total univariate degree $\le D_*$. Interpolate their **whole** ordinary degree at distinct positive integer nodes before truncating. Each node is one application of the numerical lemma over a finite rational étale algebra. This algebra has a rational power basis by the separating-element test of Kiltz §14. In the absence of genuine digits one may use a single box of length one, with the bases independent of all digit labels. Divide by its known positive total weight over characteristic zero. The same numerical procedure therefore suffices even for the high-order moving cusp parameters. There are $D_*$ entries, precision steps and interpolation nodes in these calculations combined.

For definiteness, in each interpolation skip every positive integer $t_0$ for which a required truncated unit $U_\pm(t_0)$ is a zero divisor in the rational étale coefficient algebra. Test by the determinant of multiplication. Each such determinant has nonzero constant term and degree at most the truncation degree times the algebra rank. The sum of these degree bounds over the required units is at most $D_*$. This also applies to §7.2, where there are additional chart and pair units. Thus one still obtains enough distinct nodes of size at most $D_*$. Prime avoidance can include all their nonzero cleared norm factors at the same cost. This adopts [Neon's completeness suggestion](../../../neon/round3_slice_and_fiber/report.md). Strictly positive powers in the polynomial-representative version of the numerical lemma do not themselves require inverting a zero divisor, but the explicit skip avoids that issue entirely.

### 7.2. Heights and branch cost

Coefficient heights remain bounded in bits by $D_*$. For the implicit recursion, expand around the constant solutions only for the height proof. Through order $K_1+2$ the relevant lattice coordinates are bounded by $O(1+\sqrt{K_1}+G)$, and all unit exponents by $D_*$. Binomial coefficients for positive and negative powers through that order have at most $D_*$ bits. Although the number of potential Taylor coefficients can exceed $D_*$ in growing dimension, its logarithm is at most $O((G^2+1)\log(K_1+G+2))$ per basic theta series. A single common denominator for the input data, rational power-basis table, constant units and inverse Jacobians can be raised to a power polynomial in $K_1$ and $V$ to clear these terms. This follows by expanding ordinary products and the geometric series at the unit constants, rather than by taking a product over all Taylor coefficients. The determinant formulas have bounded degree $V$ and can be evaluated by the stated circuits with the same common denominator raised to a $V$ power. After moving the invertible constant linear part to the left, an implicit tree of order $j$ has $O(j)$ vertices: leaves have positive $t$-order, unary vertices have positive order, and the remaining vertices are branching. The logarithm of the number of choices per vertex and the size in bits of each coefficient are bounded by $D_*$. Thus each tree and the sum of all trees have bit height $\le D_*$. This argument first applies to $d_i,\beta_{ij}$ and then, with their coefficients fixed, to each chart lift. The numerical interpolation is over cleared rational data of polynomial size in $D_*$. All shifts, determinants, series inverses, jet lattice matrices and scalar outputs therefore use at most $D_*$ bits per entry.

For an assigned tuple of branches the Fourier order $E(m,w)$ from Kiltz §13 is unchanged. The new diagonal and off-diagonal factors are units $d_i(t)^{m_0^2m_i^2}$ and $\beta_{ij}(t)^{m_0^2m_i m_j}$, treated by exactly the shifted-power rule in §7.1. The original pole bound, Fourier ball and positive powers of all existing units remain valid. The newly varying coordinate matrix and its normalizing $\gamma$ are factors outside the numerical sum. This gives $D_*$ work and numerical calls per prescribed tuple. The initial points are rational by (7), so a tensor product of nontrivial extension fields is unnecessary. The combinatorial cost of the full tuple list is still $(4^G G!)^s$. If the original enumeration is used, its space can be kept to $D_*$ by scanning the tuples. For that streaming statement use one common denominator made from the individual chart-unit constants, Jacobians, input tables and selected minors over the $V$ possible initial points, raised to a $D_*$ power. Pair factors use at most $V^2$ possible initial pairs and the same bound. Multiplying across $s$ slots still needs a $D_*$ power. Summing all tuple values in this common rational basis increases numerators by $O(s\log\delta)$ bits. This does not yield the desired **time** bound for growing $G$.

The remaining cost of the procedure in this note is at most $D_*$ bit operations besides the calls specified in §1. In particular the dense systems now have length proportional to the jet cutoff times the number of markings and the rational algebra ranks, all bounded by $D_*$. A successful faster evaluation of the branch sum still has to work for this precisely described univariate family, or replace the family with another one and check the hypotheses again.

## 8. Independent finite checks

Run **python -B astra/round2/jets/check_slice.py** from collab with Python 3.10+ and assertions enabled. The [script](check_slice.py) is self-contained and uses exact arithmetic.

- On genus-one level-four embeddings in characteristics $2,3,5,7$, multiplication on the length-four fiber of $x^2+bx=t$ gives 1,006 exact characteristic-polynomial comparisons against an independent quadratic resultant, including eight inseparable evaluations.
- The total-degree test (6) has nullities $1,1,1,2,3,3$ on three irreducible and three reducible examples, including a repeated factor.
- Equation (7) gives 50,362 explicit simple solutions over all parity patterns through genus six, covering 3,078,564 chart points with identical equations within a parity class.
- In genus two at toy theta level four, a moving diagonal and off-diagonal cusp satisfies the three divided equations through order 22, including the term with a negative off-diagonal exponent. This uses a small synthetic affine projection in (4). The calculation tests the local implicit formula and makes no assumption about the global irreducibility of that toy slice.
- Integer image compression at $X^2=1+3t$ uses the branch $(0,1)$ and recovers 120 endpoint residues at **both** points $(1,\pm2)$ for moduli $16,81,625$. The denominator-clearing scale contains 2. The basis sizes at degrees 1 to 5 are $3,6,10,14,18$ versus 1,024 words at degree five. This toy basis calculation uses elementary gcd elimination. A short jet gives a false zero for $(X-1)^{18}$, which has total degree at most nine after reduction by the curve equation. An independent reducible-curve control shows why the other component need not agree even with an arbitrarily long jet. These cases test the mathematical safeguards of §§4–6, not the numerical summation theorem.




