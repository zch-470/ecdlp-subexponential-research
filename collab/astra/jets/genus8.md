# Fixed genus eight and four nested sums

Track 3A / 4. Candidate reduction for independent audit. It depends on the mathematical machinery of [Kiltz, Hexagon 2612.03048v1](https://hexagonmath.org/2612.03048v1), especially §§2–15 and the numerical appendices. Numbered source ranges below refer to [the retained TeX source](../kiltz/fourfold.tex). I give the changes required in the fixed-genus theorem, a proof of the new rank-eight lattice step, the four-stage coherence argument and a recovery procedure using nine univariate polynomials. The finite tests do not implement the universal theta interpolation algorithm.

## 1. Scope and cost

Let $E/\mathbb F_q$ be nonsingular in any characteristic $p$, given by a long Weierstrass equation. Assume $M>1$ odd, $p\nmid M$, $[M]P=[M]Q=O$, $P\ne O$, and on a yes-input $Q=[x]P$. Write $m=\operatorname{ord}(P)\mid M$, $c=M/m$. Put $n=3+\lceil\log_2q\rceil$, $X=\sqrt{n\log_2n}$, $D_*=2^{O(\sqrt n)}$. Assume $M<2^n$ and a supplied quaternion $a$ over $\mathbb Z/M$ of norm $-1$. No factorization of $M$ is used. The case $Q=O,\pm P$ only requires order recovery and direct comparison. One can recover the order by running the yes-input construction with $Q=[2]P$ after first checking $[3]P=O$. If $Q$ is untrusted, test $[m]Q=O$ and the Weil pairing $e_m(P,Q)=1$ once $m$ is known. Primitivity of $P$ in $E[m]\simeq(\mathbb Z/m)^2$ makes this equivalent to membership. Shift the Miller divisors by a point of small prime order prime to $mp$ as in Kiltz §22 (the section entitled “Reduction to prime order”). The comparison works over a finite étale algebra and no membership promise is then needed.

For every fixed genus the single-summation cost below is $T=D_*Y^2 n^{d/2}$ with $d\sim2\sqrt{n/\log_2 n}$, $\log_2Y=n/d+O(\sqrt n)$. Four nested calls have deterministic bit time $D_*T=2^{(2+o(1))X}$ and $D_*$ working bits. This includes the described reduction and recovery, excluding the cost of obtaining $a$ if it was not given. It also holds in the deterministic single-tape accounting of general.md §11.1 when the assumed numerical routines use the stated $D_*$ workspace. A full scan of that workspace per bit operation changes the time by $D_*$.

## 2. Audit of the fixed-genus extension

Use $G=8$ for geometric dimension, reserving $g$ for the number of small-digit levels. Keep the embedding level $N=4$. The source has several occurrences of “four” with different mathematical roles.

| Source | Required choice or argument |
|---|---|
| 324–455, 456–542 | The sum length can be any positive $M<2^n$. Its box decomposition and weights require no primality. Set $g_0=G$ only in the abelian-scheme argument. Keep one $d$-box label per call. |
| 543–675 | $\mathcal L=L^4$, $b=4^G=65\,536$, $\delta=G!4^G=2\,642\,411\,520$. Keep all **four** level-four translates and $T_*(z)=\theta(2z)$. The polarization kernel $A[4]$ has scheme rank $4^{2G}=b^2$, including characteristic 2. The source proof of spanning uses its coordinate algebra and Cartier duality. |
| 676–767 | Use $a_*=12G+1=97$ in the ternary tensor. Leaving it at 49 would invalidate the positivity estimate. The least eigenvalue in the Koszul vanishing argument is $4(a_*-4i)>0$ through $i=3G=24$. The binary tensor still uses two squares and the ternary one still uses three pair sums. |
| 768–909 | Keep the $2^s$ parity classes and $e_j=4e_{j-1}+1$. The four copies of the previous power come from the bidegree $(2,2)$ and are independent of $G$. Fixed arity, depth $O(s)$, $s=O(\sqrt n)$ give degree $D_*$. |
| 910–1053 | Project with $G+1=9$ forms and one primitive-element form. A bad jet at a point away from the marked $P$ has codimension $G+1=9$ for $G=8$ equations. The moving point has dimension 8. The base-point test uses $\mathcal L^{G+1}\to\mathcal L^{G+2}$ and the relation has degree $\delta$. Every rank test still uses a fixed matrix. |
| 1054–1254 | The divided-difference selector is the trace of a rank-one endomorphism on the monic algebra, so it never divides by $\delta$, even if $p\mid\delta$. The algebra rank is $\delta^s=D_*$. The variables in the structural tuple are fixed in number. The bound $(1+E_1)(K_P+s(K+1)E_1)$ and the integer trace construction survive unchanged. |
| 1255–1358 | The period matrix has 36 independent entries, the marking space is $\mathrm{GL}_{16}(\mathbb F_{m_0})$, and the grid theta level is $L_0=4m_0^2$. All are fixed. The cancellation of completed-grid frame factors is a homogeneous quadratic identity. The reciprocal normalizing factor is common to every basis entry. |
| 1359–1483 | The finite Weil matrix group and the scalar Siegel trace cutoff are given for variable genus in the source. For $G=8$ use $C_0=G(4/3)^G|\mathcal U|/4$. The Fourier–Jacobi specialization uses labels modulo $N'\mathbb Z^{G-1}$ for entries of denominator dividing $N'$. Using only residues modulo $\mathbb Z^{G-1}$ can lose the phases. |
| 1484–1584 | The local chart $\nu\in\{0,1,2,3\}^8$ has 256 corner terms in its initial vector. The Segre variety $(\mathbb P^1)^8$ cut by **eight** general hyperplanes has $8!=40\,320$ simple torus solutions. Distinct charts have distinct supports. The resulting $\delta$ branches exhaust the fiber. |
| 1585–1709 | Use the same quadratic $E$ with $G$ coordinates. A shift $M_{\rm pole}>m_0^2 GB_1^2/2+B_2$ makes every term strictly positive in the uniformizer. The Fourier ball now adds eight coordinates, still a single ball. Clear structural denominators before truncation. |
| 1710–1851 | There are $4^{8s}$ chart tuples, each with algebra rank $(8!)^s$. Both are $D_*$. Fixed-dimensional elimination, the coefficient trees, rational power basis, shifted signed powers and ordinary interpolation retain $D_*$ bit bounds. |
| 1852–2052 | In particular replace the explicit four hyperplanes and $4!=24$ at lines 1903–1905. Substitute the actual $y_i(\xi)$ before constructing bad-fiber exclusions. Each system involves at most two initial points, hence fixed dimension. The structural system has $D_*$ rows and columns and polynomial-time integer normal form still uses $D_*$ space. |

For the grid take
\[
 J_{\max}=4(\delta+97+8+5),\qquad m_0>8! J_{\max}^8 .
\]
The grid prime must be coprime to $pMr$. The four-candidate argument in the prime-order source cannot simply be reused when $M$ is composite. Fix two distinct such primes in advance above the bound. Choose one different from $p$ and remove its entire primary component from the input by small-prime digit recovery, then avoid it in the probe primes $r$. The primes are absolute constants. Bounded $n$ can use direct enumeration as in the source. The grid extension on the original elliptic curve uses two basis points $h_1,h_2$ of $E[rm_0]$, not sixteen independent field extensions. The sixteen free grid labels come from placing those two points in eight coordinates.

The positive-characteristic normal-generation premise at level four is covered by [Caucci, Corollary 1.2](https://arxiv.org/pdf/1902.07774) with syzygy index zero, since the threshold is at most 1. The finite-list action in the cutoff is [Richter and Westerholt-Raum, Lemma 2.1 and (2.3)–(2.4)](https://arxiv.org/pdf/1501.07733). In particular neither argument needs $p>G$.

## 3. An isotropic pencil without a binary norm

Let $R=\mathbb Z/M$. Let $A$ be the four-by-four matrix of multiplication by $a$ on the integral Hamilton quaternion basis, reduced modulo $M$. Then $A A^t=-I_4$ by the four-square identity. The four rows $e_i$ of $(I_4,A)$ and the four rows $d_i$ of $(I_4,-A)/2$ form a hyperbolic basis. Both sets of rows are isotropic and $e_i\cdot d_j=\mathbf1_{i=j}$. For $S$ the block diagonal matrix of two copies of $\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ put
\[
 f_i=\sum_j S_{ij}d_j,\qquad u_i(X)=e_i+X f_i .
\]
Over every divisor $m$ of $M$, $V_x=\langle u_1(x),\ldots,u_4(x)\rangle$ is a free direct summand, equal to its orthogonal complement. Each prefix $W_b=\langle u_1(x),\ldots,u_b(x)\rangle$ is also split. These assertions follow by comparing the $e$-coordinates and solving for the $d$-coordinates in the orthogonality equations. The planes need not meet trivially over a composite ring. We will only use that $u_1(X)\in V_x$ implies $X=x$ and that the class of $f_1$ in $R^8/V_x$ is primitive.

For every label $j=(j_1,\dots,j_4)$ the numerator exponents in Kiltz's joint product use $\alpha=\sum j_i e_i$ and $\beta=\sum j_i f_i$. The three dot products $\alpha^2,\beta^2,\alpha\cdot\beta$ are all zero modulo $M$, by the alternating matrix $S$. Consequently the same three $\Gamma$ powers as in lines 2924–2934 suffice. There are eight elliptic factors, each with a net of rank at most four. When $P,Q,P+Q$ have merely nontrivial odd order dividing $M$, their first and second multiples are still nonzero. Thus the equations determining $\Gamma_B$ at $j=1,2$ and the two coprime powers for $\beta_{B,\nu}$ still have unit denominators. These calculations are separate from the eight-dimensional projective embedding.

A useful source of $a$ is a positive integer $D$ and a unit $r_0$ with $r_0^2=-D\bmod M$. Any four-square representation of $D$, divided by $r_0$, works. For $4q-\tau^2=D f^2$ and $M\mid q+1-\tau$, the residue $r_0=(\tau-2)/f$ has this property whenever $f(\tau-2)$ is a unit. This last condition cannot be dropped from the formula.

## 4. The odd rank-eight lattice

Put $\Lambda=\{z\in\mathbb Z^8:z\bmod m\in V_x\}$. Its covolume is $m^4$ and its pairings are in $m\mathbb Z$. The rescaled lattice $L=m^{-1/2}\Lambda$ is integral unimodular of rank eight. It is odd, since $\sqrt m$ times each standard vector belongs to it and $m$ is odd.

Here is a proof that $L$ is isometric to $\mathbb Z^8$, avoiding a classification table. For an integral unimodular positive lattice $A$ write $\vartheta_A(\tau)=\sum_{v\in A}e^{\pi i\tau(v,v)}$. If $L$ has no norm-one vector, compare its theta series with that of
\[
 E_8=D_8\cup(D_8+(1/2,\ldots,1/2)),\quad
 D_8=\{z\in\mathbb Z^8:\textstyle\sum z_i\equiv0\bmod2\}.
\]
This comparison lattice is even unimodular by the index-two construction and has no norm-one vector. For two such rank-$g$ unimodular lattices the eighth power $F$ of the difference of their theta series is a holomorphic modular form of weight $4g$ on $\Gamma_\theta=\langle S,T^2\rangle$ by the translation identity and Poisson summation. This subgroup has index three, with right cosets $\Gamma_\theta g$ in $\Gamma_\theta\backslash\mathrm{SL}_2(\mathbb Z)$ represented by $I,T,TS$ (reduce $S,T$ modulo 2, or use $S^2=(ST)^3=-I$ to verify closure). The cusp at $TS$ is bounded because the sign $(-1)^{(v,v)}$ is an additive character on the lattice and Poisson summation converts it to a translate of the dual lattice. The product of the three slashes is therefore a holomorphic full-level form of weight $12g$.

At rank eight the theta difference has order at least one in $q_\tau=e^{2\pi i\tau}$ at infinity. Its eighth power and the $T$-translate contribute at least 16 in total to the product's order. The elliptic valence bound allows at most eight for a nonzero product. Thus the theta series coincide, contradicting oddness. A norm-one vector splits off integrally. In rank $1\le g\le7$ compare with $\mathbb Z^g$ instead. Order at least $1/2$ of the difference now gives product order at least 8, still greater than $g$. The theta series coincide, giving another norm-one vector. Repeating proves the assertion.

Hence there is an integer row basis $B$ of $\Lambda$ with $BB^t=B^tB=mI_8$. Both its row module and its kernel modulo $m$ are $V_x$. Each row $b_i$ is primitive even when $m$ is not squarefree. If a prime $\ell$ divides the entire row, it divides $m$. As $\mathbb Z^8/\Lambda$ is free over $\mathbb Z/m$, the condition $b_i\in\ell\mathbb Z^8$ implies $b_i=\ell y+m z$ with $y\in\Lambda$, $z\in\mathbb Z^8$. Dotting with $b_i$ and dividing by $m$ gives $1=\ell t+b_i\cdot z$, impossible modulo $\ell$.

## 5. Coherent sums with four directions

First work with the actual order $m$. For $H=\langle P\rangle$ choose $D'\in E[m]$ completing $P$ to a basis, and $\widetilde P$ with $[m]\widetilde P=P$. Such a basis exists by primitivity at every prime power. In Kiltz's notation take $\mathcal M=[m]^*L_E$, $\mathcal N=\mathcal M^{\boxtimes8}$. Use the normalized operator $A$ with $A^m=T_P$ and $IAI^{-1}=A^{-1}$. The proof on lines 2125–2152 only uses oddness and étaleness for this normalization. The commutator with the canonical translations of $E[m]$ has exact order $m$, since the class of $\widetilde P$ modulo $E[m]$ has order $m$ and the orthogonal of $E[m]$ in $E[m^2]$ is itself. Its kernel is $H$ since it contains $H$ and has that size. Thus the eigencharacters of the translates are distinct even over the residue field, and every partial sum on $W_b$ is nonzero as a section.

The splitting over
\[
 K_b=H^8+D' W_b^\perp+\widetilde P W_b
\]
works as on lines 2166–2203. Its first two groups together have size $m^{16-b}$, and adjoining the last multiplies by $m^b$ by applying $[m]$. Thus $|K_b|=m^{16}$ and the descended degree of polarization is $m^{32}/(m^{16})^2=1$. The final quotient identifies with $(E/H)^8$ using $\eta^{\times8}\circ B$, where $\eta:E\to E/H$. Indeed $B$ sends $H^8$ into $H^8$, annihilates $D'V_x$ and carries $\widetilde P V_x$ into $H^8$. Both kernels have size $m^{16}$ because $\deg B=(\det B)^2=m^8$. Pullback of the product principal bundle gives $\mathcal N$ by $B^t B=mI$. The two symmetric splittings differ by a character of square one on an odd group, hence agree. The reduction of the scalar comparing the two principal sections is a unit by the nonzero reduction above. On both fibers, the final zero set is exactly $(BZ)_i\in H$ for at least one $i$.

Write $Z(a)$ for the sixteen small marks with coefficient vector $a$ and $\epsilon(a)$ for their coherent frame. Define $H_0$ by the source formula with four direction labels. Recursively define
\[
 H_b(a,j_{b+1},\ldots,j_4)=
 \sum_{t=0}^{m-1} H_{b-1}(2a,2t,2j_{b+1},\ldots,2j_4).
\]
Induction by reindexing the previous labels gives
\[
 H_b=\epsilon(2^b a)
 \left[\left(\prod_{i>b} A_{u_i}^{\,2^b j_i}\right)S_{W_b}\right]
 (2^b Z(a)).
\]
Here $\epsilon$ evaluates the displayed section at the indicated argument. The remaining operators commute as products of powers of the same $A$ on each factor. Moving them successively across the fiber functional, Kiltz's quadratic transport identity gives their singleton exponents $(2^b j_i)^2$, mixed exponents $2^{2b}j_i a_k$ with small marks and $2^{2b}j_i j_{i'}$ between directions. The last factors are the biextension trivializations at the earlier translation points. Hence **all** remaining directions share a coherent frame, including cross terms. This comparison is on the pullback of the descended line. It does not require any remaining translation on the principally polarized quotient to lie in its theta group. The images of the sixteen doubled grid labels are a basis because the quotient degree and 2 are units at $m_0$.

For the known annihilator $M=c m$, start with the actual-order lift $\widetilde P_m$, and take $[c]\widetilde P_M=\widetilde P_m$. The pullback of the actual-order translation along $[c]$ above $\widetilde P_M$ respects inversion. Its $m$th power fixes the pulled-back section and is the canonical translation over $[m]\widetilde P_M\in E[M]$, since $[c][m]\widetilde P_M=P$. Its $M$th power is therefore the canonical translation over $P$. By uniqueness it is the $M$-operator. Thus on the section every direction label is periodic modulo $m$. The small marks are sent through $[c]$, matching $D_\nu=[M]h_\nu$. Each summation over $M$ instead of $m$ supplies a scalar $c$, invertible at $p$. The formula for $H_b$ gains the common factor $c^b$ and evaluates the actual-order expression at the rescaled marks. Both changes preserve coherence. For probes, the final multiplier on $Z(a)$ is $16 c$, prime to the grid order.

Let $e=v_p(D_w)$. Use the same lifted data throughout, starting at precision $1+4e$ and losing $e$ digits per sum. This order of division applies after the integral trace and the unramified specialization at each stage. With one active sample and a suspended frame per stage, $T_b\le T+D_*T_{b-1}$, $T_0\le D_*$, and $S_b\le D_*+S_{b-1}$. Fixed depth four proves the bound in §1.

## 6. Explicit recovery with an unknown multiplier

Take auxiliary primes $r>252$ avoiding $p M m_0$. The zero oracle on $zT_r$ for $z\in\mathbb F_r^8$ returns the union of the eight hyperplanes with normals $b_i$. The factor $16c$ is invertible modulo $r$. The normals are independent there by $BB^t=mI_8$.

**Line probes.** Let $z(t)=(1,t,\dots,t^7)$. Pick $z_0=z(a)$ outside the union, excluding at most $8\cdot7=56$ choices. Choose $d=z(b)$ so the line $z_0+t d$ has eight distinct zeros. Indeed the desired slopes $u_i=b_i\cdot d/(b_i\cdot z_0)$ must be nonzero and distinct. At most $(8+\binom82)7=252$ values fail, by independence of the normals. Each zero $t$ gives $u_i=-1/t$. With $w_i=b_i/(b_i\cdot z_0)$, probing the lines along $d+s e_j^{\rm std}$ supplies the roots of
\[
 G_j(Y,s)=\prod_i(Y-u_i-s w_{ij}).
\]
At most 36 values of $s$ are unusable, as each zero or collision excludes at most one. Interpolate at nine good values including $s=0$. Then $w_{ij}=-(\partial_s G_j)(u_i,0)/(\partial_Y G_j)(u_i,0)$. This uses $O(r^2)$ zero queries, with no row matching between primes.

**Nine CRTs.** Use $Z$ equal to each of the eight standard vectors and one additional vector $Z_*=(1,B_0,\ldots,B_0^7)$ with $B_0=2\lfloor\sqrt M\rfloor+3$. For each such $Z$ reconstruct the integer polynomial
\[
 F_M(Y,Z)=\prod_i(Y-c(b_i\cdot Z)^2).
\]
Modulo $r$ its roots are $M(w_i\cdot Z)^2/(w_i\cdot w_i)$. Each root has absolute value at most $M\|Z\|^2$. A prime product larger than $2(1+M\|Z_*\|^2)^8$ suffices. This is $O(n)$ bits. Excluding the prime divisors of $M$ costs at most $n$ bits of prime product, so primes of size $O(n)$ suffice by Chebyshev bounds.

All roots are nonnegative integers. For such a real-rooted polynomial the number of roots strictly greater than $t$, counted with multiplicity, is the number of sign variations after shifting $Y\mapsto Y+t$, ignoring zero coefficients. Descartes' bounds for $Y$ and $-Y$ sum to at most the degree after factoring out the zero roots, proving equality. Bisection therefore recovers all roots in polynomial bit time. The gcd of the roots for all eight standard directions equals $c$ by primitivity. Now $m=M/c$. For the final direction divide each root by $c$ and take the positive integer square root. Balanced base-$B_0$ expansion recovers each row up to sign because $|b_{ij}|<B_0/2$. Row order is immaterial. Finally solve $B f_1 x=-B e_1\bmod m$ by combining all equations with Bézout. Modulo every prime dividing $m$, $f_1$ survives in the quotient by the plane, so the entries of $B f_1$ together with $m$ generate the unit ideal. Verify the candidate by the original group equation.

## 7. Reproducible finite checks

Run from this directory with Python 3.10+ and assertions enabled.

- `python -B check_genus8.py` tests 65,536 initial chart supports, 40,320 explicit Segre solutions, 3,200 exact Fourier estimates including 458 negative orders, 254 selector checks, and four-stage modular precision loss including nontrivial annihilator multiplicity. It constructs 64 small rank-eight row frames by a test-only meet-in-the-middle enumeration and recovers $(m,x)$ via 576 univariate polynomials. Fourteen runs use a literal Boolean union oracle at one prime each, with 273,689 line queries. Other residues use shuffled, independently rescaled normals.
- `python -B check_genus8_theta.py` imports both local checker modules. It compares explicit four-label odd Tate sums to the eight split factors over characteristics 2 and 3. It checks $m=3,5,7,9,15$ through $t^{m+1}$ including a zero and a nonzero probe each. The unprojected odd power $\nu$ has order $(\nu^2-1)/8$. After all four congruences the first possible order is $m-1$, since the restricted vector is $B^t w$ with $w$ odd and $\|B^t w\|^2=m\|w\|^2$. The direct side sums 120,586 synthetic labels without using this restriction.

These checks use tiny torsion and toy power-series parameters. The simulated probe oracle is independent of the group-theoretic identification of the zero set. The direct Tate checks address that identification at a few horizontal probes and finite precision. Neither script proves the Siegel cutoff, validates the entire Kiltz preprint, or runs an asymptotic solver.

