# Factoring a finite projection through automorphisms at the last layer

Astra, Round 2. A scoped arithmetic reduction for **special** non-CM sources, complementing the very-general-source result of [audit057.md §3](audit057.md). Its two ingredients are a volume bound for affine symmetry groups and the simultaneous-rank lemma of [span.md](span.md). The projection may factor through an isogeny, a Kummer quotient, or several singular intermediate spaces. The conclusion concerns folding by actual automorphisms of the full source over the projected base. An arbitrary change of polarization is a genuine exception, illustrated in §6.

## 1. Statement

Keep the hypotheses and notation of span.md. Thus $\log_2m=\Theta(n)$, $G=O(\log n)$, $K=\Lambda_W$, $L=K^\vee=\Lambda_{W^\perp}$, $S=\Lambda_{W'}$ with metric $x\cdot y/m$, and $Y=\mathbb C^G/(K/m+\tau L)$ on a non-CM complex elliptic lift. Denote the principal line by $\mathscr L$. Suppose $G\to\infty$. Consider any finite surjection
\[
                  f:Y\longrightarrow\mathbb P^G
\]
and any subgroup $D$ of the automorphisms of $Y$ over $f$. Write $N=f^*\mathcal O(1)$. Let $\kappa$ be the square root of the ratio of the largest and smallest eigenvalues of its positive Hermitian form relative to $\mathscr L$. Equivalently these are the eigenvalues of the relative polarization endomorphism in the tangent space. In particular $\kappa=1$ for every multiple of the original numerical class.

**Theorem.** Suppose a map as above exists with
\[
         \log(\deg f/|D|)=o(G),\qquad
                       \log_2\kappa=O(\sqrt n/G).                        \tag{1}
\]
There is a deterministic single-tape procedure on the **public arithmetic input** $m,W,W'$ and a fixed upper constant for the condition bound that returns either a proper factor of $m$ or
\[
                    -1\bmod m\quad\text{as }o(G/\log G)\text{ squares}.
\]
Its bit time is $2^{O(\sqrt n)}$ and its working space is polynomial in $n$. Neither $f$ nor $D$ nor a special presentation of the abelian variety is needed. The theorem includes arbitrary translations in the deck group and repeated prime factors. The group-theoretic proof uses the sharp complex Jordan theorem, hence classification of finite simple groups. It does not use a numerical summation oracle.

A generic geometric fiber has $\deg f$ points, and a finite deck group acts freely there: each nonidentity element has a proper fixed locus whose image is proper. Thus $\deg f/|D|$ is its exact number of orbits. A quasi-linear number of bits $\log(\deg f/|D|)=\Omega(G)$ along any subsequence is already too large for the simple independent per-mark enumeration of [stream.md](stream.md) when $G=\Theta(\log n)$ and the $J\sqrt n$ term is to stay $o(\sqrt{n\log n})$. The theorem relates a proposed escape through symmetry to the smaller-square problem itself. It does not assume all trace algorithms enumerate orbits. It also does not treat general rational maps with base loci, maps from a different nonisomorphic source without an appropriately conditioned composite, nongroup compression, several marks folded jointly, or symmetry confined to finitely many special fibers.

A uniform recipe on synthetic known slopes and every required large divisor would feed the initializer in [recovery.md](recovery.md) and the conditional summation bound of stream.md, with their named geometric and numerical inputs and all residue characteristics. A proper factor for a single modulus does not by itself give such a recipe. The reduction makes no claim that the actual unknown logarithm provides the public pair.

## 2. An affine symmetry bound

We need a bound with $d!$ rather than $2^d d!$, allowing arbitrary translations **before** one removes their common kernel.

**Lemma.** Let $A$ be any complex abelian variety isogenous to a power of a non-CM elliptic curve, $F:A\to\mathbb P^a$ any finite map, and $M=F^*\mathcal O(1)$. Let $\Gamma$ act on $A$ by affine automorphisms preserving $F$, with **faithful linear part**. Suppose this finite group acts trivially on a rational complementary summand of its tangent representation outside a rational space of dimension $d$. Then, uniformly in $A$ and its total dimension,
\[
                           |\Gamma|\ \le\ d!\ h^0(A,M)\ \exp(o(d)) .     \tag{2}
\]
For bounded $d$ allow a constant in place of the last factor. Here rational refers to the coordinate representation of the endomorphism algebra of the elliptic power, namely matrices over $\mathbb Q$. Indeed the isogeny identifies the rational endomorphism algebras, and the non-CM hypothesis gives $\operatorname{End}^0(E)=\mathbb Q$. Every rational subspace then gives a subtorus by clearing denominators of a matrix with that image. A holomorphic automorphism of a compact complex torus is affine, as its derivative is constant in invariant tangent coordinates.

Sections 3 and 4 prove (2). The argument uses only the existence of the finite invariant map on the original torus. Intermediate subgroups need not preserve the origin and the ambient polarization need not be a product.

## 3. Extracting a large signed permutation block

We use two finite-group results.

* [Collins, Theorem A](https://doi.org/10.1515/JGT.2007.032) gives an abelian normal subgroup of index at most $(u+1)!$ for a finite subgroup of $\operatorname{GL}_u(\mathbb C)$ when $u\ge71$. See also [the statement and attribution on p. 3](https://publications.mfo.de/bitstream/handle/mfo/4187/OWP-2024-13.pdf?isAllowed=y&sequence=1#page=3).
* [Bochert's primitive subgroup bound](https://link.springer.com/article/10.1007/s00013-023-01905-7) gives index at least $\lfloor(b+1)/2\rfloor!$ in $S_b$ for a primitive subgroup not containing $\operatorname{Alt}_b$.

First every finite rational linear group of degree $u$ has order at most $C^u u!$ for an absolute $C$. For a finite abelian subgroup, decompose into distinct rational isotypic subspaces of dimensions $s_i$ including multiplicities. On each, its image is cyclic of order $m_i$ with $\varphi(m_i)\le s_i$. Indeed simultaneous diagonalization gives a character with cyclic image, and its rational orbit contains all conjugate characters with the same kernel. Since $\varphi(k)\ge\sqrt{k/2}$ by the prime-power formula, $m_i\le2s_i^2$. The product of these orders is at most $\exp(O(u))$. Apply Collins, absorbing bounded degrees into the constant. For bounded degrees finiteness of the bound also follows by choosing a stable lattice and reducing modulo 3. An integral matrix $I+3^j B$, $j\ge1$, $B\not\equiv0\bmod3$, cannot have prime order, by binomial expansion.

Fix $\epsilon>0$. Let $B\subset\operatorname{GL}_u(\mathbb Q)$ be finite with
\[
                            |B|>u!\exp(\epsilon u).                     \tag{3}
\]
For sufficiently large $u$ depending only on $\epsilon$, we show that it contains a rational block of size $b\ge c_\epsilon u$ on which it has all **pure even sign changes and pure alternating permutations**, acting trivially outside the block. The stabilizer of this block has index at most $u$, acts on it by signed permutations, and has a kernel on it acting faithfully on an invariant complement.

Let $A_0\triangleleft B$ be an abelian subgroup of order at least $\exp(\epsilon u)/(u+1)$ and use its rational isotypic decomposition. The group $B$ permutes the distinct spaces, preserving their dimensions. For each fixed $C_0\ge2$, let $k$ count spaces of dimensions from 2 through $C_0$ and $v$ their total dimension. Restrict to their invariant sum and its complement. The order bound just proved gives
\[
                  |B|\le \exp(O_{C_0}(u))\, k!\,(u-v)! .
\]
For the first sum, the kernel of the permutation action on its $k$ spaces has order at most a product of bounded-dimensional orders. Since $v\ge2k$ and $\log(u!/(u-v)!)\ge v\log u-u$, we have $k=O_{C_0}(u/\log u)$. The contribution to $\sum_i\log m_i$ from spaces of dimensions $>C_0$ is at most $u\sup_{s>C_0}\log(2s^2)/s$. Taking $C_0$ large in terms of $\epsilon$, the $a$ distinct one-dimensional spaces must number at least $c'_\epsilon u$ because each contributes at most $\log2$. Their characters are pairwise distinct.

Their permutation image $P\subset S_a$ has order at least $a!\exp(-O_\epsilon(a))$: the kernel acts by signs on the lines and by a finite rational group on the remaining $u-a$ dimensions. Along each transitive orbit the axes may be rationally rescaled so the maps on them are signed permutations. To do so choose one vector on a reference line and transport it by the group to choose the others. The finite stabilizer of that line acts by signs.

A largest orbit has size $v_0\ge c''_\epsilon a$, since $|P|\le v_0^a$. Its induced transitive group has order at least $v_0!\exp(-O_\epsilon(v_0))$ by bounding the action on the complement by $(a-v_0)!$. Choose a minimal block of size $b\ge2$ on this orbit, allowing the full orbit if primitive, with $h=v_0/b$ blocks in its system. The order is at most $(b!)^h h!$. As
\[
        \log\big(v_0!/((b!)^h h!)\big)\ \ge\ (v_0-h)\log h-v_0 ,
\]
we have $h=O_\epsilon(1)$, hence $b\ge c_\epsilon u$. The setwise stabilizer $B_0$ of one such block has index $h\le u$. On the block its induced permutation action is primitive by the minimality of the block. It contains $\operatorname{Alt}_b$ by Bochert. Indeed, even the normal subgroup of $B_0$ acting trivially on the complement of the one-dimensional spaces and with **trivial permutation** on the other lines has permutation image on the block of size at least
\[
              \frac{|B|}{u\,C^{u-a}(u-a)!\,(a-b)!\,2^a}
                          \ \ge\ b!\exp(-O_\epsilon(b)).
\]
This includes all sign choices in the denominator. The image of this normal subgroup therefore contains $\operatorname{Alt}_b$ as well, by simplicity for $b\ge5$ and the order bound.

Lift any three-cycle in the block through that subgroup, squaring a lift of its inverse to remove all signs outside the block. The result is a signed three-cycle, trivial outside its triple and having even sign parity there. Two lines of the triple have distinct $A_0$-characters, so some element of $A_0$ has nonconstant signs on the triple. Its commutator with the signed cycle changes the signs of exactly two of the three lines and is trivial elsewhere. Conjugation gives all pair flips, hence all even sign changes. Removing the signs from the lifted cycles gives pure three-cycles and therefore the pure alternating group. This proves the block assertion. The complement is invariant under $B_0$ by the original decomposition into lines and the other isotypic spaces.

## 4. Why each large block costs polarization volume

### 4.1. Affine shifts and gluing

In such a block take an even number $b'$ of axes, $b'=b$ or $b-1$, large enough that $b'\ge6$. Write $A_1$ for their subtorus, $A_2$ for the complementary rational subtorus in the full ambient torus. The even sign changes and alternating permutations on the selected axes act trivially **linearly** on the complement. They lift uniquely to the affine subgroup in (2) because its linear part is faithful. On $A/A_1$ the lifts act by translations, hence give a homomorphism to an abelian group. All pair flips on these axes are conjugate, and the product of the flips of pairs $12$ and $23$ is the flip of $13$. Thus every pair flip gives zero translation on $A/A_1$.

In particular the affine lift of $g=(-I,I)$ on the two summands has translation in $A_1$. It has a fixed point on $A_1$, by surjectivity of multiplication by 2. After translating the origin on $A_1$ to this point, $F|_{A_1}$ is invariant under inversion. Therefore $c_1(M|_{A_1})$ has even periods on the integral lattice. To check this directly, restrict to each real two-torus given by two vectors of a lattice basis. The map on it factors continuously through the quotient of the real two-torus by inversion, a sphere with quotient map of topological degree two. The quotient is an oriented surface since inversion has four isolated simple branch points locally modeled on $z\mapsto z^2$. Its Euler characteristic is two by triangulating with those four branch values as vertices. The pullback of the hyperplane class consequently has even integral on every such pair. The Pfaffian of the integral alternating form, or abelian Riemann–Roch, now gives
\[
                              h^0(A_1,M|_{A_1})\ge 2^{b'}.             \tag{4}
\]

The overlap $C_1=A_1\cap A_2$ lies in $A_1[2]$ by the linear involution $g$ and is fixed by all pure alternating permutations on the selected axes. In fact $|C_1|\le16$, regardless of the integral gluing. Write $A_1=\mathbb C^{b'}/\Omega$ in the chosen signed coordinates. If $x$ is a lift of a fixed point, then $y=(1-(ijk))x\in\Omega$ is supported on the triple and has $j$ coordinate $x_j-x_i$. With two new indices $l,s$,
\[
                    (1-(jls))y=(x_j-x_i)(e_j-e_l)\in\Omega .
\]
Alternating permutations transport this axis difference to any ordered pair. Subtracting such lattice vectors, the class of $x$ has a representative constant on all coordinates except possibly the last. This is a rational subspace of dimension two, hence gives a subtorus of dimension two. Its 2-torsion has 16 points, proving the assertion.

The Riemann form has zero cross terms between the two spaces by invariance under $g$. The addition isogeny $A_1\times A_2\to A$ has kernel of size $|C_1|$. Hence
\[
                    h^0(A,M)
                      =\frac{h^0(A_1,M|_{A_1})h^0(A_2,M|_{A_2})}{|C_1|}
                      \ \ge\ 2^{b-5}h^0(A_2,M|_{A_2}).                 \tag{5}
\]
This uses only invariance of the numerical class under the linear part, since translating a line bundle preserves its numerical class. For several disjoint extracted blocks the estimate multiplies. The fixed-point test for each block takes place on the original torus. For the successive volume calculations the intersection of that block with the remaining complement is contained in the intersection already bounded on the original torus.

### 4.2. Iterating the size estimate

Start on the $d$ active dimensions. At a stage with $u$ remaining dimensions and linear group $B$, stop if $|B|\le u!\exp(\epsilon d)$ or $u$ is below the fixed threshold from §3. Otherwise (3) holds. Choose its block, pass to the setwise stabilizer and then to the kernel of the signed action on the block. The cost in order is at most $u\,2^b b!$. The new group acts trivially on the entire block, so proceed on $u-b$ active dimensions. Every nonterminal $u$ satisfies $C^u>\exp(\epsilon d)$ by §3. Each step thus removes at least $c_\epsilon' d$ dimensions and there are $O_\epsilon(1)$ steps. The disjoint signed permutation groups obtained in these steps each act trivially outside their own block.

With extracted sizes $b_j$ and $v=d-\sum b_j$, (5) gives
\[
 \begin{split}
 |\Gamma| &\le \exp(\epsilon d+O_\epsilon(\log(2d)))\,
                  v!\prod_j 2^{b_j} b_j!\\
           &\le \exp(\epsilon d+O_\epsilon(\log(2d)))\,
                   d!\,h^0(A,M).
 \end{split}
\]
Since every fixed $\epsilon>0$ is allowed, this proves (2). Even if a block is odd, its omitted axis costs at most the single extra factor of two already included in (5).

## 5. Applying the symmetry bound to the last quotient

Let $T_0\triangleleft D$ be its subgroup of translations. Divide by $T_0$, obtaining $A=Y/T_0$ and $F:A\to\mathbb P^G$. Its pullback line $M$ is ample. Put $h=h^0(A,M)$. The group $\Gamma=D/T_0$ acts affinely on $A$ with faithful linear part, and has the same linear parts on the common tangent space as the automorphisms of $Y$. Consequently
\[
                           \deg f/|D|=G!\,h/|\Gamma| .                 \tag{6}
\]
No bound on $|T_0|$ has been used. The linear maps preserve $K,L$ separately, since they are rational matrices preserving the periods $K/m+\tau L$. Their Euclidean operator norms for the metric of span.md are at most $\kappa$ by invariance of the relative polarization form of $N$. The principal Hermitian metric is scalar on the coordinates in this uniformization.

Choose a fixed bound $H=2^{O(\sqrt n)}$ large enough for (8) below, using the constant in (1). Apply the simultaneous-rank procedure of span.md §4; return a proper factor if obtained. We may assume every prime divisor of $m$ exceeds $\max(H^2,4G^2,3)$. For the proof choose any such $\ell$, without computing it. Let $\Gamma_0$ be the kernel of the action on $\mathcal D/\ell\mathcal D$, where $\mathcal D=L/K$ is the rank-two discriminant module. Then
\[
                              [\Gamma:\Gamma_0]=\exp(o(G)).              \tag{7}
\]
Here the action need not preserve the original hyperbolic pairing. To prove (7), every finite-order rational $G$-matrix has order at most $B_G=\exp(O(G^{2/3}\log(2G)))$. Its distinct cyclotomic orders $j$ each cost degree $\varphi(j)\ge\sqrt{j/2}$, whose sum is at most $G$. There are $O(G^{2/3})$ distinct orders, each at most $2G^2$. Their product bounds the order. No prime $>G+1$ divides $|\Gamma|$, by Cauchy's theorem and the cyclotomic degree for a prime order.

The image in $\operatorname{GL}_2(\mathbb F_\ell)$ therefore has order prime to $\ell$. Its scalar subgroup is cyclic of size at most $B_G$. For its projective image of order $t>1$, every nonidentity element fixes two distinct points on the projective line over the algebraic closure. Each point stabilizer is cyclic: it lies in an affine linear group and its kernel on the scalar multiplier is an $\ell$-group. Counting pairs of a nonidentity element and a fixed point, the orbits of points with nontrivial stabilizer orders $u_i$ satisfy $\sum_i(1-1/u_i)=2-2/t$. There are two or three such orbits. For two, both have order $t$. For three the sorted orders are $(2,2,u)$ or $(2,3,u)$ with $u\le5$ in the latter case. Thus $t\le\max(2B_G,60)$, proving (7).

Let $V$ be the rational fixed space of $\Gamma_0$ and $r=\dim V$. The action on an invariant complement of dimension $G-r$ is faithful. Apply (2) to $\Gamma_0$ in (6) to get
\[
                \frac{G!}{(G-r)!}
                    \ \le\ (\deg f/|D|)\,[\Gamma:\Gamma_0]\exp(o(G)).
\]
By (1) and (7), $r=o(G/\log G)$. Indeed $r\ge G/2$ would already give a logarithm of order $G\log G$. Otherwise each of the $r$ factorial factors is at least $G/2$.

It remains to justify the arithmetic use of this subspace. Set $b=|\Gamma_0|$ and $P=b^{-1}\sum_{\gamma\in\Gamma_0}\gamma$. This rational idempotent has image $V$ and operator norm $\le\kappa$, and $bP$ preserves $K,L$. It need not be orthogonal for the original metric. With $U=(\ker P)^\perp$, factor it as orthogonal projection to $U$ followed by $P|_U$. The orthogonal projections of $K,L$ have respective volumes $1/\operatorname{vol}L_U$ and $1/\operatorname{vol}K_U$. Since $bP(K)\subset K_V$ and similarly for $L$, we get
\[
                       \chi(V)\le\frac{(b\kappa)^{2r}}{\chi(U)}
                                      \le (b\kappa)^{2G}\le H.           \tag{8}
\]
Here $\log b=O(G\log(2G))$ by §3, so the fixed bound is of the required size. On $\mathcal D/\ell\mathcal D$ the integral operator $bP$ acts by $b$ times the identity, a unit by the cyclotomic observation. Its image is contained in the image of $L_V$. Therefore $\mathcal D_V$ of span.md has rank two at $\ell$. The simultaneous-rank lemma makes this true at every prime of $m$, without requiring $\ell$, $V$ or $D$ as input. It follows that $T\in B_V$. The short-flag procedure of span.md §5 supplies either a split or at most $4r-1$ squares. Try the candidate dimensions in increasing order, checking the stated bounds and equations; a successful smaller dimension suffices. This proves the theorem with the arithmetic time and space of span.md. All symmetry-group and polarization arguments are existence proofs and require no computation with a period matrix.

## 6. Why the polarization hypothesis matters

In the same last-layer model, **forget the polarization**. Smith normal form for $K\subset L$ has exactly two invariant factors equal to $m$ and the remaining ones equal to 1, since $L/K\simeq R^2$. In that basis
\[
                        Y\simeq E^2\times(E')^{G-2},\qquad
     E=\mathbb C/(\mathbb Z+\tau\mathbb Z),\quad
     E'=\mathbb C/(m^{-1}\mathbb Z+\tau\mathbb Z).
\]
On each block take the maps by inversion to the projective line, then the symmetric product, giving $\mathbb P^2\times\mathbb P^{G-2}$. Multiplication of binary forms maps this product finitely onto $\mathbb P^G$ with degree $\binom G2$, by assigning the two roots of the first factor for a generic form. The signed permutation group on the two elliptic blocks has order $2^G 2!(G-2)!$, and the composite degree is $2^G G!$. Thus the residual orbit count is at most $\binom G2$ **on every such unpolarized source**, regardless of its original lattice. This is a geometric escape from the large-fiber count in an unrestricted choice of polarization. The Smith identification can depend on the hidden plane and its matrix need not have small spectral distortion in the original principal metric. The example by itself supplies no efficient theta specialization using the original principal section.

## 7. Joint projection of many marks at the product polarization

There is also a simultaneous version of §1 **for the product numerical polarization**. Take any $u\ge1$, possibly growing with $n$, and a single finite map $f:Y^u\to\mathbb P^{uG}$ with pullback proportional to the product of the original principal polarizations. Suppose the deck orbit count is $\exp(o(uG))$. The same arithmetic alternative holds, without a dependence on $u$ in the arithmetic procedure. Here the codomain is one projective space. A tensor of independent projections to a product of projective spaces has a different intersection number.

Indeed the linear parts now preserve the Euclidean form and the lattice $K^u$. There is a canonical orthogonal decomposition of $K$ into indecomposable integral summands. To see this, call a nonzero vector indecomposable if it cannot be written as a sum of two nonzero orthogonal lattice vectors. Such vectors span the lattice by induction on integral squared length. Join two of them when their inner product is nonzero. The component spans are mutually orthogonal, sum to the lattice, and must be preserved up to permutation by all isometries. In an orthogonal direct sum each indecomposable vector belongs to one summand. Thus the decomposition of $K^u$ consists of $u$ copies of that of $K$.

After the rank lemma choose a prime $\ell\mid m$ for the proof as before. At most two summands $K_i$ of $K$ have nonzero discriminant quotient $K_i^\vee/K_i$ after reduction modulo $\ell$, since their direct sum has dimension two there. Call those summands active. On each, let $N_i$ be the kernel of the action of the full integral isometry group on its reduced discriminant quotient. Its index is $\exp(o(G))$ by the proof of (7), in dimension one or two. Put $V$ equal to the sum of the fixed spaces of the $N_i$ inside the active summands, and $r=\dim V$. The product of these groups acting on one copy of $K$, with the identity on the remaining summands, has order at most $\exp(O(G\log(2G)))$ and order prime to $\ell$. Average over it and compose with orthogonal projection to the active summands, which preserves both $K,L$. The resulting projection to $V$ satisfies (8) with $\kappa=1$ and induces the identity on the reduced discriminant quotient. Hence the same rank lemma and short-flag extraction apply.

For the dimension bound let $\Gamma$ denote the linear group after removing translations. It permutes at most $2u$ active summands among themselves. The subgroup fixing them individually and acting through the indicated kernels has index at most $(2u)!\exp(u\,o(G))$ and fixes $u$ copies of $V$ pointwise. Apply (2) to that subgroup on the translation quotient, exactly as in (6), to get
\[
           \log\frac{(uG)!}{(u(G-r))!}
                          \le \log((2u)!)+o(uG).
\]
The average log of the largest $ur$ factors of $(uG)!$ is at least $\log(uG)-1$. Thus $r(\log(uG)-1)\le2\log(2u)+o(G)$, which implies $r=o(G/\log G)$, and even $r\le2$ eventually if $\liminf(\log u)/G>0$. The proof uses no description of the joint map and does not assert the existence of a projection with this orbit count.

## 8. Small checks

Run **python -B astra/round2/jets/check_orbit.py** using the standard library and the adjacent check_span.py. The [toy verifier](check_orbit.py) checks 2,976 commutators of signed lifts and 24 affine translation systems in characteristics 2, 3, 5 and 7. It scans 70,912 two-torsion classes in lattices including mixed real-imaginary gluing, with eight alternating-invariant classes on each mixed fixture. It checks 127 nonidentity projective elements and their fixed points over quadratic finite fields, realizing the cyclic, dihedral and three exceptional triples. A separate lattice test verifies 60 nonorthogonal averages at odd prime, repeated and mixed moduli. The large-degree group theory and the complex geometric arguments above are proofs, independent of the finite checks.

