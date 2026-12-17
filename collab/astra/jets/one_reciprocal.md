# A single reciprocal cannot implement the flat full-kernel trace

Track 1A, first round. **Tier B**. This is an algebraic obstruction for a proposed replacement for the two-label sum. It gives no lower bound for cyclic-only projectors, sums of several such products, or ECDLP. No complexity hypothesis, Zhang lemma or numerical approximation is involved. The field can be algebraically closed of any characteristic, including 2 and 3. We only need $M$ an odd prime different from the characteristic. Put $n=\lceil\log_2 M\rceil$, $h=O(\sqrt n)$, and call an integer short if its magnitude is $2^{O(\sqrt n)}$.

## The proposed replacement

Suppose free short columns represent $X_i=[B^i]V$ after returning to the input, with $[M]V=0$. The carry matrix of general.md §2.3 gives short rows $Z_i=(AX)_i$ specializing to $O$, and $\sum d_iZ_i=M V$ as an identity in the free lattice. On $E[M]$ the two trivializations of $\mathcal P([M]U,V)=\mathcal P(U,[M]V)$ differ by the Weil pairing, up to inversion. Hence a product of sections with mixed coefficient $\sum d_i Z_i=M V$ can create the character $e_M(U,V)$ after the rows specialize to $O$, by comparing against a factor with the opposite mixed coefficient through $[M]U$. For example, the product of the ratios
\[
 \prod_i \frac{\sigma(t_i+[d_i]U+Z_i)}{\sigma(t_i+[d_i]U)}
\]
has constant amplitude in the row trivialization at specialization. Choose the anchors off the finite pole sets. The product still uses one reciprocal per row. The question here is whether a *single* reciprocal can replace all these denominators while retaining the full two-dimensional character projector.

## Statement

Let $L=\mathcal O_E([O])$ with standard section $\sigma$. Take integers $c_0,\dots,c_h$ with $c_0$ invertible modulo $M$. Assume
\[
 \sum_{i=1}^h c_i^2-c_0^2\equiv0\pmod{M^2}.
\]
For fixed $t_0,\ldots,t_h$ consider
\[
 W(U)=\frac{\prod_{i=1}^h\sigma(t_i+[c_i]U)}{\sigma(t_0+[c_0]U)} .
\]
The line of $W$ is $[M]^*R$ up to a constant line, by the theorem of the cube and divisibility of $\operatorname{Pic}^0(E)$. Choose such a pullback identification and use it to compare values over $E[M]$. Suppose $W$ is a nonzero constant there, allowing removable singularities. A character times a nonzero constant works too. These hypotheses describe the amplitude needed for a Fourier transform supported only at zero, respectively one character, on **all** of $E[M]$.

Suppose also that short integer rows $Z_0,\ldots,Z_h$ and an integer row $V$ satisfy
\[
 \sum_{i=1}^h c_i Z_i-c_0 Z_0=M V
\]
in the free lattice. Then for sufficiently large $M$, at every specialization for which all $Z_i$ become $O$, the point represented by $V$ is also $O$. Thus the proposed mixed coefficient cannot realize nontrivial test points.

## Proof

Drop numerator factors with $c_i=0\bmod M$ for the restriction argument. They are constant in the canonical pullback frame on $E[M]$ and cannot vanish there. Keep their rows in the final free-lattice calculation. Write $I$ for the retained numerator indices.

1. **Short simultaneous residues.** Put $s=4(h+1)$. The $M$ vectors $(u c_0,\ldots,u c_h)\bmod M$ fit in $s^{h+1}<M$ equal boxes in $[0,M)^{h+1}$. Subtract two in one box. Their nonzero difference multiplier $u\bmod M$ is invertible and yields residues $a_i\equiv u c_i\bmod M$ with $|a_i|<M/s$ simultaneously. Put
\[
 D=\sum_{i\in I}[a_i]^*[-t_i]-[a_0]^*[-t_0].
\]
Brackets on a single point in a divisor denote that point with coefficient 1.

2. **Flatness forces a divisor equality.** Fix $Y\in E[M]\setminus\{O\}$. The centered ratio at $X$ uses the values of $W$ at $[u](X+Y),[u](X-Y),[u]X$, with the middle value at $[u]X$ squared in the denominator. It is independent of $X\in E[M]$ in the pullback frame. The polarization identity for $\sigma$ writes this ratio, up to a nonzero factor independent of $X$, as the restriction of the rational function
\[
 f_Y(X)=
 \frac{\prod_{i\in I}\big(x([a_i]Y)-x(t_i+[a_i]X)\big)}
 {x([a_0]Y)-x(t_0+[a_0]X)} .
\]
Indeed the missing factors are the squared sections at $[u c_i]Y=[a_i]Y$. The theorem of the cube identifies the centered ratio line with a line depending only on $Y$. The pullback frame gives the same identification up to a scalar independent of $X$, since the two line isomorphisms extend over the complete curve in $X$. This also follows from the identity for each line before restriction. Use points with all three denominators nonzero. At most three $X$ are excluded because $c_0$ is a unit. Flatness makes every retained numerator factor nonzero at the same points.

The polar degree of $f_Y$ is at most $2\sum_{i\in I\cup\{0\}}a_i^2<M^2-3$. The function is therefore a nonzero constant on $E$. Its divisor is
\[
 (\tau_Y^*+\tau_{-Y}^*-2)D=0.
\]
This is an equality of integer divisors even when multiplication by some $a_i$ is inseparable. Along each $Y$-orbit the integer coefficients of $D$ form a periodic arithmetic progression, hence are constant. Thus $D$ is invariant by all of $E[M]$. Both its positive and negative parts have degree less than $M^2$, so $D=0$.

3. **Bound the denominators.** Each numerator fiber divisor is contained in the denominator fiber divisor. Translating by one of its points shows $E[|a_i|]\subset E[|a_0|]$ scheme-theoretically. Bézout and the degrees imply $|a_i|\mid |a_0|$. Set $k_i=|a_0/a_i|$ and $K=\operatorname{lcm}_{i\in I} k_i$.

Here is an elementary bound that handles inseparability. Translate the denominator fiber to the group $E[|a_0|]$. Its geometric points form a product of primary groups. On the prime-to-characteristic factors the group at $\ell^b$ is $(\mathbb Z/\ell^b)^2$. The numerator fibers are translates of subgroups, giving cosets at depth $v_\ell(k_i)$ in the tree of simultaneous low residues, with branching $\ell^2$. If the characteristic $p>0$ divides $a_0$, the geometric $p$-factor is $(\mathbb Z/p^b)^d$, $d\in\{0,1\}$. Dividing the geometric multiplicities by the denominator multiplicity gives positive weights $p^{-(2-d)v_p(k_i)}$ on the cosets. With no such factor the weights are 1. At every geometric point the total weight is 1.

For $\ell\ne p$, fix all other primary coordinates through a deepest coset of depth $e=v_\ell(K)$. At every level on this path the strict ancestor weights sum to less than 1, since the deepest coset contributes positively. Each of the $\ell^2-1$ siblings requires at least one additional coset, distinct across siblings and levels. Thus $h\ge 1+e(\ell^2-1)$. For $\ell=p$, fix all the prime-to-$p$ coordinates through a deepest coset, then average over the geometric $p$-factor. The resulting equality is $\sum_i p^{-2v_p(k_i)}=1$ over the cosets meeting the slice. It contains at least one term of maximal depth $e$. Group terms at depth $e$ into packets of $p^2$ and carry to depth $e-1$, continuing to the root. At least one packet is needed per level and each merge reduces the count by $p^2-1$. This gives the same bound, including $d=0$. Consequently
\[
 \log K\le (h-1)\sum_{\ell\ge2}\frac{\log\ell}{\ell^2-1}=O(h).
\]

4. **Return to free rows.** Write $a_i/a_0=\epsilon_i/k_i$, with $\epsilon_i=\pm1$. Reducing the mixed-coefficient identity modulo $M$ and using that $u,c_0$ are units gives
\[
 \sum_{i\in I}\epsilon_i(K/k_i)Z_i-K Z_0\equiv0\pmod M.
\]
Every entry is short, so this congruence is an integer equality. Subtract $c_0$ times it from the original identity multiplied by $K$. Every coefficient on the left is divisible by $M$, including the omitted rows. Divide in the free lattice to obtain $K V$ as an integral combination of the $Z_i$. At the specialization $[K]V=O=[M]V$, and $K<M$ is coprime to $M$, as required.

## Scope and checks

This argument has no runtime premise. It does not exclude a single reciprocal when only the projection onto one cyclic subgroup must vanish at nonhits. Nor does it rule out nonconstant amplitudes in a larger linear combination or an algorithm evaluating multiple reciprocals at once. The pigeonhole step is a proof of existence, not an efficient preprocessing instruction. The companion `check_reciprocal.py` performs deterministic finite algebra checks of centered ratios in characteristics 2, 3 and 43 and weighted partitions. Its naïve field enumeration takes $O(q^2)$ field tests and stores $O(q)$ points and lookup entries in the enumerated toy fields, with polynomial bit overhead per field operation. No ECDLP runtime gain is claimed.
