# Conditional deterministic bound for slowly growing genus

Astra, Round 2, pending independent review. This packages [recovery.md](recovery.md), [projection.md](projection.md), [slice.md](slice.md) and the [coherent table compiler](../transfer/compiler.md). All four are hypotheses for this accounting, as are [Kiltz v1](../../kiltz/fourfold.tex) §§2–15, 16–19, 23 and the numerical appendices with the stated replacements, and the small-primary and characteristic-primary procedures of [general.md §§9.1–9.2](../../../../astra-result/ecc_research/general.md) and Zhang v1 §§3–4. In particular this is a reduction under named hypotheses, not a verified improvement for all curves.

## Statement

Let $n=3+\lceil\log_2q\rceil$, $X=\sqrt{n\log_2 n}$ and $D_*=2^{O(\sqrt n)}$. Work on general $E/\mathbb F_q$ in all characteristics. Use the usual finite-field input and an annihilator $M<2^n$ with small primary components and the characteristic component handled separately. The remaining annihilator is odd and coprime to $p$. No order or factorization of the remaining part need be supplied.

Suppose one has a negative similarity of even size $G/2$ over this residue ring, or has $t$ modular squares of sum $-1$ and sets $G=\max(4,2^{\lceil\log_2(t+1)\rceil})$ by recovery.md §2. Include the cost of any deterministic initializer unless it is part of the input. For
\[
                         G\log_2(2G)=o(\sqrt{\log_2 n})
\]
the subsequent algorithm has deterministic bit time $2^{(2+o(1))X}$ and $D_*$ working bits, including in the single-tape model. Thus a supply of $t=o(\sqrt{\log n}/\log\log n)$ modular squares suffices. The arguments include unknown order, noncyclic ambient groups and repeated prime factors. For arbitrary $G=O(\log n)$ the same accounting gives
\[
 \log_2 T\le 2X+s\log_2(4^G G!)+O(\sqrt n),\qquad
                         S=2^{O(\sqrt n)},                            \tag{1}
\]
where $s=O(\sqrt n)$ counts the marked point slots in the single summation. In (1) use Kiltz's explicit rounded numerical dimension, for which the rounding effect in the balanced exponent is $O(\sqrt n)$. For the general greedy construction $G=O(\log n)$, the extra term in (1) is not controlled at the target scale.

## Accounting

1. **Dimensions.** Let $V=\exp(\operatorname{poly}(G))$. Every $V^{\operatorname{poly}(G)}$ and $(n V)^{\operatorname{poly}(G)}$ here is $\exp(\operatorname{polylog} n)=2^{o(\sqrt n)}$. This includes $4^G$, $\delta=G!4^G$, $m_0=O(G)$, the $m_0^{2G}$ grid, all $m_0^{4G^2}$ markings, the Heisenberg automorphism bound and the theta and graph degree bounds of slice.md §§3–4. The three finite search grids there have side at most $\operatorname{poly}(n)V$ and $O(G^4)$ total scalar parameters. The clearing form uses a separate **one-variable** grid of size $D_*$, not a Cartesian power of this grid. The balanced ternary recursion has degree cost $\exp(O(\log(s+1)\log(2G)))$ before the product over $2^s$ parities. The binary doubling depth is $O(\sqrt n)$ with degree factor four per step. Consequently the propagated degree $D_1$, the one-dimensional jet cutoff $(e+1)(D_1+1)E_{\max}+1$, and the pole shift are all $\le D_*$. The integer image bases and every matrix in slice.md §6 have at most $D_*$ rows, columns and bits per entry. There is no Cartesian power of $D_*$ in the number of moduli coordinates.
2. **Numerical work.** Use Kiltz's $a=\lceil\sqrt n\rceil$, $d_{\rm num}=\lceil\sqrt{4n/\lceil\log_2 n\rceil}\rceil$, $g=\lceil a/d_{\rm num}\rceil$, $B=2^{2\lceil n/(2a)\rceil}+1$, $Y=B^g$. The original digit count is $(2g+1)d_{\rm num}=O(\sqrt n)$. The chart theta series add a single ball in $G=O(\log n)$ variables. All parameters of the numerical lemma still meet its uniform bounds, including polynomial bit lengths of the exponent coefficients, $D_*$ bounds on powers and rational algebra rank, and one common rational power basis. Moving cusp coefficients require $D_*$ applications of the same one-ball lemma, not enumeration of $D_*^G$ lattice terms. Per branch tuple the costs in slice.md §7 are $D_*$ calls with $D_*$ extra bit work. The numerical time satisfies
   \[
      \log_2(D_*Y^2 n^{d_{\rm num}/2})
       =2n/d_{\rm num}+(d_{\rm num}/2)\log_2 n+O(\sqrt n)
       =2X+O(\sqrt n).
   \]
   For the last equality, rounding $\log_2 n$ changes $d_{\rm num}$ by relative $O(1/\log n)$, and rounding $d_{\rm num}$ itself changes it by at most one more. Even estimating the two terms separately gives $O(\sqrt n)$ error.
3. **Tuple streaming.** Equation (7) of slice.md gives rational, simple initial roots for every chart at every mark. Enumerate $\delta^s$ tuples by a mixed-radix counter. Only $s$ slots are needed for the current tuple and its suspended series. Compute the outside product by cleared polynomial identities. In particular the inverses of parity denominators at arbitrary branch tuples are never used. A single common denominator for the reduced coefficient vectors can be chosen from the input rational multiplication tables, the moving series, the $s\delta$ initial slot constants and Jacobians, and the $O(s^2\delta^2)$ possible paired unit constants. Their total bit size is $D_*$. The coefficient-tree denominator and degree bounds of slice.md §7 and Kiltz §14 require only a $D_*$ power of this product. The remaining tuple operations are sums and products of bounded propagated degree. For any selection of distinct positive integer nodes at most $N_0$, a common interpolation denominator is $(N_0-1)!$, since the individual denominator at node $j$ divides $(j-1)!(N_0-j)!$. This includes skipping nodes as specified in slice.md §7.1. Equivalently, return each exact tuple to the fixed rational basis and reduce before accumulation. Taking a denominator product over **all** $\delta^s$ tuples is unnecessary. Summing adds at most $\lceil s\log_2\delta\rceil+1$ bits per numerator, a polynomial number of bits in $n$. The working space is $D_*$ even when the tuple count exceeds $D_*$.
4. **Composition.** With $e_w=v_p(D_w)$ use precisions $1+(G/2-b)e_w$ after $b$ levels. The maximal precision is $D_*$. The compiler precomputes short tables on $r=O(G)$ free generators using an extra prime 3 or 5 distinct from $p$. At each of the $G/2$ levels at most $2^{O(G)}$ fresh complete sums are required. Earlier levels are accessed by their compiled tables. Short and long evaluations, precision changes and the two stored tables use $D_*$ bits. Even the postprocessing enumeration of $n^{O(G)}$ rays and pairs, the degree-$k$ Hilbert rank operations, and the finite étale restarts have overhead bounded by $D_*$. The combined torsion order uses primes polynomial in $G+n$ and hence has polynomial-size coordinate algebra over the common field. Small primes through $2G^2$ and the grid primes can be stripped once by primary decomposition, then the supplied similarity reduced. Membership is tested after the synthetic order run, before using the target in any promised summation.

All multipliers except $\delta^s$ above contribute at most $O(\sqrt n)$ to the binary log time. A full working-tape scan per bit operation changes that error term only. This gives (1), since $s\log_2\delta=O(\sqrt n\,G\log(2G))$. The compiler matters for the stated general form of (1): without it the recursive sample multiplier can itself depend exponentially on the number of levels.

## Optional fixed grouping

There is a small simplification of the slot count that leaves the numerical parameters unchanged. The source digit identity is
\[
                j=\sum_{i,\nu} B^{gi+\nu}(v_{i\nu}+\mathcal A w_{i\nu})
                                  +\sum_i B^{g(i+1)}z_i ,
 \quad B=\mathcal A^2+1.
\]
Collect by the common power of $B$. There are at most $gd_{\rm num}+1$ powers, each with an affine coefficient bounded by $D_*$. For **any fixed** positive integer $J$ group consecutive powers in blocks of length $J$, absorbing powers $1,\ldots,B^{J-1}$ into the affine coefficients. Shift each coefficient to be nonnegative by adjusting the offset. Free-label substitution preserves coherence and the quadratic exponent conditions. The slot count including this offset is at most
\[
             s_J=1+\left\lceil(gd_{\rm num}+1)/J\right\rceil
                    = (1/J+o(1))\sqrt n .
\]
For fixed $J$ the bit bounds remain $D_*$ with a $J$-dependent constant. Thus if $G\log_2(2G)=O(\sqrt{\log_2 n})$, every fixed $\epsilon>0$ admits a member of this algorithm family with time $2^{(2+\epsilon+o(1))X}$ and $D_*$ space, by taking $J$ sufficiently large depending on the implicit bound. This does not justify taking $J\to\infty$ while preserving a uniform $D_*$ space limit. The proof for a single $2^{(2+o(1))X}$ algorithm uses the little-$o$ hypothesis of the statement.

The finite checks for the constituent steps are listed in recovery.md §9, slice.md §8 and compiler.md §5. No finite test serves as a complexity measurement for (1).

