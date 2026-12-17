"""Finite checks for the static stream proof, (F15) and (F16).

Only abstract partitions and anonymous blocks are used. No group implementation.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, log2, prod


def partitions(prefix, n):
    if len(prefix)==n:
        yield prefix
    else:
        for x in range(max(prefix,default=-1)+2):
            yield from partitions(prefix+(x,), n)


def chain_check():
    groups=edges=orders=0
    for n in range(1,8):
        for labels in partitions((),n):
            groups+=1
            last={}
            pairs=[]
            for j,x in enumerate(labels):
                if x in last:
                    pairs.append((last[x],j))
                last[x]=j
            current=list(range(n))
            total=0
            for ell,(i,j) in enumerate(reversed(pairs),1):
                edges+=1
                assert current[:j+1]==list(range(j+1))
                K={root for root in current[j+1:] if root<j}
                assert i not in K and len(K)<ell
                total+=len(K)+1
                valid=0
                for pi in permutations(range(j)):
                    orders+=1
                    valid+=K.issubset(pi[:pi.index(i)])
                assert valid*(len(K)+1)==factorial(j)
                for pos in range(j,n):
                    if current[pos]==j:
                        current[pos]=i
            a=len(pairs)
            assert total<=a*(a+1)//2
            assert all((labels[i]==labels[j])==(current[i]==current[j])
                       for i,j in product(range(n),repeat=2))
    print("partitions, insertions, prefix orders",groups,edges,orders)


def entropy(counts):
    n=sum(counts.values())
    return sum(v/n*log2(n/v) for v in counts.values() if v)


def anonymous_blocks():
    comparisons=0
    # D available block numbers, after removal of the reserved suffix.
    for D,p,h in ((5,3,1),(5,3,2),(4,3,3)):
        pts=[]
        for b in permutations(range(D),p):
            for signs in product(range(h),repeat=p):
                U=tuple(zip(b,signs))
                M=(b[0]+b[1]*b[2]+signs[1]+signs[2])%3
                pts.append((U,M))
        for pi in permutations(range(p)):
            information=0.
            for index,i in enumerate(pi):
                P=pi[:index]
                known=Counter()
                joint=Counter()
                for U,M in pts:
                    key=(tuple(U[x] for x in P),M)
                    known[key]+=1
                    v=(U[i][0],(U[i][1]+1)%h)
                    joint[key,v]+=1
                q=(D-index)*h
                div=sum(v/len(pts)*log2(v*q/known[key]) for (key,_),v in joint.items())
                assert abs(div-(log2(q)+entropy(known)-entropy(joint)))<1e-11
                information+=div
                # Distance between uniform blocks before and after the exclusion.
                delta=(F(p-index,D-index)+F(D-p)*(F(1,D-p)-F(1,D-index)))/2
                assert delta==F(p-index,D-index)
                comparisons+=1
            assert abs(information-entropy(Counter(M for U,M in pts)))<1e-11
    print("chain rules with ordered conditional blocks", comparisons)


def numerical():
    # Bounding ln(2) from above via its series with ratio below 1/9.
    ln2=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(5))+F(2,11*3**11)*F(9,8)
    b=F('1.87')
    c=F('0.3514')
    assert ln2<F('0.6932') and c**3>ln2/16 and F('1.518')**3>b**2
    # m <= 2 R^(3/5), R >= 2^252.
    assert 3*F(1,2**100)+8*F(1,2**50)<F(1,2**46)
    area=b*(1-F(1,2**46))-c*F('1.518')*(3*b*b/8+F(1,2**12))-F(4,64*2**126)
    assert area>F('1.17036')
    assert (2**43+1)*2**30<2**127
    assert F('1.17')**5*2**(254*3)>(2**43+1)*2**(144*5)
    print("finite mean coefficient > 1.17036, stated 1.17; 1 TiB case > 2^144")


if __name__=="__main__":
    chain_check()
    anonymous_blocks()
    numerical()

