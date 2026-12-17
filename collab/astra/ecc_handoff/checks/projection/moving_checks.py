"""Fixed comparison of moving lifts with direct interval sums on small cycles.

Uses a Sidon subset of a cycle of length 13. Does not take inputs.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations

A={0,1,3,9}
v=13


def centered_values(N,t):
    h=F(N,2*v)
    e=max(F(0),min(t,5*h/12-t/4,7*h/8-t))
    center=(1+e)*v/2
    return center-v*t/2,center+v*t/2,2*center


def example(N):
    H=F(N,2*v)
    grid={F(j,16) for j in range(1+int(16*(1+H)))}
    pieces=[F(0),H/3,11*H/18,7*H/8,1+H]
    grid.update(pieces)
    # All changes of either interval endpoint or of the sum window.
    for l,r in zip(pieces,pieces[1:]):
        ll,lu,lc=centered_values(N,l)
        rl,ru,rc=centered_values(N,r)
        for x,y in [(ll,rl),(lu,ru),(lc-F(N,2),rc-F(N,2))]:
            if x==y: continue
            for z in range(-N,2*N):
                if min(x,y)<z<max(x,y):
                    grid.add(l+(z-x)*(r-l)/(y-x))
    first=sorted(grid)
    grid.update((x+y)/2 for x,y in zip(first,first[1:]))
    prev=set()
    count=0
    histories=[set() for _ in range(N)]
    for t in sorted(grid):
        l,r,s0=centered_values(N,t)
        P={x for x in range(-N,N) if l<=x<r and x%v in A}
        assert prev<=P
        prev=P
        plus={x for x in P if x-v in P}
        minus={x for x in P if x+v in P}
        ss={z for z in range(-N,2*N) if abs(2*(z-s0))<N or 2*(z-s0)==-N}
        dd={z for z in range(-N,N) if -N<=2*z<N}
        assert len(ss)==len(dd)==N
        for mul,left,right,window in [(1,plus,minus,ss),(-1,plus,plus,dd)]:
            full=Counter(x+mul*y for x in P for y in P if (x-y)%v)
            discarded=Counter(x+mul*y for x in left for y in right if (x-y)%v)
            for z in window:
                assert full[z]-discarded[z]==(1+(mul==1))*int(full[z]!=0)
            got={z%N for z in window if full[z]}
            if mul==1: S=got
            else: D=got
        for c in range(N):
            values={x%N for x in P}|{(c-x)%N for x in P}
            actual={(x+y)%N for x,y in combinations(values,2) if 2*(x-y)%N}
            alleged=S|{(2*c-x)%N for x in S}|{(x+c)%N for x in D}
            exceptions={2*x%N for x in values}
            if not N%2:
                exceptions.update((2*x+N//2)%N for x in values)
            assert (alleged-actual)<=exceptions
            assert histories[c]<=actual
            histories[c]=actual
            assert len(alleged-actual)<=2*len(values)
            count+=1
        if t==1+H:
            assert D=={z%N for z in dd if z%v}
    return len(grid),count


if __name__=="__main__":
    tests=[example(N) for N in (32,33,34,35,36,37,38)]
    print('moving-window slices and slice/translation tests',*[sum(k) for k in zip(*tests)])

