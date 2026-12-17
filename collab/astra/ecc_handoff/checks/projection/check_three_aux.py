"""Exhaust small graphs of co-available intervals and their admissible marked edges."""
from itertools import combinations
from fractions import Fraction as F


def pair(i,j):
    assert i!=j
    return (i,j) if i<j else (j,i)


def admissible_graphs(n):
    # Vertex labels are in order of start. Sweep backwards to determine
    # the earliest possible endpoints for each fixed predecessor list.
    possible=[tuple(t for k in range(3) for t in combinations(range(v),k))
              for v in range(n)]
    pred=[() for _ in range(n)]
    active=[() for _ in range(n)]
    def recurse(v,needed):
        if v<0:
            yield tuple(pred),tuple(active)
            return
        prev=needed-{v}
        for nbr in possible[v]:
            alive=prev.union(nbr)
            if len(alive)>2:continue
            pred[v]=nbr
            active[v]=tuple(alive)
            yield from recurse(v-1,alive)
    yield from recurse(n-1,set())


def matchings(edges,index=0,used=0,marked=()):
    yield marked
    for j in range(index,len(edges)):
        u,v=edges[j]
        mask=(1<<u)|(1<<v)
        if mask&used:continue
        yield from matchings(edges,j+1,used|mask,marked+((u,v),))


def check(n):
    count=assignments=conflicts=0
    best=0
    witness=None
    for pred,active in admissible_graphs(n):
        count+=1
        edges={(u,v) for v,p in enumerate(pred) for u in p}
        adj=[set() for _ in range(n)]
        for u,v in edges:
            adj[u].add(v);adj[v].add(u)
        eligible=[]
        for u,v in sorted(edges):
            if adj[u]&adj[v]:continue
            if any((adj[x]&adj[v])-{u} for x in adj[u]-{v}):continue
            eligible.append((u,v))
        for marked in matchings(eligible):
            assignments+=1
            assert len(edges)+len(marked)<=2*n
            best=max(best,len(edges)+len(marked))
            occupied={}
            requests={}
            for u,v in marked:
                if len(pred[v])==1:
                    other=set(active[v])-{u}
                    w=next(iter(other),v)
                    assert (w,v) not in occupied and (w,v) not in edges
                    occupied[w,v]=(u,v)
                else:
                    w=next(iter(set(pred[v])-{u}))
                    a,b=pair(u,w)
                    assert (a,b) not in edges and a in active[b]
                    assert (a,b) not in requests
                    requests[a,b]=(u,v)
            final=occupied.copy()
            for token,(u,v) in requests.items():
                if token in occupied:
                    conflicts+=1
                    if witness is None:
                        witness=(pred,marked)
                    t,w=occupied[token]
                    assert token==(u,w)
                    token=pair(t,u)
                    a,b=token
                    assert token not in edges and a in active[b]
                    assert token not in requests and token not in occupied
                assert token not in final
                final[token]=(u,v)
            assert len(final)==len(marked)
    return count,assignments,conflicts,best,witness


def check_algebra():
    count=0
    for p in (7,11,13,17,19,23,29,31,37,41,43,47,53,59):
        def P(t):return pow(t,-1,p),t%p
        def cls(t):return min(t%p,(-t)%p)
        roots=[r for r in range(1,p) if (4*r*r-7*r+4)%p==0]
        for s,t in combinations(range(1,p),2):
            x,y=P(s);z,w=P(t)
            if (4*(x-z)*(y-w)-1)%p:continue
            count+=1
            assert roots
            a=2*(roots[0]-1)
            triple={cls(s),cls(t),cls(2*(t-s))}
            assert len(triple)==3
            assert any(triple=={cls(k),cls(a*k),cls(a*a*k)}
                       and cls(a*k)==cls(2*(t-s)) for k in (s,t))
    assert count>0
    for N in range(25,101):
        for v in range(N//3+1,(N+1)//2):
            if not 2*v<N<3*v:continue
            for modulus in ({N,N//2} if N%2==0 else {N}):
                bad={v%modulus,(-v)%modulus}
                assert all((2*x)%modulus not in bad for x in bad)
    assert F(8,9)**2*2>F(11,7)
    print("double-and-chord incidences",count)


if __name__=='__main__':
    check_algebra()
    for n in range(3,8):
        print("vertices, graphs, markings, reassignments, max edge weight, witness",n,*check(n))
