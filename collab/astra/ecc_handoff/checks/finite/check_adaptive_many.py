"""Multi-trigger entropy bound: exact rational constants and adaptive trajectory checks."""
from fractions import Fraction as F
from itertools import permutations, product
from collections import Counter


def log_interval(x,terms=128):
    """Natural log via 2 atanh((x-1)/(x+1)), with positive-tail bounds."""
    x=F(x)
    assert x>=1
    y=(x-1)/(x+1)
    lo=2*sum(y**(2*j+1)/(2*j+1) for j in range(terms))
    return lo,lo+2*y**(2*terms+1)/((2*terms+1)*(1-y*y))


def constants():
    d=list(map(F,['7.125']+['1.5']*5+['1']))
    rows=[
        '8.352 21.674 29.608 32.188 32.851 33.011',
        '2.547 5.351 7.021 7.564 7.707',
        '2.547 5.351 7.021 7.579',
        '2.547 5.351 7.073',
        '2.547 5.477',
        '2.656',
    ]
    table=[[F(1)]+list(map(F,row.split())) for row in rows]
    k=len(table)
    u=[];v=[]
    for ell,row in enumerate(table):
        assert len(row)==k+1-ell
        u.append([log_interval(b/a)[0]/p for p,(a,b) in enumerate(zip(row,row[1:]),1)])
        v.append([(b-a)/(p*d[ell]) for p,(a,b) in enumerate(zip(row,row[1:]),1)])
    for ell in range(k-1):
        for p in range(len(u[ell+1])):
            assert v[ell][p+1]<=u[ell+1][p]
    L,D,l=F('2.729'),F('1.104'),F('.6932')
    assert sum(u[0])>L and log_interval(2)[1]<l
    for j,x in enumerate(d):
        g=log_interval(x)[1]-1+1/x
        assert g+(v[j-1][0] if j else 0)<=D
    U=2**126
    mass=sum((row[-1]-1)/x for row,x in zip(table,d))
    error=(D*(k+1)*(2+F(1,U))+mass*F(2*U,U-2))/L
    assert error<22
    for eta,s,value in [(F('.63'),F(1,512),F('1.25389')),
                        (F('.635'),0,F('1.25336'))]:
        C=(D+l*eta)/L
        assert C>F(1,2)
        assert F(8,9)/C>(value+l*s/(L*C)+F(48,U))**2
        assert value**2>F(355,226)
    assert (F(16*113,9*355)*L-D)/l>F('.63516')
    print('exact comparisons passed; L lower, error upper:',float(sum(u[0])),float(error))


def trial(pool,p,h,x,ell):
    # Each pair of choices contains distinct affine orbits even modulo +/-.
    forms=[[(1,0)],[(0,1)],[(2,0),(3,0)],[(1,1),(-1,1)],[(0,2),(-1,2)]]
    state=0
    last={}
    path=[]
    read=[]
    triggers=[]
    used=0
    for j,choices in enumerate(forms):
        a,b=choices[(state+j)%len(choices)]
        path.append((a,b))
        value=(a+b*x)%p
        if not value:break
        canonical=min(value,p-value) if h==2 else value
        if canonical in last:
            i,old=last[canonical]
            ori=int(value!=old)
            assert value==((-1)**ori*old)%p
            triggers.append((j,i,ori))
        else:
            i=None
        if i is not None and len(triggers)>ell:
            num,sign=read[i]
            V=num,(sign+ori)%h
        else:
            V=pool[used]
            used+=1
        last[canonical]=j,value
        read.append(V)
        state=(3*state+V[0]+V[1]+1)%8
    return tuple(path),tuple(read),tuple(triggers)


def toy(h):
    # Small tests for k=3, with genuine triple orbits.
    p=11
    R=(p-1)//h
    m=5
    k=3
    stats=Counter()
    ownership={}
    tested=set()
    for blocks in permutations(range(R),m):
        if blocks[0]>=2:continue
        for orientations in product(range(h),repeat=m):
            pool=tuple(zip(blocks,orientations))
            for x in range(1,p):
                worlds=[trial(pool,p,h,x,t) for t in range(k+1)]
                stats['trials']+=1
                for ell in range(1,k+1):
                    base=worlds[-1]
                    if len(base[2])<ell:
                        assert worlds[ell-1]==worlds[ell]==base
                        continue
                    j,i,orientation=base[2][ell-1]
                    owner=(base[0][:j+1],i,orientation)
                    if owner in ownership:
                        assert ownership[owner]==(ell,x)
                    else:
                        ownership[owner]=ell,x
                    if worlds[ell-1][0]!=worlds[ell][0]:
                        stats['changed suffix']+=1
                    for path,read,trigs in worlds[ell-1:ell+1]:
                        assert path[:j+1]==base[0][:j+1] and read[:j]==base[1][:j]
                        assert trigs[:ell]==base[2][:ell]
                        marks=[]
                        for z in range(k-ell):
                            if ell+z<len(trigs) and trigs[ell+z][1]<j:
                                marks.append(trigs[ell+z][1])
                                stats['hidden']+=1
                            else:
                                if ell+z<len(trigs) and trigs[ell+z][1]==j:
                                    stats['triple with latest predecessor']+=1
                                marks.append(j+z)
                        assert i not in marks and len(set(marks))==len(marks)
                        tested.add((j,i,tuple(marks)))
    for j,i,marks in tested:
        count=0
        kept=[0]*(len(marks)+1)
        for perm in permutations(range(j+k-1)):
            count+=1
            for a in range(len(kept)):
                if all(perm.index(z)<perm.index(i) for z in marks[:a]):
                    kept[a]+=1
        assert all(c*(a+1)==count for a,c in enumerate(kept))
    assert all(stats[key]>0 for key in ['changed suffix','hidden','triple with latest predecessor'])
    print('toy h=',h,'mark patterns',len(tested),dict(stats))


if __name__=='__main__':
    constants()
    toy(1)
    toy(2)

