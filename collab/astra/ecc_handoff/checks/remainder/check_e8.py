"""Exact finite shell check for E8, A=2, B=5, H=floor(8*B^2/24)=8.
No field curves or external data. Pure Python 3.
"""
from math import isqrt
from collections import Counter
from itertools import product

# Rows 2*simple_roots in the standard doubled Euclidean coordinates.
def e8_rows():
    rows = [[1]+[-1]*6+[1],[2,2]+[0]*6]
    for j in range(1,7):
        t=[0]*8
        t[j-1],t[j]=-2,2
        rows.append(t)
    return rows

def dot(x,y): return sum(a*b for a,b in zip(x,y))

def det(M):
    if len(M)==1: return M[0][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]])
               for i,x in enumerate(M[0]) if x)

B=5
A=2
H=(8*B*B)//24
rows=e8_rows()
assert abs(det(rows))==256
G=[[dot(x,y)//4 for y in rows] for x in rows]
assert all(G[i][i]==2 for i in range(8)) and det(G)==1
assert all(dot(x,y)%4==0 for x in rows for y in rows)
neighbors=[[j for j,g in enumerate(row) if g==-1] for row in G]
assert all(g in [-1,0,2] for row in G for g in row)
rad=[B**i for i in range(8)]

def orbits():
    seen=bytearray(B**8)
    for start in range(B**8):
        if seen[start]: continue
        stack=[start]; seen[start]=1; size=0
        while stack:
            k=stack.pop(); size+=1
            a=[k//r%B for r in rad]
            for i,nbr in enumerate(neighbors):
                # reflection z -> z-<z,alpha_i> alpha_i
                h=(sum(a[j] for j in nbr)-a[i])%B
                v=k+(h-a[i])*rad[i]
                if not seen[v]:
                    stack.append(v); seen[v]=1
        coeffs=[start//r%B for r in rad]
        z=tuple(sum(c*x for c,x in zip(coeffs,col)) for col in zip(*rows))
        yield z,size

def residue_series(z):
    # w is twice an E8 vector iff all coordinates have the same parity
    # and sum(w) is divisible by four. Enumerate z+5*w in the norm-ball.
    out=Counter(); radius=isqrt(8*B*H)
    for parity in [0,1]:
        choices=[]
        for x in z:
            lo=-((radius+x)//B); hi=(radius-x)//B
            choices.append(range(lo+(parity-lo)%2,hi+1,2))
        for w in product(*choices):
            if sum(w)%4: continue
            n=sum((x+B*t)**2 for x,t in zip(z,w))
            if n>8*B*H: continue
            assert n%8==0
            out[n//8]+=1
    return out

def shell(z):
    # u=x+A*y, v=y-A*x.  u=z and v=-A*z modulo B.
    u=residue_series(z); v=residue_series(tuple(-A*x for x in z))
    return [sum(n*v[j*B-i] for i,n in u.items()) for j in range(H+1)]

def solve_mod(S,p):
    mat=[[x%p for x in row]+[1] for row in S]; piv=[]
    for j in range(H+1):
        i=len(piv)
        w=next((l for l in range(i,len(mat)) if mat[l][j]),None)
        if w is None: continue
        mat[i],mat[w]=mat[w],mat[i]
        t=pow(mat[i][j],-1,p)
        mat[i]=[x*t%p for x in mat[i]]
        for l in range(len(mat)):
            if l==i: continue
            t=mat[l][j]
            mat[l]=[(x-t*y)%p for x,y in zip(mat[l],mat[i])]
        piv.append(j)
    if any(row[-1] for row in mat[len(piv):]): return None
    v=[0]*(H+1)
    for i,j in enumerate(piv): v[j]=mat[i][-1]
    assert all(dot(row,v)%p==1 for row in S)
    return v

if __name__=='__main__':
    cases=list(orbits())
    assert sum(size for _,size in cases)==B**8
    S=[shell(z) for z,_ in cases]
    totals=[sum(row[j]*size for row,(_,size) in zip(S,cases)) for j in range(H+1)]
    expected=[1]+[480*sum(k**7 for k in range(1,j+1) if j%k==0) for j in range(1,H+1)]
    # E8^2 has theta series E4^2=E8.
    assert totals==expected
    print('classes',len(cases),'residues',B**8,'H',H,'theta totals',totals)
    for p in [2,3,5,7,11,13,17,19,23,29,31]:
        weights=solve_mod(S,p)
        print('p',p,weights)
        if p!=5: assert weights is not None
