"""Fixed incidence and polynomial checks for section 11.2 over F_19."""
p = 19
points = {(x,y) for x in range(p) for y in range(p)
          if (y*y-x**3-2*x-12) % p == 0}
assert len(points) + 1 == 18
P,Q,X,XP,XQ = (3,8),(2,9),(10,5),(12,4),(12,15)
assert {P,Q,X,XP,XQ} <= points
# Each nonvertical tangent meets the cubic with multiplicity three.
for x,y in (P,Q):
    m = (3*x*x+2)*pow(2*y,-1,p) % p
    assert (m*m - 3*x) % p == 0
assert P[0] != Q[0]
# X, R and -(X+R) lie on a nonvertical line.
for R,S in ((P,XP),(Q,XQ)):
    assert len({X[0],R[0],S[0]}) == 3
    assert ((R[1]-X[1])*(S[0]-X[0]) - (-S[1]-X[1])*(R[0]-X[0]))%p==0
assert [(y-3*x+1)%p for x,y in (P,X,XP,XQ)] == [0,14,7,18]
assert (3*2*P[1]-3*P[0]**2-2)%p==0
assert pow(7*pow(14,-1,p),6,p) == pow(18*pow(14,-1,p),6,p) == 11
assert 11**3 % p == 1
print("F19 example: 18 points, distinct order-three subgroups, both reduced values = 11")
