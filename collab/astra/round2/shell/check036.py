"""Exact small-scale checks for #036. Python 3.10+, no external files.
The complex theta cancellation uses a frequency reflection, no floats.
"""

from itertools import combinations_with_replacement, product
from math import gcd, isqrt


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def prime(b):
    return b >= 2 and all(b % k for k in range(2, isqrt(b)+1))


def mu_test():
    records = []
    for b in range(7, 1200, 6):
        if not prime(b):
            continue
        om = next(j for j in range(b) if (j*j-j+1) % b == 0)
        def odd(v):
            v %= b
            return v if v % 2 else v-b
        sols = [tuple(odd(a*pow(om, i, b)) for i in range(3)) for a in range(b)]
        assert all(abs(x-y+z) >= b and (x-y+z) % b == 0 for x,y,z in sols)
        m = min(dot(z,z) for z in sols)
        assert 3*m >= b*b and m <= b*(b-2)
        if b == 13:
            assert m == 91
        records.append((b,m))
    assert len(records) > 60
    print("order-six odd-vector minima", len(records), "last", records[-1])


def gauss_rows(b, a, limit):
    rows = [[0]*(limit+1) for _ in range(b)]
    for i in range(limit+1):
        for x in range(-isqrt(i),isqrt(i)+1):
            y = isqrt(i-x*x)
            if x*x+y*y != i:
                continue
            for z in {y,-y}:
                rows[(x+a*z) % b][i] += 1
    return rows


def convolution(x,y):
    out = [0]*len(x)
    for i,u in enumerate(x):
        if u:
            for j,v in enumerate(y[:len(x)-i]):
                out[i+j] += u*v
    return out


def rational_rank(rows):
    basis = {}
    for xs in rows:
        row = list(xs)
        while True:
            j = next((i for i,x in enumerate(row) if x), None)
            if j is None:
                break
            if j not in basis:
                basis[j] = row
                break
            z = basis[j]
            row = [z[j]*x-row[j]*y for x,y in zip(row,z)]
            g = gcd(*row)
            if g > 1:
                row = [x//g for x in row]
    return len(basis)


def cutoff(rows):
    maxh = len(rows[0])-1
    for h in range(maxh+1):
        left = [row[:h+1] for row in rows]
        if rational_rank(left) == rational_rank([r+[1] for r in left]):
            return h
    return None


def orbit_check():
    done = 0
    for b, a in ((41,9), (65,8), (97,22), (257,16), (1025,32)):
        assert (a*a+1)%b == 0
        for h in (1, 2, 3, 4, 6, 8):
            # sqrt(b)>2+2sqrt(h), using only integer comparisons.
            if b <= 4*(1+h) or (b-4*(1+h))**2 <= 64*h:
                continue
            rows = gauss_rows(b,a,4*h)
            base = [1] + [0]*(4*h)
            for t in (0,1,2):
                goal = [0]*(4*h+1)
                goal[t*t] = 1
                for w in (1,-1,a,-a):
                    assert rows[t*w % b] == goal
            all_rows = []
            for choices in combinations_with_replacement((0,1,2),h):
                row = base
                for idx in choices:
                    row = convolution(row, rows[idx])
                all_rows.append(row)
            assert cutoff(all_rows) == 4*h
            done += 1
    print("zero plus two unit orbits", done)
    # The exact restriction round-trip to a smaller prime via a Gaussian ideal.
    for b,a in ((65,8), (169,70), (325,18)):
        assert (a*a+1)%b == 0
        k = b//13
        small = gauss_rows(13,a % 13,9)
        large = gauss_rows(b,a,9*k)
        gen = next((x,a1) for x,a1 in product(range(-isqrt(k),isqrt(k)+1),repeat=2)
                   if x*x+a1*a1 == k and (x+a*a1)%k == 0)
        w = (gen[0]+a*gen[1])%b
        assert gcd(w,b) == k
        for t in range(13):
            assert large[(t*w)%b] == [small[t][i//k] if i%k == 0 else 0
                                      for i in range(9*k+1)]
    print("Gaussian-ideal scaling", 39)


def gf2_slope(b,a,h,limit):
    folded = gauss_rows(b,a,limit)
    rows = sorted({sum((x%2)<<j for j,x in enumerate(f)) for f in folded})
    mask = (1 << (limit+1))-1
    pivots = {0: 1}
    dims = [1]
    for _ in range(h):
        out = {}
        for f in rows:
            bits = [j for j in range(limit+1) if f>>j&1]
            for r in pivots.values():
                v = 0
                for j in bits:
                    v ^= r << j
                v &= mask
                while v:
                    j = (v&-v).bit_length()-1
                    if j not in out:
                        out[j] = v
                        break
                    v ^= out[j]
        pivots = out
        dims.append(len(pivots))
    return dims


def characteristic_two():
    row = gauss_rows(5,2,2)
    assert [f[1] for f in row] == [0,1,1,1,1]
    # Fourier q0 coefficient z+z^2+z^3+z^4 = 1 over GF(2).
    q1 = sum((row[j][1]%2)<<j for j in range(5))
    assert q1 ^ 0b11111 == 1
    measured = []
    for b,a,dq,d2 in ((5,2,1,1),(13,5,9,7),(17,4,16,12),(25,7,34,25),
                      (29,12,49,35),(37,6,81,57),(65,8,240,168)):
        dims = gf2_slope(b,a,5,5*dq+30)
        measured.append((b,dims[-1]-dims[-2]))
        assert measured[-1][1] == d2, (b,dims)
    print("GF(2) finite rank increments", measured)


def cross_rank():
    b,a,h = 13,5,32
    z = [[0]*(h+1) for _ in range(b*b)]
    t = isqrt(2*h)
    for x,y in product(range(-t,t+1), repeat=2):
        s = x*x+y*y+x*y
        if s > h:
            continue
        lim = isqrt(h-s)
        for w,v in product(range(-lim,lim+1), repeat=2):
            j = s+w*w+v*v
            if j <= h:
                z[(x+a*w)%b*b + (y+a*v)%b][j] += 1
    assert (rational_rank(z),rational_rank([r+[1] for r in z])) == (33,34)
    print("cross Q exact ranks", 33,34)


def hyperplane():
    matrix = ((2,-1,-1,-1), (1,2,-1,1), (1,1,2,-1), (1,-1,1,2))
    u = tuple(x%7 for x in matrix[0])
    v = matrix[1]
    vp = tuple(x%7 for x in v)
    assert dot(v,v)==7 and dot(v,u)%7==0 and sum(vp)%2==0
    probes = [z for z in product(range(5),range(5),range(2),range(2)) if any(z)]
    all_h = [z for z in probes if any(dot(w,z)%5==0 for w in matrix)]
    preserved = [z for z in all_h if dot(v,z)%5==0]
    assert (len(probes),len(all_h),len(preserved)) == (99,58,19)
    pairs = 0
    # w is twice an odd-theta half-integral frequency.
    for w in product(range(-9,10,2), repeat=4):
        if dot(w,vp)%14:
            continue
        t = dot(w,v)//7
        assert dot(w,v)==7*t and t%2
        f = tuple(x-2*t*y for x,y in zip(w,v))
        assert f != w and dot(f,vp)%14 == 0
        assert dot(w,w)==dot(f,f) and dot(f,v)//7==-t
        assert (sum(f)-sum(w))%4 == 2
        assert (dot(f,u)-dot(w,u))%14==0
        assert all((dot(f,z)-dot(w,z))%10==0 for z in preserved)
        pairs += 1
    print("theta reflection", len(preserved), "of", len(all_h),
          "exactly preserved hyperplane, sampled frequencies", pairs)


def pade():
    c = (1,1,0,1)
    rows = gauss_rows(5,2,3)
    for j0 in (0,1):
        assert all(dot(c[j0:],g[:4-j0]) == 1 for g in rows)
    assert all(sum(g[:2])==1 for g in rows)
    # Raw carry sum versus the separately truncated first stage.
    total, cut = CounterPair(), CounterPair()
    for a,b,x,y in product(range(-1,2), repeat=4):
        j, k = a*a+b*b, x*x+y*y
        if j+k <= 3:
            r = (a+2*b+5*(x+2*y))%25
            total.add(r,c[j+k])
            if j <= 1:
                cut.add(r,c[j+k])
    assert cut.val == [1]*25 and total.val[6]==2
    # Real level denominator of a dual vector in the unlifted construction.
    assert 5**4//gcd((1+2**2)*(1+5**2),5**4)==5**3
    print("Pade truncation y=6", cut.val[6], "unrestricted",total.val[6])


class CounterPair:
    def __init__(self):
        self.val = [0]*25

    def add(self,i,x):
        self.val[i] += x


if __name__ == "__main__":
    assert __debug__
    mu_test()
    orbit_check()
    characteristic_two()
    cross_rank()
    hyperplane()
    pade()
    print("PASS")

