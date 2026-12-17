"""Exact disk obstruction checks for Neon #047, Python 3.10+."""
from collections import Counter
from math import isqrt


def disk(b, a, s):
    z = Counter()
    for x in range(-isqrt(s), isqrt(s)+1):
        h = isqrt(s-x*x)
        for y in range(-h, h+1):
            z[(x+a*y) % b] += 1
    return z


def longest(s, b, step):
    m = 0
    for x in s:
        if (x-step) % b in s:
            continue
        k = 0
        while (x+k*step) % b in s:
            k += 1
            assert k <= b
        m = max(m, k)
    return m


def main():
    assert longest(disk(17,4,4),17,1) == 11
    for r in (4,5):
        h = 4*r*r
        s = disk(257,16,r*r)
        full = disk(257,16,h)
        assert len(s) == (49 if r == 4 else 81)
        assert longest(s,257,1) == 2*r+1
        assert r+16 not in s and full[r+16] == 1
        assert full[2*r] == (1 if r == 4 else 2)
        assert (4*h <= 257) == (r == 4)
        print("B=257, R",r,"H",h,"size",len(s),"leak counts",full[2*r],full[r+16])
    tested = 0
    for b,a in ((65,8),(97,22),(169,70),(257,16),(325,18),(1025,32)):
        assert (1+a*a)%b==0
        for r in range(1,isqrt(b)//4+1):
            assert 16*r*r < b
            s = disk(b,a,r*r)
            for step in range(1,b):
                assert longest(s,b,step) <= 2*r+1
                # Include nonunits that could otherwise produce a complete cycle.
                assert all(any((z+k*step)%b not in s for k in range(2*r+2)) for z in s)
                tested += 1
    print("all steps", tested, "PASS")


if __name__ == "__main__":
    assert __debug__
    main()

