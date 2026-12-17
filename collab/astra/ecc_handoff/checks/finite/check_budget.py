"""Integer and rational arithmetic for sections 3, 4 and 7.

Counts refer only to fixed finite sets, not an algorithm for a group.
All inequalities used as assertions are exact; log2 and sqrt only format output.
"""

from fractions import Fraction as F
from math import gcd, isqrt, log2, sqrt
from count_windows import parameters, schedule, ceiling_log


def front_cost(width, v, appendix):
    scale = 259 if appendix else 2
    G = (1 + 2 * ceiling_log(width, scale))**v
    if appendix:
        a = 259**2 * (G.bit_length() - 1)
        # log(1+eta) < eta and log(2)>1/2 certify (1+eta)^(a-1) < G.
        assert a - 1 < 259**2 * (G.bit_length() - 1)
        assert 2**24 <= 8 * 32 * 259**2
        lam = 24
    else:
        a = 0
        while 9**a < 8**a * G:
            a += 1
        assert 9**(a-1) < 8**(a-1) * G <= F(9**a, 8)
        lam = 9
    q = 3*a // 4
    p = lam * q + 1
    assert 32 * 8**4 > 19**4
    b = 4*p // 5 + 1
    assert 5*(b-1) <= 4*p < 5*b
    A = 4*(b-1)
    z2 = A**6 if appendix else (2*A)**3
    direct = isqrt(z2) // 5
    assert (5*direct)**2 <= z2 < (5*(direct+1))**2
    cost = G * 2**v * (a-q) * b * direct
    return (G, a, q, p, b, A, cost)


def check_rows():
    first, main, rem = parameters()
    print("log2 unit = records. Floating logs are for display only.")
    for label, width, v, appendix, expected_a, decimal in (
        ("v1", first, 15, False, 453, 1290839),
        ("main", main, 16, False, 625, 1608391),
        ("main12", main, 12, False, 469, 1288730),
        ("app", rem, 16, True, 3689455, 1974958),
    ):
        profile = schedule([width]*v, appendix=appendix)
        pmin = profile["Pmin"]
        J = 8*(profile["P"]+20*v+32)**2
        V = (pmin if appendix else 2*J*pmin)**v
        m = profile["m"]
        assert V**3 > (5*2**128)**m
        G, a, q, p, b, A, cost = front_cost(width, v, appendix)
        assert a == expected_a
        assert cost > 2**128
        # The four quoted fractional digits are rigorous lower endpoints.
        assert 2**decimal < cost**10000 < 2**(decimal+1)
        print(label, "v, m, G, a, q, p, b, A", v,m,G,a,q,p,b,A)
        print("  §4.2 log2", round(3*log2(V)/m-log2(5), 8))
        print("  §4.3 log2", round(log2(cost), 8))
        print("  §4.3 exact count lower bound", cost)


def check_constants():
    assert sum(gcd(x,210)==1 for x in range(210)) == 48
    # (35/16)(G+1)-225 > 2G from the elementary prime count.
    assert 35*(5**6+1)-16*225 > 32*5**6
    assert 1564608577**2 < 96*255*10**14
    print("§3 log2 record thresholds", *(sqrt(c*255) for c in [96,192,384]))
    assert 2*(64+52+14) >= 260 and 4*(48+36+10+2) >= 384
    u = 2**126
    assert F(4,3)-F(1,16)-F(1,96)==F(121,96)
    def area(x):
        return F(4,3)-x+x*x*(2-x)/2
    a=area(F(1,96)+F(1,16))
    assert a==F(2239337,1769472)
    z=F(1,64)+F(1,100)
    b=area(z)-F(1,100)*(2-z)**2/8
    assert b==F(6406883893,4915200000)
    assert (a-F(12655,10000))*u>8 and (b-F(13034,10000))*u>8
    assert u+4 <= F(u,96)*(126-7-1)
    assert 252*F(u,200)+4 <= F(u,64)*(126-6-1)
    assert F(3,4)*(1-F(2,u-2)) > F(7,10)
    print("§7 control only and batched", a,b)
    for m in range(1,20):
        for c in range(m+1):
            for w in (F(1,5), F(1), F(11,2), F(8), F(27)):
                left=c*m-c*(c+1)//2+sum(min(i,w) for i in range(m-c))
                assert left==sum(min(i,w+c) for i in range(m))


if __name__=="__main__":
    check_constants()
    check_rows()
    print("Budget checks passed.")

