"""Fixed p=13 direction incidence and rational checks. No variable input."""
from fractions import Fraction as F
from math import comb, isqrt

# The six unordered pairs from exponents 0, 1, 2, 3.
directions = [1, 2, 3, 3, 4, 5]
coeff = [1]
for exponent in directions:
    constant = -pow(2, (-2 * exponent) % 12, 13)
    tmp = [0] * (len(coeff) + 2)
    for i, c in enumerate(coeff):
        tmp[i] = (tmp[i] + constant*c) % 13
        tmp[i+2] = (tmp[i+2] + c) % 13
    coeff = tmp
assert coeff == [1,0,2,0,2,0,2,0,2,0,2,0,1]
folded = [(coeff[0]+coeff[12]) % 13] + coeff[1:12]
assert all(folded[(6+i-j) % 12] == 2 * ((i-j) % 2 == 0)
           for i in range(4) for j in range(4))

def B(t):
    return sum(max(F(0),t-F(comb(m,2),6)) for m in range(8))

assert B(F(7,6))+B(F(5,6))-B(1) == F(7,2)
assert sum(F(v,6) for v in [6,6,5,3,1]) == F(7,2)

def lower_root(t):
    scale = 10**15
    return F(isqrt(t.numerator*scale**2 // t.denominator),scale)

for gap, target in [(653,F(12536,10000)),(401,F(10577,10000)),(101,F(95002,100000))]:
    d=F(gap,1000)
    lower=F(2,3)*lower_root(F(2))*(
        (1+d)*lower_root(1+d)+(1-d)*lower_root(1-d)-1
    )
    assert lower>target
    print("gap", d, "certified coefficient >", float(target))
assert F(12536,10000)**2 > F(355,226)
print('All checks passed.')
