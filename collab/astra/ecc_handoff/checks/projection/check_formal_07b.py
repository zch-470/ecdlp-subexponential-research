"""Rational endpoint and percentage checks for the formal double-lift theorem."""
from fractions import Fraction as F
U = 2**126
single = F(16677610427591,19110297600000)
joint = F(16603882427591,19110297600000)
assert single - joint == F(5,1296)
coef2 = F(40,27)*joint**2
assert F(1057524196071,10**12)**2 < coef2 < F(1057524196072,10**12)**2
factor = F(1000006,10**6)
overhead = 3*F(18,10**7)+F(1,10**12)+F(150,U)
assert (F(1057535942,10**9)-overhead)**2 > factor**2*coef2
assert F(314159,10**5) > 2*F(125331,10**5)**2
assert F(8438,10**4)*(F(125331,10**5)-F(1,3*U)) > F(105754,10**5)
print("All formal double-lift numerical checks passed.")
