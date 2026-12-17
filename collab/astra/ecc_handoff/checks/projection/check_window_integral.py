"""Exact calculus endpoints for the two-representative integral bound (P16)."""
from fractions import Fraction as F

def slope(b):
    return (b-2)*(5*b**3-20*b**2+14*b+6)+F(3,2)

def area_squared(b):
    p=b**4/2-5*b**3+27*b*b+11*b+2-F(1,4)
    return p*p/b**3

start=F(5,4)
end=F(63,50)
assert slope(start)==F(-3,256)
assert slope(end)==F(126861,1250000)
assert -slope(start)*(end-start)/4==F(3,102400)
assert area_squared(start)==F(633075921,512000)
assert 36**2>area_squared(start)>F('1236.47')
assert F('1236.47')-72*F(3,102400)>1152*F('1.036')**2
assert F(8748,7)>(F('35.2')+F(1,8))**2
assert F('35.2')**2>1152*F('1.036')**2
print("P16 derivative and positive margin verified")
