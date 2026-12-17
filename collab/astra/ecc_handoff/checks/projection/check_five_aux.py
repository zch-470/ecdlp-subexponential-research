"""Exact transfer to a lower bound on the random family and the five-slot estimate."""
from fractions import Fraction as F

N=2**252
u=2**126

# q > 2**125 and u >= 2**126 on the entire range.
b0=F(27,20)
step=F('0.000015')
b1=b0+step
peak=F(19,10)
sqrt2=F('1.414214')
assert sqrt2**2>2
assert F('1.644')**2>2*b0
assert F('1.057524196')**2 < F(40,27)*F(16603882427591,19110297600000)**2
spec=2*sqrt2*10**6*F('3e-13')
shift=F('9.1e-7')
other=F('1.5e-17')+F(100,u)+F(10,N)
assert spec+shift+other<F('1.8e-6')
rho=(4+4*125*F('.7'))/2**62
assert (8*rho+F(8+12+4,u))<F('1e-12')
assert F('.59')*(3-8*rho)-F(20,u)>sqrt2
low=F('1.057524196')-F('1.644')*(step/b0**2+(1+1/b0)*3*step/b0)-3*F('1.8e-6')-F('1e-12')
assert low>F('1.0574')
assert peak-b1+(peak-1)>1 and peak<2
assert (b1-F('.9'))**2/(8*b0)+F('1.8e-6')<F('.019')
room=F('2.862')-8*rho-F(8,u)
assert room>0 and 4*(1+b1)**2*F(10,27)<room**2
for z in range(1,5):
    assert (4-z)+(z-1)==3
assert F(6,5)*18+F(216,5)<65 and F(7,6)*18+F(72,6)==33
lower=F(6,5)*F('1.0574')-F('2.862')*F('.019')/30-(65+F(18,5))/u
assert lower>F('1.267')
print('finite lower on truncated average, five-slot average >',float(low),float(lower))
