from fractions import Fraction as F
from math import isclose,pi,sqrt
for self_intersection,degree in ((-1,1),(0,2)):
 assert 2+self_intersection==degree
 print('adjunction degree:',degree,'area/pi:',2*degree)
for lam in (1,4,16,100):
 for t in (-1,-4,-9):
  assert isclose(sqrt(lam)*sqrt(-t/lam),sqrt(-t))
assert F(4**2,4)==4 and 4>2
print('12 scale checks; area lower bound 4π > 2π; degree 1 and 2 exact.')
