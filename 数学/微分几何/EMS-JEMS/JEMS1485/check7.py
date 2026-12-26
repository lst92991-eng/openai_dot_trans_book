import math
from scipy.optimize import brentq
from scipy.integrate import quad
g=lambda t:2*math.exp(t)*(1-t)-(2-t)
lam=brentq(g,.2,.99)
print('positive root',format(lam,'.15f'))
def integrate(t):
 a=2*t
 f1=quad(lambda y:math.exp(-t*y)*math.exp(-a*max(-1,-1-y))*(max(-1,-1-y)/a+1/a**2),-1,1,points=[0])[0]
 f2=quad(lambda y:y*math.exp(-t*y)*math.exp(-a*max(-1,-1-y))/a,-1,1,points=[0])[0]
 return f1,f2
for t in [.25,.5,lam,1,2]:
 f1,f2=integrate(t)
 closed=math.exp(t)*g(t)/(2*t**3)
 print(t,f1,f2,closed)
 assert abs(f2)<1e-10
 assert math.isclose(f1,closed,abs_tol=1e-9)
 # First displayed equality on p487 inserts a minus before both integrals.
 neg=-quad(lambda x:quad(lambda y:x*math.exp(-t*(2*x+y)),-(x+1),1)[0],-1,0)[0]-quad(lambda x:quad(lambda y:x*math.exp(-t*(2*x+y)),-1,1)[0],0,math.inf)[0]
 assert math.isclose(neg,-f1,abs_tol=1e-8)
print('Direct domain integration and final root equation agree; printed two leading minus signs reverse F1 at noncritical t.')
# Nonzero root transcendental: λ algebraic nonzero, λ≠1, then expλ=(2−λ)/(2(1−λ)) algebraic contradict Lindemann.
assert .63<lam<.65
