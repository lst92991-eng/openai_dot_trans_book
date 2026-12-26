from fractions import Fraction as Q
from math import pi, exp, sqrt, atan, log, erf
k=Q(1,5); p=Q(1);m=Q(1,2);n=Q(2,5);f=(p+m)/k;g=f-p-n
rhs=k/(1-k)*g
wrong=p-m/(1-k)-k/(1-k)*n
correct=p+m/(1-k)-k/(1-k)*n
print('Eq4.30 wrong/correct/RHS:',wrong,correct,rhs);assert wrong!=rhs and correct==rhs
# Simpson independent direct integral of each kernel on arbitrary bounded interval.
def simpson(fn,a,b,N=20000):
 h=(b-a)/N
 return h/3*(fn(a)+fn(b)+sum((4 if i%2 else 2)*fn(a+i*h) for i in range(1,N)))
Phi=lambda x:(1+erf(x/sqrt(2)))/2
def gaussian(x,a,b):
 return exp(-x*x)/sqrt(pi)-exp(-x*x/2)/sqrt(2*pi)*(Phi(2*b-x)-Phi(2*a-x))
def cauchy(x,a,b):
 L=log((b*b+1)*((a-x)**2+1)/((a*a+1)*((b-x)**2+1)))
 return 1/(pi*(x*x+1))-(L+x*(atan(b)-atan(a)+atan(b-x)-atan(a-x)))/(pi*pi*x*(x*x+4))
def laplace(x,a,b):return exp(-x)*(3/8+exp(-2*(b-x))/8+(a-x)/4)
a=.3;b=1.2
for name,K,closed in [('Gaussian',lambda x:exp(-x*x)/sqrt(pi),gaussian),('Cauchy',lambda x:1/(pi*(1+x*x)),cauchy),('Laplace',lambda x:exp(-abs(x))/2,laplace)]:
 es=[]
 for x in [.3,.55,.9,1.2]:
  q=simpson(lambda y:K(x-y)*K(y),a,x) + simpson(lambda y:K(x-y)*K(y),x,b)
  es.append(abs(K(x)-q-closed(x,a,b)))
 print(name,'max residual',max(es));assert max(es)<1e-12
