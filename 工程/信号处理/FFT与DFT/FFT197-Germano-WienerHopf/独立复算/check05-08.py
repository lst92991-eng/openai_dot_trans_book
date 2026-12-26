import math, cmath
x=[-1.5,-.5,.5,1.5]; dx=1; N=len(x); m=range(-N//2,N//2); xi=[2*math.pi*j/(N*dx) for j in m]; f=[2,-1,3,4]
F=lambda v:[dx*sum(a*cmath.exp(1j*t*s) for a,s in zip(v,x)) for t in xi]
inv=lambda v:[sum(a*cmath.exp(-1j*t*s) for a,t in zip(v,xi))/(N*dx) for s in x]
sgn=lambda s: (s>0)-(s<0)
op=lambda v:F([sgn(s)*a for a,s in zip(inv(v),x)])
A=F(f); B=op(A); plus=F([a if s>0 else 0 for a,s in zip(f,x)]);minus=F([a if s<0 else 0 for a,s in zip(f,x)])
err=lambda a,b:max(abs(i-j) for i,j in zip(a,b))
print('involution residual',err(op(B),A))
print('Plemelj plus/minus residuals',err([(a+b)/2 for a,b in zip(A,B)],plus),err([(a-b)/2 for a,b in zip(A,B)],minus))
assert err(op(B),A)<1e-12
assert err([(a+b)/2 for a,b in zip(A,B)],plus)<1e-12
assert err([(a-b)/2 for a,b in zip(A,B)],minus)<1e-12
e=.25
def planck(t):
 a,b,c,d=-1,e-1,1-e,1
 if t<=a or t>=d:return 0
 if b<=t<=c:return 1
 u,v=(a,b) if t<b else (c,d)
 k=v-u if t<b else u-v
 return 1/(math.exp(k/(t-u)+k/(t-v))+1)
print('Planck window at -1,-.875,0,.875,1',*[planck(t) for t in [-1,-.875,0,.875,1]])
assert [planck(t) for t in [-1,-.875,0,.875,1]]==[0,.5,1,.5,0]
print('Exponential endpoint p=8 theta=40',math.exp(-40))
