from fractions import Fraction as Q
import math, cmath
# Exact Fourier transform of exp(-|x|)(cos(2x)-1/5) under article sign convention.
def K(t):
 return 1/(1+(t-2)**2)+1/(1+(t+2)**2)-Q(2,5)/(1+t*t)
lam=K(Q(2)); integral=K(Q(0))
assert integral==0 and integral<lam and lam-K(Q(2))==0
print('Counterexample to unqualified p11 condition: integral=',integral,'lambda=',lam,'lhat(2)=',lam-K(Q(2)))
# Discrete Hilbert sinc kernel at integer lag, embedded circulant; independently compare direct vs DFT.
h=.4; f=[1,-2,3,5,-1]; n=len(f); L=2*n
def k(j):
 return 0 if j==0 else (1-(-1)**j)/(math.pi*j)
c=[0.]*L
for j in range(-(n-1),n): c[j%L]=k(j)
direct=[sum(k(i-j)*f[j] for j in range(n)) for i in range(n)]
D=lambda a:[sum(x*cmath.exp(-2j*math.pi*m*j/L) for j,x in enumerate(a)) for m in range(L)]
z=D(c);w=D(f+[0]*(L-n))
out=[sum(z[m]*w[m]*cmath.exp(2j*math.pi*i*m/L) for m in range(L))/L for i in range(n)]
res=max(abs(a-b) for a,b in zip(direct,out))
print('Sinc Hilbert Toeplitz / cyclic DFT residual=',res,'direct=',direct)
assert res<1e-12
