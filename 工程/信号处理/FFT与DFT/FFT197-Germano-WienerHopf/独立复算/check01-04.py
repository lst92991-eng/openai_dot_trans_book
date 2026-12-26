import cmath, math
N=4; dx=.5; dxi=2*math.pi/(N*dx); f=[1,2,0,-1]
F=[dx*sum(f[n]*cmath.exp(2j*math.pi*m*n/N) for n in range(N)) for m in range(N)]
inv=[dxi/(2*math.pi)*sum(F[m]*cmath.exp(-2j*math.pi*m*n/N) for m in range(N)) for n in range(N)]
print('F:',F)
print('Inverse:',inv)
res=max(abs(a-b) for a,b in zip(f,inv))
a=dx*sum(abs(x)**2 for x in f);b=dxi/(2*math.pi)*sum(abs(x)**2 for x in F)
print('Inverse residual:',res,'Parseval weighted:',a,b)
assert res<1e-12 and abs(a-b)<1e-12
print('Causal exp(-x) at xi=-2:',1/(1+2j),'positive-frequency projection there: 0')
