import cmath, math
# Independent rectangular-interval Fourier transform, not author's Gaussian solver.
# f=1_[0,1], F(omega)=(exp(i omega)-1)/(i omega)
for n in [2,4,8,16,32,64]:
 w=(2*n+1)*math.pi
 F=(cmath.exp(1j*w)-1)/(1j*w)
 print(n,w,abs(F),w*abs(F))
 assert abs(w*abs(F)-2)<1e-12
# A continuous endpoint-zero triangle f=x(1-x) 1_[0,1] has a faster tail.
# Twice integrating by parts gives -(exp(iw)+1)/w^2 + 2*(exp(iw)-1)/(i*w^3) up to phase/sign; at even pi the magnitude is 2/w^2.
for n in [2,4,8,16,32,64]:
 w=2*n*math.pi
 F=-(cmath.exp(1j*w)+1)/w**2 + 2*(cmath.exp(1j*w)-1)/(1j*w**3)
 print('triangle',n,w**2*abs(F))
 assert abs(w**2*abs(F)-2)<1e-12
