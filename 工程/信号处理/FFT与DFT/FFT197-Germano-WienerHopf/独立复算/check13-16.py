from fractions import Fraction as Q
import cmath
def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def scale(c,A):return [[c*x for x in row] for row in A]
def err(A,B):return max(abs(a-b) for row1,row2 in zip(A,B) for a,b in zip(row1,row2))
for l in [2,1.2+.4j,-.5+1j]:
 for theta in [0,.63,1.5]:
  z=cmath.exp(1j*theta); L1=[[l,z],[0,1]];L2=[[0,1],[l,1/z]]
  a=scale(1/l,[[-1/z,1],[l,0]]);b=scale(1/l,[[1,-z],[0,l]])
  L=mm(a,L1);R=mm(b,L2)
  assert err(L,[[-1/z,0],[l,z]])<1e-14
  assert err(R,[[-z,0],[l,1/z]])<1e-14
  assert err(mm(L,R),[[1,0],[0,1]])<1e-14
print('Eqs 4.17 and 4.20 verified: 9 complex cases, both product identities and inverse')
# Pure scalar degenerate kernel independent counterexample to Eq 4.25 as printed, with lambda not 1.
lam=Q(1,2); f0=Q(2); g0=lam*f0; kminus=kplus=Q(0)
shift=(1-lam)/2
# f0 supported inside [a,b], so phi1+ = shift*f0 and phi2- = shift*f0.
phi1plus=shift*f0;phi1minus=Q(0);phi2plus=Q(0);phi2minus=shift*f0
assert f0-phi1plus-phi2minus==g0
lhs=(phi1plus+phi1minus,phi2plus+phi2minus);rhs=(kminus*g0,kplus*g0)
assert lhs!=rhs
print('Eq4.24 holds:',f0-phi1plus-phi2minus,'= g0:',g0)
print('Eq4.25 as printed at xi=0, k=0, lambda=1/2:',lhs,'!=',rhs)
