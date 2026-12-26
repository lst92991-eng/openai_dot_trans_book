from fractions import Fraction as Q
# Independent exact demonstration of cyclic wrap-around; not source solver or timings.
a=[1,2,3];b=[2,1,4]
linear=[sum(a[i]*b[j] for i in range(len(a)) for j in range(len(b)) if i+j==n) for n in range(len(a)+len(b)-1)]
def circular(N):
 return [sum(a[i]*b[j] for i in range(len(a)) for j in range(len(b)) if (i+j)%N==n) for n in range(N)]
assert circular(3)==[linear[0]+linear[3],linear[1]+linear[4],linear[2]]
assert circular(5)==linear
print('Linear',linear,'circular N=3',circular(3),'zero-padded N=5',circular(5))
for N in [8,16,32,64]:
 e1=Q(1,N);e2=Q(1,N*N)
 print('N',N,'synthetic O(N^-1)',e1,'O(N^-2)',e2,'doubling N error ratios',e1/Q(1,2*N),e2/Q(1,(2*N)**2))
