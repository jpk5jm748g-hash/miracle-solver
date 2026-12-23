import numpy as np
from scipy.constants import e,hbar,epsilon_0,pi,electron_mass
E=e**2/(4*pi*epsilon_0*1e-6); om=hbar/(electron_mass*(20e-6)**2)
C={1:3.370920902348834e-8,3:1.296944409490562e-9,5:1.6381627036115266e-11,7:1.2426780602212222e-13,9:6.930841854353515e-16,11:3.1548174771246857e-18}
Hc={2:0.00250312926943958,4:-6.276116462152129e-6,6:5.254130942118258e-9}
for N in [4,6,8,10]:
 ns=np.arange(-N//2,N//2); D=np.diag(ns*(ns+1)/2).astype(complex)
 K=np.zeros((N,N),complex); Cc=np.zeros((N,N),complex)
 for i,m in enumerate(ns):
  for j,n in enumerate(ns):
   d=int(m-n)
   if d:K[i,j]=E/(hbar*om)*C.get(abs(d),0.)/2
   if abs(d) in Hc: Cc[i,j]=1j*np.sign(d)*Hc[abs(d)]/Hc[2] # sign convention i sine
 for gens in [[1j*(D+K),1j*Cc],[1j*D,1j*K,1j*Cc]]:
  basis=[]; queue=[]
  def add(A):
   v=A.astype(complex)
   for b in basis: v-=np.real(np.vdot(b,v))*b
   nm=np.linalg.norm(v)
   if nm>1e-8:
    v/=nm; basis.append(v.copy());queue.append(v.copy())
  for g in gens:add(g)
  pos=0
  while pos<len(queue) and len(basis)<N*N:
   q=queue[pos];pos+=1
   for g in gens:add(q@g-g@q)
   if len(basis)>N*N:break
  print('N',N,'seed',len(gens),'rank',len(basis),'target',N*N,flush=True)
