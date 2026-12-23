import mpmath as mp, json
from pathlib import Path
mp.mp.dps=70
K=14; nd=2*K+1; DEC=30; cscale=10**DEC
records=[]
for gamma in [1,2,4]:
 A=mp.matrix(nd)
 for i in range(nd):
  for j in range(nd):
   q=i-j
   A[i,j]=(i-K)**2*(i==j)+gamma*mp.exp(-mp.mpf(q*q)/2)
 es,vs=mp.eigsy(A)
 c=[(vs[K+j,0]+vs[K-j,0])/(2*vs[K,0]) for j in range(K+1)]
 ci=[int(mp.nint(x*cscale)) for x in c]
 ei=int(mp.nint(es[0]*cscale))
 # reference D and mass using exact effective mass of 1-particle separable 3d case
 S=c[0]**2+2*sum(x*x for x in c[1:])
 def ph(x): return c[0]+2*sum(c[j]*mp.cos(j*x) for j in range(1,K+1))
 B=2*mp.quad(lambda x: 1/ph(x)**2,[0,mp.pi/4,mp.pi/2,mp.pi])
 D=2*mp.pi/(S*B)
 mass=2/(1+D)
 print('g',gamma,'e',mp.nstr(es[0],25),'D',mp.nstr(D,20),'mass',mp.nstr(mass,20))
 records.append(dict(gamma=gamma,K=K,c_int=[str(x) for x in ci],energy_int=str(ei),D_reference=mp.nstr(D,25),mass_reference=mp.nstr(mass,25)))
Path('/mnt/data').mkdir(exist_ok=True)
out=Path(__file__).parent/'trial_coefficients.json'
out.write_text(json.dumps({'description':'Rational trial coefficients: integers divided by 10^30; energy integer divided by 10^30. D and mass reference values are not interval certified.','records':records},indent=2))
