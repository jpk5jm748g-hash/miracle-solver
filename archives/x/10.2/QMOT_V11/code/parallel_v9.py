"""Multiport alternative. Draw functional diagram before optimizing. Exact rational continuum certificate for two symmetric cold modes."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np, math,json
from scipy.optimize import differential_evolution
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(8,3.0));ax.set(xlim=(0,8),ylim=(0,3));ax.axis('off')
for x,y,s,c in [(1.8,1.5,'Hot MW $a$','#f1d2c8'),(4.5,2.28,'Cold $b$, $+d$','#d5e9df'),(4.5,.72,'Cold $b$, $-d$','#d5e9df')]:
 ax.add_patch(FancyBboxPatch((x-.72,y-.25),1.44,.5,boxstyle='round,pad=.04',fc=c,ec='#254154'));ax.text(x,y,s,ha='center',va='center')
for y in [.72,2.28]:
 ax.annotate('',(3.74,y),(2.55,1.5),arrowprops={'arrowstyle':'<->'});ax.text(3.1,(y+1.5)/2+.12,'$J/\\sqrt{2}$',fontsize=9,ha='center');ax.annotate('',(6.0,y),(5.25,y),arrowprops={'arrowstyle':'->'});ax.text(6.1,y,'Optical port',va='center')
ax.annotate('',(1.04,1.5),(.1,1.5),arrowprops={'arrowstyle':'->'});ax.text(.1,1.77,'MW in');ax.text(4,2.9,'Two cold ports; collected bright mode requires coherent output decoding',ha='center',weight='bold',fontsize=10);fig.tight_layout();fig.savefig(root/'figures/parallel_v9.pdf',bbox_inches='tight');fig.savefig(root/'figures/parallel_v9.svg',bbox_inches='tight');plt.close(fig)
# import exact polynomial helpers without running previous experiments
ROOT=root
exec((root/'code/verify_v8.py').read_text().split('rows=[cert(')[0])
old=json.loads((root/'data/results_v8.json').read_text()); f=np.linspace(-5,5,601);i=.1;J=20.;results=[]
# two cold poles symmetric, weights equal (J^2/2 each). Total conversion is sum of two optical port probabilities.
for r in old['band'][:3]:
 a=r['a'];nu=r['noise_budget']
 def eta(b,d):
  Y=J**2/2*(1/(b+1j*(d-f))+1/(b+1j*(-d-f)))
  return 4*(a-i)*(b-i)*J**2/2*(1/(b*b+(f-d)**2)+1/(b*b+(f+d)**2))/abs(a-1j*f+Y)**2
 sol=differential_evolution(lambda x:-min(eta(*x)),[(.1001,30),(0,20)],seed=900,maxiter=200,tol=1e-10,polish=True)
 b,d=[F(f'{x:.7f}') for x in sol.x];a=F(str(a));ii=F('.1');j=F(20);w=F(5)
 # determinant D(z)=(a+z)((b+z)^2+d^2)+J^2(b+z). numerator A(s)=4(a-i)(b-i)J^2(b^2+s+d^2).
 D=add(mul([a,1],[b*b+d*d,2*b,1]),[j*j*b,j*j]);P=mul(D,[v*(-1)**k for k,v in enumerate(D)]);p=[v*(-1)**k for k,v in enumerate(P[::2])];A=[4*(a-ii)*(b-ii)*j*j*(b*b+d*d),4*(a-ii)*(b-ii)*j*j]
 # rigorous bound via rational lower A/P at each sample and linear numerator, interpolation error in denominator.
 K=4096;h=w*w/K; M2=sum(abs(p[k])*k*(k-1)*(w*w)**(k-2) for k in range(2,len(p)));rem=M2*h*h/8
 lower=min(val(A,h*k)/(val(p,h*k)+rem) for k in range(K+1));upper=min(val(A,h*k)/val(p,h*k) for k in range(K+1));noise=ii*nhi/(a-ii);assert noise<=F(str(nu));results.append(dict(noise_budget=nu,a=float(a),b=float(b),d=float(d),eta_lower=float(lower),eta_upper=float(upper),eta_lower_rational=str(lower),eta_upper_rational=str(upper),noise_upper=float(noise),V8_eta_lower=r['eta_lower'],scope='two independent optical output ports, total collection; not one-port design'))
 print(results[-1])
(root/'data/parallel_v9.json').write_text(json.dumps(results,indent=2)+'\n')
