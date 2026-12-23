"""Regenerate V15 model plots and functional validation architecture."""
from pathlib import Path
import json
from fractions import Fraction as F
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
root=Path(__file__).resolve().parents[1]
d=json.loads((root/'results/static_spin_exact_v14.json').read_text())
p,q=[list(map(int,d['polynomial_coefficients_ascending'][k])) for k in ('P','Q')]
# Avoid overflow: arbitrary precision Horner with the rational value of each sample.
def f(b):
 x=F(float(b))**2
 def val(a):
  n,d=x.numerator,x.denominator;z=a[-1];dd=d
  for c in a[-2::-1]:z=z*n+c*dd;dd*=d
  return z
 return float(F(val(p),val(q))) # same degree => homogeneous denominators cancel
z=np.r_[np.linspace(0,6,181),np.geomspace(6.01,900,100)]
y=np.array([f(x/2.272) for x in z]);b=2.889811762238319
fig,ax=plt.subplots(figsize=(7,3.4),layout='constrained');ax.plot(z,100*y,label='Singlet preparation');ax.plot(z,100*(1-y)/3,label='Mixed triplet preparation');ax.axvline(b,color='0.4',ls='--',lw=1,label='Triplet optimum (model)');ax.set_xscale('symlog',linthresh=1);ax.set_xlabel('Static field (mT; model scale)');ax.set_ylabel('Singlet reaction fraction (%)');ax.set_title('Preparation reverses the field response');ax.legend(fontsize=8,loc='center right');ax.grid(alpha=.25);fig.savefig(root/'figures/preparation_v15.pdf');plt.close(fig)
# Not a hardware schematic: explicit evidence-gated functional architecture.
fig,ax=plt.subplots(figsize=(9,5.0));ax.set_xlim(0,9);ax.set_ylim(0,5);ax.axis('off');
def box(x,y,w,h,t,fc='#eef3f7'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.06,rounding_size=.10',fc=fc,ec='#45566a',lw=1));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=9)
def arrow(a,b):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=13,color='#45566a',lw=1.1))
ax.text(4.5,4.73,'Preparation-aware validation architecture',ha='center',va='center',fontsize=15,weight='bold');ax.text(4.5,4.43,'Research-only functional drawing; no fabrication or operating release',ha='center',fontsize=9,color='#566575')
box(.2,3.0,2.5,.85,'State preparation\nTime-resolved spin evidence');box(3.25,3.0,2.5,.85,'Matched molecular kinetics\nSOC, TS, contact and loss');box(6.3,3.0,2.5,.85,'Acoustic / transport model\nCalibrated mixture and fields');
box(2.2,1.65,4.6,.82,'Independent validation gate\nBound state, generator and transport mismatch','#f3f5ec');
for x in [1.45,4.5,7.55]:arrow((x,3.0),(4.5,2.50))
box(.55,.34,3.5,.78,'Reject / revise\nIf any physical bound is missing','#f5eeeb');box(4.95,.34,3.5,.78,'Compare admissible controls\nOnly after independent certification','#edf3f5');arrow((4.0,1.65),(2.3,1.15));arrow((5.,1.65),(6.7,1.15));
fig.savefig(root/'figures/validation_architecture_v15.pdf',bbox_inches='tight');plt.close(fig)
