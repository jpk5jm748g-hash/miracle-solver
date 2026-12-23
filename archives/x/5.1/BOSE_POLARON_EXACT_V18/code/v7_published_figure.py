"""Manual approximate readings of published PRL Fig.5 (p.7), not raw data.
Pixel coordinates from the 1088x1408 web-rendered page. Only selected, visually
separated markers; no claim to recover all points or original measurement errors.
"""
import csv,json,math
from pathlib import Path
import numpy as np
from fractions import Fraction as F
from scipy.integrate import quad
from scipy.special import erfcx,exp1
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; out=root/'verification/v7'
# visually read the marked centers in the published image, rounded to whole pixels.
markers=[('near Tc',666,1089),('near Tc',696,1077),('near Tc',723,1065),('near Tc',741,1059),('near Tc',758,1049),('near Tc',781,1030),('near Tc',792,1026),('near Tc',811,1011),('near Tc',836,996),('near Tc',859,983),('near 4Tc',687,1082),('near 4Tc',691,1071),('near 4Tc',713,1071),('near 4Tc',731,1067),('near 4Tc',746,1059),('near 4Tc',751,1052),('near 4Tc',784,1033),('near 4Tc',803,1017),('near 4Tc',807,1020),('near 4Tc',832,1009),('near 4Tc',869,996)]
x0,y0=770,1040; sx,sy=137,83
rows=[]; sumxylo=sumxyhi=sumx2lo=sumx2hi=0
for label,px,py in markers:
    x,y=px-x0,y0-py
    rows.append((label,px,py,x/sx,y/sy))
    vals=[a*b for a in (x-4,x+4) for b in (y-4,y+4)]
    sumxylo+=min(vals);sumxyhi+=max(vals)
    sumx2lo+=0 if abs(x)<=4 else (abs(x)-4)**2;sumx2hi+=(abs(x)+4)**2
assert sumxylo>0
lo=F(135,84)*F(sumxylo,sumx2hi);hi=F(139,81)*F(sumxyhi,sumx2lo)
a=np.array([[r[3],r[4]] for r in rows]);slope=float(a[:,0]@a[:,1]/(a[:,0]@a[:,0]))
with (out/'FIG5_MANUAL_READINGS.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['bath','approx_px','approx_py','gn_over_h_kHz','Ep_over_h_kHz']);w.writerows(rows)
# Re-evaluate the classical 2-body functions and compare with independent quadrature.
c=1/(2*math.pi); norm=4*c**1.5/math.sqrt(math.pi)
checks=[]
for v in [-10,-4,-1,0,1,4,10]:
    if v==0: er=0.;width=math.sqrt(2)/math.pi
    else:
        z=c*v*v
        er=v/math.pi*(1-abs(v)/math.sqrt(2)*erfcx(math.sqrt(z)))
        width=math.sqrt(2)/math.pi*(1-z*math.exp(z)*exp1(z))
    quad_e=quad(lambda q:norm*q*q*math.exp(-c*q*q)*v/(v*v+q*q),0,np.inf,epsabs=1e-12)[0]
    quad_w=quad(lambda q:norm*q**3*math.exp(-c*q*q)/(v*v+q*q),0,np.inf,epsabs=1e-12)[0]
    assert max(abs(quad_e-er),abs(quad_w-width))<1e-10
    checks.append(dict(v=v,energy=er,width=width,quad_energy=quad_e,quad_width=quad_w))
result=dict(source='Etrych et al., PRL 137 193405 (2026), Fig. 5 p.7, Appendix D',source_doi='10.1103/g8gh-vsyq',raw_data=False,manual_count=len(rows),zero_intercept_slope=slope,assumed_pixel_enclosure=[float(lo),float(hi)],exact_fraction_endpoints=[str(lo),str(hi)],pixel_model='centers and origins together +/-4 pixels; scales x=135..139, y=81..84 pixels/kHz; sensitivity only, not experimental error',published_fit='1.1(4)',classical_formula_checks=checks)
(out/'PUBLISHED_FIGURE_REANALYSIS.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
fig,ax=plt.subplots(figsize=(5.6,3.5))
for label in ('near Tc','near 4Tc'):
    pts=np.array([[r[3],r[4]] for r in rows if r[0]==label]);ax.scatter(pts[:,0],pts[:,1],label=label,marker='D' if label=='near Tc' else 's',facecolors='none',edgecolors='tab:orange' if label=='near Tc' else 'tab:green')
xx=np.linspace(-.8,.8,200);ax.plot(xx,slope*xx,'k-',label=f'Manual subset slope {slope:.2f}');ax.plot(xx,xx,'k:',label='Unit slope');ax.axhline(0,color='.8',lw=.7);ax.axvline(0,color='.8',lw=.7);ax.set(xlabel=r'$gn/h$ (kHz)',ylabel=r'$E_p/h$ (kHz)',title='Approximate readings of published Fig. 5');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(root/'figures/v7_published_fig5.pdf');plt.close(fig)
mc=json.loads((out/'CONTINUUM_EXCHANGE_MC.json').read_text()); ns=[r['N'] for r in mc]; ys=[r['free_energy_estimate'] for r in mc]; intervals=np.array([r['free_energy_interval'] for r in mc]);fig,ax=plt.subplots(figsize=(5.6,3.2));ax.errorbar(ns,ys,yerr=[np.array(ys)-intervals[:,0],intervals[:,1]-np.array(ys)],fmt='o',capsize=4,label='99% simultaneous interval');ax.axhline(3.6,ls='--',color='.4',label=r'Variational upper bound $g\rho$');ax.set(xticks=ns,xlabel='Bath bosons at fixed density',ylabel=r'$\Delta F_\beta$',title='Interacting continuum bosonic paths');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(root/'figures/v7_continuum_mc.pdf');plt.close(fig)
