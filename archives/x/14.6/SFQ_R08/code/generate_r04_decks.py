"""Portable generation of the new R04 series and memory sampled SPICE decks.
Equivalent model inputs to Deepnote; exact executed blocks archived in Deepnote.
Generation only, not an ngspice execution.
"""
import pathlib,numpy as np
from scipy.optimize import brentq
root=pathlib.Path(__file__).resolve().parents[1]/'code'
a=2.0678338484619295e-15/(2*np.pi);beta=.5;S=.5
for name,Ic,R in [('series3_r04',1e-4,.5),('series3_opt_r04',98.030e-6,(.003/(3*(3*np.pi/S)))/98.030e-6)]:
 tau=a/(Ic*R);C=beta*a/(Ic*R**2);s=np.linspace(0,S,1001);x=s/S;p=2*np.pi*(3*x*x-2*x*x*x);v=2*np.pi*(6*x-6*x*x)/S;acc=2*np.pi*(6-12*x)/S**2
 i=Ic*(beta*acc+v+np.sin(p));lines=['* Ideal one-source series stack, deterministic PWL; no noise or receiver',f'.param ALPHA={a:.17g} IC={Ic:.17g} RSH={R:.17g} CJ={C:.17g}', '.subckt JJ p n','Bphase 0 phase I=V(p,n)/{ALPHA}','Cphase phase 0 1 IC=0','Bsuper p n I={IC}*sin(V(phase))','Rsh p n {RSH}','Cj p n {CJ} IC=0','.ends JJ','X1 a b JJ','X2 b c JJ','X3 c 0 JJ','Iclock 0 a PWL(']
 lines +=[f'+ {t*tau:.17g} {j:.17g}' for t,j in zip(s,i)];lines +=[f'+ {S*tau+1e-15:.17g} 0 {63.5*tau:.17g} 0 )',f'.tran 0.01p {63.5*tau:.17g} 0 0.01p UIC','.control','set wr_singlescale','set numdgt=17','run',f'wrdata {name}.dat v(a,b) v(b,c) v(c)','quit','.endc','.end'];(root/(name+'.cir')).write_text('\n'.join(lines)+'\n')
Ic=.002;R=.025;L=2*a/Ic;C=beta*a/(Ic*R**2);tau=a/(Ic*R);x=brentq(lambda y:y-2*np.sin(y),1,3);P=240.5
s=np.linspace(0,S,1001);z=s/S;g=3*z*z-2*z*z*z;gp=(6*z-6*z*z)/S;gpp=(6-12*z)/S**2
ph=np.pi-x+2*x*g;v=2*x*gp;acc=2*x*gpp;i=Ic*(beta*acc+v+np.sin(ph)+(ph-np.pi)/2)
lines=['* R04 two half-flux writes, deterministic, no readout',f'.param ALPHA={a:.17g}','Bphase 0 phase I=V(a)/{ALPHA}',f'Cphase phase 0 1 IC={np.pi-x:.17g}',f'Bsuper a 0 I={Ic:.17g}*sin(V(phase))',f'Rsh a 0 {R:.17g}',f'Cj a 0 {C:.17g} IC=0',f'Lmem a 0 {L:.17g} IC={-Ic*x/2:.17g}','Idrive 0 a PWL(']
for k in range(2):
 if k>0:lines.append(f'+ {(k*P-1e-5)*tau:.17g} 0')
 lines.extend(f'+ {(k*P+t)*tau:.17g} {(-1)**k*j:.17g}' for t,j in zip(s,i));lines.append(f'+ {(k*P+S+1e-5)*tau:.17g} 0')
lines +=[f'+ {2*P*tau:.17g} 0 )',f'.tran {tau/50:.17g} {2*P*tau:.17g} 0 {tau/50:.17g} UIC','.control','set wr_singlescale','set numdgt=17','run','wrdata memory2_r04.dat v(phase) v(a)','quit','.endc','.end'];(root/'memory2_r04.cir').write_text('\n'.join(lines)+'\n')
