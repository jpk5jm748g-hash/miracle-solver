"""All roots for specified piecewise-linear frozen electrothermal model.
Temperature interpolation and homogeneous package are declared surrogate assumptions."""
import json,itertools
import numpy as np
from scipy.constants import e,h
from r3 import D,CFG,steady
from r3_thermal import guide

def op(v,N,alpha):
    cfg=CFG['THz'];L=sum(cfg['th']);ns=cfg['ns'];A=100e-6*3e-3;vp=cfg['field']*L;pair=v['chosen'];g=pair['gap_eV'];ai=guide(100e-6,g*e/h)['alpha_cm'];G=N*L/10000;Cg=G*pair['sigma']*ns/(L*1e-9)/100;a,b=pair['a'],pair['b'];edges=np.array(v['edge_table']);p,j,*_=steady(edges,v['nstates']);d=p[a]-p[b];s=0.
    if Cg*d>ai+alpha:
        p1,*_=steady(edges,v['nstates'],(a,b,1.));kappa=d/(p1[a]-p1[b])-1;s=(Cg*d/(ai+alpha)-1)/kappa
    p,j,heat,ent,res,out,Q=steady(edges,v['nstates'],(a,b,s));I=e*ns*A*1e12*j;Pin=I*(N*vp+.5+.15*I);P=N*e*ns*A*1e12*g*s*(p[a]-p[b])*alpha/(ai+alpha);assert abs(vp*j-heat-g*s*(p[a]-p[b]))<1e-10
    return dict(T=v['T_K'],N=N,alpha=alpha,I=I,J=I/A/1e7,Pin=Pin,P=P,heat=Pin-P,s=s,WPE=P/Pin)
if __name__=='__main__':
    cases=json.loads((D/'r3_opt_cases.json').read_text());heat=json.loads((D/'r3_thermal.json').read_text())['thermal'][-1];lo,hi=heat['R_lower_float'],heat['R_upper_float'];sink=77.;rows=[]
    for N,a in itertools.product([100,200,300,369],[1,5,10,15,20]):
        ops=[op(v,N,a) for v in cases];Ts=np.array([x['T'] for x in ops]);Hs=np.array([x['heat'] for x in ops]);fmax=Ts-sink-lo*Hs;fmin=Ts-sink-hi*Hs;no_root=bool(np.all(fmax<0) or np.all(fmin>0));roots=[]
        for R in [lo,hi]:
            f=Ts-sink-R*Hs
            for i in range(len(Ts)-1):
                if f[i]*f[i+1]<=0 and f[i]!=f[i+1]:
                    T=Ts[i]-f[i]*(Ts[i+1]-Ts[i])/(f[i+1]-f[i]);slope=(f[i+1]-f[i])/(Ts[i+1]-Ts[i]);roots.append(dict(R=R,T=T,slope=slope))
        rows.append(dict(N=N,alpha=a,ops=ops,all_R_no_root=no_root,maximum_residual_K=float(max(fmax)),endpoint_roots=roots))
    (D/'r3_coupled.json').write_text(json.dumps({'sink_K':sink,'R_interval_float':[lo,hi],'rows':rows,'no_root_count':sum(x['all_R_no_root'] for x in rows)},indent=2));print('no roots',sum(x['all_R_no_root'] for x in rows),'of',len(rows),'max residual',max(x['maximum_residual_K'] for x in rows),flush=True)
