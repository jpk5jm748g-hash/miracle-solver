"""Analytic optimum of first-order TE10 metal-loss/extraction gate, not full vector solver."""
import json,math,itertools
from scipy.constants import c,e,h,mu_0
from r3 import D
n=3.6;f=.016875*e/h;fmax=.023*e/h;gap=1.05;lp=27.09e-9;L=.25e-3
wmax=c/(n*gap*fmax);tmax=c/(2*n*gap*fmax);Nmax=math.floor(tmax/lp);wmin=gap*c/(2*n*f)
def row(w,N,sigma,eta):
 t=N*lp;om=2*math.pi*f;k=n*om/c;beta=math.sqrt(k*k-(math.pi/w)**2);Rs=math.sqrt(math.pi*f*mu_0/sigma)
 tb=2*Rs*k/(om*mu_0*t)/100;side=4*Rs*math.pi**2/(om*mu_0*k*w**3)/100;mi=tb+side;modal=mi*k/beta;ao=eta/(1-eta)*modal;gm=mi/(1-eta)
 return dict(width_um=w*1e6,N=N,t_um=t*1e6,sigma=sigma,eta_ext=eta,material_tb_cm=tb,material_side_cm=side,material_metal_cm=mi,material_threshold_cm=gm,modal_out_cm=ao,mirror_R=math.exp(-ao*100*L),cutoff_TE20_THz=c/(n*w)/1e12,cutoff_TE01_THz=c/(2*n*t)/1e12,cutoff_TE10_THz=c/(2*n*w)/1e12)
if __name__=='__main__':
 result=dict(f_THz=f/1e12,band_upper_THz=fmax/1e12,margin=gap,wmin_um=wmin*1e6,wmax_um=wmax*1e6,Nmax=Nmax,tmax_um=tmax*1e6,rows=[dict(design=name,**row(w,N,sigma,eta)) for (name,w,N),sigma,eta in itertools.product([('R5',14e-6,180),('optimum',wmax,Nmax),('rounded',math.floor(wmax*1e7)/1e7,Nmax)],[1e7,2e7,4.1e7],[.2,.4,.6])]);(D/'r9_loss.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2));print([r for r in result['rows'] if r['eta_ext']==.2 and r['design']!='rounded'])
