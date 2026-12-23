#!/usr/bin/env python3
"""Twelve separately synthesized cells. Exact rational continuous-band rate bounds.
The tolerance set is a proposed engineering requirement, not manufacturing data.
"""
from fractions import Fraction as F
from scipy.optimize import brentq
import numpy as np, json, csv
from pathlib import Path
P=Path(__file__).resolve().parent
piL=F('3.14159265358979323846264338327950288');piH=piL+F(1,10**35)
# piL < pi < piH (e.g. Machin identity and alternating arctangent series).
# Prove enclosure using 40 terms at 1/5 and 20 at 1/239.
def atn(x,n):
    s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0)); nxt=(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,s+nxt),max(s,s+nxt)
a,b=atn(F(1,5),40);c,d=atn(F(1,239),20);assert piL<16*a-4*d<16*b-4*c<piH
q=lambda x:F(str(x)); w=lambda f:2*np.pi*f
fq=5e9; chi=1.4880952380952384e6; Cq=86.819e-15; Ln=8e-9; Rn=.025; Cn=1/(w(fq)**2*Ln)
lo=F('0.995');hi=F('1.005'); wl=2*piL*F(4995000000);wh=2*piH*F(5005000000);w0l=2*piL*F(4999000000);w0h=2*piH*F(5001000000); Rhi=F('.030');R0=F(50)

def bound(L,cq,cc,cg,lr,cp):
    L,cq,cc,cg,lr,cp=map(q,[L,cq,cc,cg,lr,cp]);X=L*hi*max(w0h**2/wl-wl,wh-w0l**2/wh); Z=Rhi+X; gap=1/(wh*cp*hi)-Z
    assert gap>0
    # Re(50 Zt/(50+Zt)) <= R + |Zt|^2/50, abs(Zload)<=abs(Zt).
    G=(Rhi+(Rhi**2+X**2)/R0)/gap**2
    B=1/(wh*lr*hi)-wh*(cg+cc)*hi-1/gap;assert B>0
    rate=(wh*cc*hi)**2*G/(cq*lo*B**2)
    return rate,G,B

def poles(fr,cq,cc,cg,lr,cp):
    # exact lumped linear dynamical system evaluated in float; readout port load only.
    def Yport(f):
        z=Rn+1j*(w(f)*Ln-1/(w(f)*Cn));z=50*z/(50+z);return 1/(z+1/(1j*w(f)*cp))
    yr=1j*(w(fq)*(cg+cc)-1/(w(fq)*lr))+Yport(fq)
    # Yq = i(w Cq - 1/w Lq) + (w Cqr)^2/Yr. Tune its imaginary part to zero.
    lq=1/(w(fq)*(w(fq)*cq+((w(fq)*cc)**2/yr).imag))
    C=np.array([[cq,-cc,0],[-cc,cg+cc+cp,-cp],[0,-cp,cp]])
    L=np.diag([lq,lr,Ln]);R=np.diag([0.,0.,Rn]);G=np.diag([0,0,1/50]);I=np.eye(3);e=np.array([0.,0.,1.])
    # current rescale by 50 ohm to balance system matrix; time unit ns.
    A=np.block([[-np.linalg.solve(C,G),-np.linalg.inv(C)/50,np.zeros((3,1))],[50*np.linalg.inv(L),-np.linalg.solve(L,R),(-50*np.linalg.solve(L,e))[:,None]],[np.zeros((1,3)),e[None,:]/(50*Cn),np.zeros((1,1))]])*1e-9
    ev=np.linalg.eigvals(A);pos=ev[ev.imag>0];assert max(ev.real)<0
    p=pos[np.argmin(abs(pos.imag-w(fq)*1e-9))];r=pos[np.argmin(abs(pos.imag-w(fr)*1e-9))]
    return lq, -2*p.real*1e9,p.imag*1e9/(2*np.pi),-2*r.real*1e9,r.imag*1e9/(2*np.pi)
rows=[]
for k in range(12):
    fr=(5950+100*k)*1e6; Cr=1/(w(fr)*50);g=np.sqrt(chi*(fr-fq)*(fr-fq+250e6)/250e6);cc=2*g/np.sqrt(fq*fr)*np.sqrt(Cq*Cr)
    def yp(f,c):
        z=Rn+1j*(w(f)*Ln-1/(w(f)*Cn));return 1/(50*z/(50+z)+1/(1j*w(f)*c))
    cp=brentq(lambda c:yp(fr,c*1e-15).real-w(8e6)*Cr,1,100,xtol=1e-12)*1e-15;cg=Cr-cc-cp;lr=1/(w(fr)*(w(fr)*(cg+cc)+yp(fr,cp).imag))
    cc,cg,lr,cp=[float(f'{x:.12g}') for x in [cc,cg,lr,cp]];assert cg>0
    rate,G,B=bound(Ln,Cq,cc,cg,lr,cp)
    lq,pr,pf,rr,rf=poles(fr,Cq,cc,cg,lr,cp)
    # Exact integer rate ceiling for every continuous frequency and parameter in tolerance set.
    rc=-(-rate.numerator//rate.denominator)
    rows.append(dict(tone=k+1,fr_GHz=fr/1e9,g_MHz=g/1e6,ncrit=(fr-fq)**2/(4*g*g),Cqr_fF=cc*1e15,Cground_pF=cg*1e12,Lr_nH=lr*1e9,Cport_fF=cp*1e15,Lq_harmonic_nH=lq*1e9,rate_bound_s_inv=float(rate),rate_ceiling_s_inv=rc,nominal_pole_decay_s_inv=pr,nominal_pole_GHz=pf/1e9,nominal_readout_linewidth_MHz=rr/(2*np.pi*1e6),nominal_readout_pole_GHz=rf/1e9))
    (P/f'cell_{k+1:02d}.cir').write_text(f'''* R03 cell {k+1}: independent linear harmonic model; not combined 12-port layout
Vtest src 0 AC 1
Rsource src out 50
Cq q 0 {Cq-cc:.12g}
Lq q 0 {lq:.12g}
Cqr q r {cc:.12g}
Cr r 0 {cg:.12g}
Lr r 0 {lr:.12g}
Cp r out {cp:.12g}
Ln out nt {Ln:.12g}
Cn nt nr {Cn:.12g}
Rn nr 0 {Rn:.12g}
.ac lin 4001 4G 8G
.end
''')
maxrate=max(r['rate_ceiling_s_inv'] for r in rows);assert maxrate<270
(P/'robust_filter.json').write_text(json.dumps(dict(max_rate_ceiling=maxrate,qubit_band_MHz=[4995,5005],trim_band_MHz=[4999,5001],component_relative_tolerance=.005,Rn_range_ohm=[.020,.030],rows=rows),indent=2));print(maxrate);print(*[(x['fr_GHz'],x['rate_ceiling_s_inv'],x['nominal_pole_decay_s_inv'],x['nominal_readout_linewidth_MHz']) for x in rows],sep='\n')
with (P/'robust_filter.csv').open('w') as f:
    ww=csv.DictWriter(f,fieldnames=list(rows[0]));ww.writeheader();ww.writerows(rows)
