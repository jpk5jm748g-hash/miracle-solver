"""Exact rational certificate + arithmetic only; no external numerical solver."""
from fractions import Fraction as F
from pathlib import Path
import math,json
from math import pi
ROOT=Path(__file__).resolve().parents[1]
I=F(1,10); W=F(5); w=W*W
h=6.62607015e-34; c=299792458.; eps0=8.8541878128e-12; kB=1.380649e-23
fp=c/1550e-9-5e9; kp=2*pi*.2e6

def certify(j):
    y=j*j
    def poly(a): return a**4-2*I*a**3-2*I*a*(y+w)-(y-w)**2
    # Signs bracket the unique positive root, proved analytically in manuscript.
    L=I; U=2*(j+W+I+1)
    assert poly(L)<0<poly(U)
    for _ in range(75):
        M=(L+U)/2
        if poly(M)<0: L=M
        else: U=M
    assert poly(L)<=0<=poly(U)
    assert L>I
    root_L,root_U=L,U
    switch=y-w/2
    if switch>0:
        SL=F(0); SU=j+W+1
        for _ in range(75):
            M=(SL+SU)/2
            if M*M<switch: SL=M
            else: SU=M
        L=max(L,SL); U=max(U,SU)
    assert L>I
    # Edge denominator is monotonically increasing in a>=0.
    def D(a): return a**4+2*(y+w)*a*a+(y-w)**2
    lo=4*y*(L-I)**2/D(U); hi=4*y*(U-I)**2/D(L)
    assert hi-lo<F(1,10**18)
    eta=float((lo+hi)/2); a=float((L+U)/2)
    def g(x): return (x+1)*math.log2(x+1)-x*math.log2(x) if x>0 else 0.
    return dict(j_MHz=float(j),a_MHz=a,eta=eta,eta_lower_exact=str(lo),eta_upper_exact=str(hi),a_lower_exact=str(L),a_upper_exact=str(U),eta_interval_width=float(hi-lo),root_lower_exact=str(root_L),root_upper_exact=str(root_U),escape=1-float(I)/a,loaded_linewidth_MHz=2*a,pure_loss_Q_E1=max(0,g(eta)-g(1-eta)),pure_loss_Q=max(0,math.log2(eta/(1-eta))),cold_W_at_g0_1kHz=h*fp*kp*(float(j)*1e3)**2,cold_W_at_g0_13_46kHz=h*fp*kp*(float(j)*1e6/13460)**2)
rows=[certify(F(j)) for j in [1,5,10,15,20]]
# Exact quasistatic ideal annular capacitor geometry, floating-point constants.
R=30e-6; width=.5e-6; d=.6e-6; er=28; n=2.14; r=30e-12; fm=5e9
V=4*pi*R*width*d; C=eps0*er*V/d**2; E=math.sqrt(h*fm/(2*eps0*er*V)); g0=math.sqrt((fp+fm)*fp)*n*n*r*E/2
cap=dict(volume_um3=V*1e18,capacitance_fF=C*1e15,inductance_nH=1/((2*pi*fm)**2*C)*1e9,zero_point_V_m=E,ideal_g0_Hz=g0,heat_for_V2_W=h*fp*kp*(10.6066e6/g0)**2)
# k-extendibility benchmark: rational classification (reported input parameters approximate).
eta=0.98000199735026; N=0.0009979034718043396
thermal=dict(eta=eta,N=N,max_k=math.floor(1/(eta-N)),n_env=N/(1-eta))
# Example channel calibration box; thermal occupation and angle are specified, not measured.
Ebudget=1; n0=.05; dn=.001; eta0=.98; de=.0001
angle=lambda t: math.acos(math.sqrt(t))
dtheta=max(abs(angle(eta0+s*de)-angle(eta0)) for s in [-1,1])
diamond=min(2,2*dtheta*math.sqrt((2*n0+1)*Ebudget+n0)+2*dn)
result=dict(version='V4',classification='rational model certificate and arithmetic; not solver or experimental output',model=dict(intrinsic_half_linewidth_MHz=float(I),half_band_MHz=float(W)),heat_minimax=rows,ideal_capacitor=cap,k_extendibility_example=thermal,calibration_example=dict(E=Ebudget,eta0=eta0,delta_eta=de,n0=n0,delta_n=dn,diamond_upper=diamond),deepnote=dict(project_id='ef33ca68-5afe-40dc-8d36-42f7b0ca20b5',notebook_id='4b0335001c8349898482e41dcfd88956',status='execution rejected: parallel running projects quota exceeded; no run ID or solver output'))
(ROOT/'data'/'results_v4.json').write_text(json.dumps(result,indent=2)+'\n')
for row in rows: print({k:row[k] for k in ['j_MHz','a_MHz','eta','eta_interval_width','cold_W_at_g0_1kHz','cold_W_at_g0_13_46kHz','pure_loss_Q_E1']})
print(cap,thermal,diamond)
