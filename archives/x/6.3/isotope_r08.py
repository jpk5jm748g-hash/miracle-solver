#!/usr/bin/env python3
"""Correlated isotope shift by variational secant bounds, rather than subtracting energy brackets."""
from fractions import Fraction as F
import json
from pathlib import Path
import helium_r04 as r
import hylleraas_cert as h
from observables_r03 import outward,ru,rl
from response_r08 import source_bounds
from response_r05 import m,plus,w,s,u,t

def load(p):return json.loads(Path(p).read_text())
def run():
    o=load('observables_r06_results.json');old=load('isotope_r07_results.json');beta=F(o['beta']);M4=F(old['mass_4']);M3=F(old['mass_3']);dt=1/M3-1/M4;conv=2*F('3289841960250000')/10**6
    bounds={};moment=None
    for key,path,interval in [('4',o['source'],o['energy_interval']),('3',old['source'],old['E3_Ha'])]:
        a=load(path);L,U=map(F,interval);z=F(a['zeta']);M=F(a['mass']);r.r3.configure(z);f={tuple(k):F(c) for k,c in zip(a['exponents'],a['coefficients']) if c};sq=r.pmul(f,f);den=h.I(m(sq,w));Pnum=plus((r.hnum_dict(f,z,F(1)),2),(r.hnum_dict(f,z,None),-2));P2=h.I(r.pmul(f,Pnum))/den
        eps,d,d0=source_bounds(a,L,U,beta);p2=(max(F(0),rl(P2)-d)**2,(ru(P2)+d)**2)
        if key=='4':
            # X^2=s^2+t^2-u^2.  ||X d|| <= (||X (H-e)f|| + eps||X f|| + c||P d||)/g.
            X2=plus((m(s,s),1),(m(t,t),1),(m(u,u),-1));Xsq=h.I(m(m(sq,w),X2))/den;X4=h.I(m(m(sq,w),m(X2,X2)))/den;assert Xsq>0 and X4>0
            weighted=F(load('weighted_r07_results.json')['weighted_norm_squared_upper']['sum']);g=-F(43,20)-U;c=1+2/M;DX=(ru(weighted)+eps*ru(Xsq)+c*d)/g
            low=max(F(0),Xsq-2*ru(X4)*d0,max(F(0),rl(Xsq)-DX)**2);high=(ru(Xsq)+DX)**2;dl,du=map(F,o['D_exact']);moment={'X2_trial':outward(Xsq,Xsq),'X2_exact':outward(low,high),'X_difference_upper':str(DX),'inverse_cubic_moment':outward(low/(c*c*du),high/(c*c*dl)),'source':path}
        bounds[key]={'source':path,'P2_trial':outward(P2,P2),'P2_exact':outward(*p2),'current_norm_error_upper':str(d),'norm_error_upper':str(d0)}
        print('isotope',key,'P2',list(map(float,p2)),flush=True)
    p3=tuple(map(F,bounds['3']['P2_exact']));p4=tuple(map(F,bounds['4']['P2_exact']));de=(dt*p3[0]/2,dt*p4[1]/2);assert de[0]<=de[1];th4=-2*M4/(M4+1);th3=-2*M3/(M3+1);ans=((th4-th3+de[0])*conv,(th4-th3+de[1])*conv);prev=tuple(map(F,old['I4_minus_I3_MHz']));new=(max(prev[0],ans[0]),min(prev[1],ans[1]));assert new[0]<=new[1]
    out={'mass3':str(M3),'mass4':str(M4),'bounds':bounds,'old_MHz':outward(*prev),'new_MHz':outward(*new),'width_MHz':float(new[1]-new[0]),'dipole_moment':moment}
    Path('isotope_r08_results.json').write_text(json.dumps(out,indent=2)+'\n');print('isotope MHz',list(map(float,new)),'width',float(new[1]-new[0]),'dipole',moment['inverse_cubic_moment'],flush=True)
if __name__=='__main__':run()
