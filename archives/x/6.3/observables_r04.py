#!/usr/bin/env python3
"""Exact rational trace/graph propagation and positive-channel Bethe-log enclosures.
Uses frozen energy certificates, not empirical helium Bethe logarithms."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
import helium_r04 as r
import hylleraas_cert as h
from observables_r03 import log_interval,araki,outward,ru,rl
from gaussian_helium import PI,scale,add,inv,mul

def trace(a,b,g):
    # a=||f||, b=||Delta_x f||, g=||grad_x f|| upper bounds
    t=min(ru((b*b+F(j,4)**4*a*a)/(4*rl(F(2))*PI[0]*F(j,4))) for j in range(1,65))
    return min(t,ru(b*g/(2*PI[0])))
def contacts(fp,den,z):
    p={}
    for (i,j,k),v in fp.items():p[i+j+k]=p.get(i+j+k,F(0))+(-1)**k*v
    val=sum((v*w*math.factorial(i+j+2)/(2*z)**(i+j+3) for i,v in p.items() for j,w in p.items()),F(0))/den
    return scale(inv(PI),val)
def calc(path):
    a=json.loads(Path(path).read_text());z=F(a['zeta']);M=None if a['mass']=='infinite' else F(a['mass']);r.r3.configure(z)
    f={tuple(k):F(v) for k,v in zip(a['exponents'],a['coefficients']) if v}
    den=h.I(r.oldmul(r.pmul(f,f),h.dict_poly(h.w)));e=F(a['rayleigh']);v=F(a['variance_upper']);L=F(a['lower']);U=F(a['upper']);beta=F(a['beta']); assert den>0 and L<=e<=U<beta
    q=min(v/(beta-e)**2,(e-L)/(beta-U));A=ru(2*q/(1+rl(1-q)))
    # form estimate: y^2 = <delta,T_M delta> <= e-L + 4 A y, since E<0.
    Y=2*A+ru(4*A*A+e-L)
    B=ru(v+(e-L)**2)+abs(L)*A
    X=min(((ru(68*A)+ru(68*A+4*B))/2)**2,B+ru(F(68))*Y)
    print(path,'A',float(A),'Y',float(Y),'X',float(X),flush=True)
    r1r2=h.dict_poly(h.r1*h.r2);su={(1,1,0):F(1)}
    Vnum=r.plus((r.oldmul(su,f),-2),(r.oldmul(r1r2,f),1))
    h0=r.hnum_dict(f,z);tnum=r.plus((h0,1),(Vnum,-1));Tnorm=ru(h.norm_h2(tnum)[1]/den)
    Tmean=h.I(r.pmul(f,tnum))/den; assert Tmean>0
    Pnum=r.plus((r.hnum_dict(f,z,F(1)),2),(h0,-2));P2=h.I(r.pmul(f,Pnum))/den;assert P2>0
    mlo=max(F(0),rl(P2)-2*Y)**2;mhi=(ru(P2)+2*Y)**2
    # grad_r_i^2 <= 2T_M; grad_{r1-r2}^2 <= T_M. Exact trial gradient likewise.
    UNd=trace(A,2*X,ru(F(2))*Y);UEd=trace(A,X,Y)
    UNp=trace(F(1),2*Tnorm,ru(2*Tmean));UEp=trace(F(1),Tnorm,ru(Tmean))
    cN=contacts(f,den,z);AS,cEE=araki(f,den,z)
    def tc(C,d):return max(F(0),rl(C[0])-d)**2,(ru(C[1])+d)**2
    CN=tc(cN,UNd);CE=tc(cEE,UEd) if a['parity']==0 else (F(0),F(0));
    if a['parity']:assert cEE==(F(0),F(0))
    Vd=X/rl(4*PI[0]);Vp=Tnorm/rl(4*PI[0]);
    def bil(Af,Bf,Ag,Bg,normprod):
        out=[]
        for j in range(-7,5):
            R=F(2)**j
            if a['parity']:out.append(4*PI[1]*Bf*Bg*R+normprod/R**3)
            else:
                lo,hi=log_interval(R);c=max(abs(lo),abs(hi+1))
                out.append(8*PI[1]*ru(R)*(Bf*Ag+Af*Bg)+normprod/R**3+4*PI[1]*c*Af*Ag)
        return min(out)
    err=2*bil(UEp,Vp,UEd,Vd,A)+bil(UEd,Vd,UEd,Vd,A*A)
    AStrue=(max(F(0),AS[0]-err) if a['parity'] else AS[0]-err,AS[1]+err)
    D=(8*PI[0]*CN[0],8*PI[1]*CN[1]);assert D[0]>0 and mlo>0
    # Positive current channel: ground singlet P lower -5/2, triplet P lower -43/20.
    gap=(-F(43,20) if a['parity'] else -F(5,2))-U;assert gap>0
    kappa=1+2/M if M else F(1);mminus=3/kappa
    # trace bound for exact psi; use min of sum and direct normalized graph estimate.
    UN=min(UNp+UNd,trace(F(1),2*(Tnorm+X),ru(2*abs(L)))) # virial <T_M>=-E
    upper=None;best=None
    for ap in [F(1,4),F(3,8),F(7,16),F(15,32),F(31,64)]:
        C0=2/(F(1,2)-ap)
        for j in range(6,24):
            for fac in [F(1),F(5,4),F(3,2),F(7,4)]:
                K=2**j*fac; b=1-(C0+U)/K
                if b<=0:continue
                C=(4*UN)**2*PI[1]**3/rl(ap*b)
                # Upper = log(2K) - integrated positive-channel Jensen lower/D + high energy tail/D.
                upper1=log_interval(2*K)[1]-(mlo*mlo/mminus)*log_interval(1+K*mminus/mlo)[0]/D[1]+2*C/(D[0]*rl(K))
                if upper is None or upper1<upper:upper=upper1;best=(K,ap,C)
    low=log_interval(2*D[0]/mhi)[0]
    out={'file':path,'mass':a['mass'],'parity':a['parity'],'A':float(A),'form_distance_upper':float(Y),'kinetic_graph_distance_upper':float(X),'contact_nuclear_exact':outward(*CN),'contact_pair_exact':outward(*CE),'AS_exact':outward(*AStrue),'AS_error_upper':str(h.ceil12(err)),'D_exact':outward(*D),'current_norm_squared':outward(mlo,mhi),'dipole_gap_lower':str(gap),'TRK_inverse_moment':str(mminus),'nuclear_trace_upper':str(h.ceil12(UN)),'bethe_log_exact':outward(low,upper),'optimized_K':str(best[0]),'kinetic_coefficient':str(best[1]),'force_tail_constant_upper':str(h.ceil12(best[2]))}
    if a['parity']==0 and M is None:
        alpha=F('0.0072973525643');la=log_interval(alpha);coefN=scale(add(add((F(19,30),)*2,scale(la,-2)),(-upper,-low)),F(16,3));coefEE=add((F(164,15),)*2,scale(la,F(14,3)));coefAS=scale(inv(PI),-F(7,6));E5=add(add(mul(coefN,CN),mul(coefEE,CE)),mul(coefAS,AStrue));freq=scale(E5,alpha**3*2*F('3289841960250000')/10**6);out['leading_malpha5_MHz_interval']=outward(*freq)
    print('OBS CERTIFIED',path,'Bethe',[float(F(q)) for q in out['bethe_log_exact']], 'AS error',float(err),flush=True)
    return out
if __name__=='__main__':
    out=[]
    for path in sys.argv[1:] or sorted(str(p) for p in Path('.').glob('he_r04_*.json')):
        out.append(calc(path));Path('observables_r04_results.json').write_text(json.dumps(out,indent=2)+'\n')
