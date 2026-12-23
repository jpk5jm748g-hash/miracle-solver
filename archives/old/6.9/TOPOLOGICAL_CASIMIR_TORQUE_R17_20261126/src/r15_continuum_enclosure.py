#!/usr/bin/env python3
"""Independent full-volume imaginary-frequency Maxwell numerical enclosure.
Exact parametric domains, directed interval cross kernels, Fourier low-band
response trial plus an exact spectral enclosure of all unresolved self modes.
All inverse powers are retained via certified finite-matrix Neumann tails.
The Fourier trial is not asserted to resolve every self-field eigenfunction.
"""
import argparse,json,math,time
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from r15_interval_geometry import *
ROOT=Path(__file__).resolve().parents[1]
UROUND=F(1,2**53); TINY=F(1,2**900)
# Round scalar positive error bounds upward to avoid enormous rational denominators.
def uf(x):
    x=F(x); assert x>=0
    y=F(float(np.nextafter(float(x),np.inf)));assert y>=x
    return y

def fnorm(x):return F(float(sqrt(sumint(sq(ex(x))))[1]))
def hsfrob(a):return F(float(sqrt(sumint(sq(a)))[1]))
def fi(x):return F(float(x))
class M:
    def __init__(self,v,e=F(0)):
        self.v=np.asarray(v,dtype=np.float64);self.e=uf(e);self.n=fnorm(self.v)
    def tr(self):return M(self.v.T,self.e)
    def add(self,b):
        v=self.v+b.v
        return M(v,self.e+b.e+2*UROUND*(self.n+b.n)+TINY)
    def scale(self,a):
        # exact binary64 scalar a; all trial definitions use stored dyadics
        a=F(a);assert F(float(a))==a
        return M(self.v*float(a),abs(a)*self.e+2*UROUND*abs(a)*self.n+TINY)
    def mul(self,b):
        k=self.v.shape[1];assert k*UROUND<F(1,2)
        return M(self.v@b.v,self.e*b.n+self.n*b.e+self.e*b.e+2*k*UROUND*self.n*b.n+TINY)
    def trace_interval(self):
        d=np.diag(self.v);ss=sumint(ex(d));N=len(d)
        # sqrt(N)<=N, sufficient for Frobenius-to-trace conversion
        return fi(ss[0])-N*self.e,fi(ss[1])+N*self.e

def mid(a):return (a[0]+a[1])/2

def point_upper(a):return F(float(a[1]))

def delta_interval(a,v):
    diff=sub(a,ex(v));return hsfrob(diff)

pi=(rat(PLO)[0],rat(PHI)[1]);
VA=mul(rat(F(45,100000)),sq(pi));VB=mul(rat(F(4,3)*F(3,50)**3),pi)
# V_A=2 R a b pi^2 = .00045 pi^2.
chi=rat(F(1,50)); d=2
normfactor=div(mul(mul(64*d**6,sq(pi)),1),mul(sq(chi),mul(VA,VB)))
# x_n=xi_n/10^15. SI Planck constant h and Boltzmann constant exact.
xi1=div(mul(mul(4,sq(pi)),rat(F(1380649,10**29)*300/F(10**15))),rat(F(662607015,10**42)))
kappa1=mul(xi1,rat(F(10**9,299792458)))
def material(mode):
    x=mul(mode,xi1)
    def f(om,ga):
        om=rat(om);ga=rat(ga);return div(sq(om),add(add(sq(om),mul(ga,x)),sq(x)))
    return mul(chi,f(F(3,2),F(3,25))),mul(chi,f(F(9,5),F(7,50)))

# A rigorous Fourier projection onto disjoint cubes of side 4 about the
# 27 centres {-4,0,4}^3 is a lower positive form of P. Its norm is at most
# V * |K|/(2 pi)^3, irrespective of the P^(1/2) symbol inside the cubes.
# Here compute a finite matrix trial by midpoint sampling; the whole band
# error is bounded by positivity, not by an unverified quadrature estimate.
ks=np.array([(i,j,k) for i in [-4.,0.,4.] for j in [-4.,0.,4.] for k in [-4.,0.,4.]])
BAND=F(27*4**3)
def fourier_trial(pos,sw,mass,directors,volume,kappa):
    xyz=np.column_stack([mid(t) for t in pos]);weights=np.sqrt(mid(mass))*mid(sw)
    V=float(mid(volume)); fac=math.sqrt(V*4**3/(2*math.pi)**3)
    rows=[[] for _ in directors]
    for k in ks:
        kn=np.linalg.norm(k)
        if kn==0:
            P=np.eye(3) if kappa>0 else np.zeros((3,3))
        else:
            a=kappa/math.sqrt(kappa*kappa+kn*kn);P=a*np.eye(3)+(1-a)*np.outer(k,k)/(kn*kn)
        phase=xyz@k;phasecos=np.cos(phase);phasesin=np.sin(phase)
        for j,n in enumerate(directors):
            z=(n@P.T)*(fac*weights)[:,None]
            rows[j].extend([z.T*phasecos,z.T*phasesin])
    return [np.vstack(r) for r in rows]

def spectral_trial_error(a,ahat,vol,Gall):
    # exact Fourier lower-band compressed norm <= V|K|/(2pi)^3
    b=F(float(div(mul(vol,rat(BAND)),mul(8,mul(sq(pi),pi)))[1]));g=fnorm(Gall)**2
    delta=max(b,g) # difference of PSD exact band and stored trial band
    # P - (I + P_low)/2 has spectrum in [-1/2,1/2].
    ae=max(abs(fi(a[0])-ahat),abs(fi(a[1])-ahat));aU=point_upper(a)
    err=aU*(1+delta)/2+ae*(1+g)/2
    return uf(err),uf(delta),uf(aU*(1+delta)+ae*g),g

def S_apply(G,ahat,B,powers=6,invsqrt=False):
    # W=ahat/2 (I+G^T G), exact trial on entire body; complements W=ahat/2 I.
    G=M(G);Gt=G.tr(); w=ahat*(1+(G.n+G.e)**2)/2;assert w<F(1,10)
    t=B;res=B
    for k in range(powers):
        t=t.add(Gt.mul(G.mul(t))).scale(-ahat/2)
        coeff=F(math.comb(2*(k+1),k+1),4**(k+1)) if invsqrt else F(1)
        res=res.add(t.scale(coeff))
    return M(res.v,res.e+w**(powers+1)*(B.n+B.e)/(1-w))

# geometric interval for the actual kernel and its approximation by stored trial
# values. Mesh parameters are exact rational endpoints.
def tail_bound(N):
    p=F(1,3);g=F(141,100);q=F(1,10**8)
    # F_n bound from scalar Yukawa eigenvalues; use exact polynomial ratio.
    # polynomial P(n)=3+3.6n+1.44n^2, P(n+1)/P(n)<((n+1)/n)^2.
    n=N+1;F2=(p**n*(3+F(18,5)*n+F(36,25)*n*n)/g**3)**2
    ratio=p*p*F(n+1,n)**4;assert ratio<1
    # factor 4 d^6 (2+2 chi)/(1-q)
    return 4*d**6*(2+F(1,25))*F2/((1-q)*(1-ratio))
# Verify kappa1*g window and exponential rational inequality.
assert fi(kappa1[0])*F(141,100)>F(11,10) and fi(kappa1[1])*F(141,100)<F(6,5)
assert sum(F(11,10)**i/factorial(i) for i in range(9))>3
# Exact uniform actual round-trip bound including n>N, since F_n<=3/g^3.
assert F(1,50)**2*point_upper(VA)*point_upper(VB)*(3/F(141,100)**3)**2/(16*PLO**2)<F(1,10**8)
# Trial round trips are checked mode by mode below.

def eigen_certificate(H):
    # Certified Weyl bound for numerical eigenvalues of an exact real symmetric
    # finite matrix approximated by H. No trust in a library eigensolver is needed.
    H=H.add(H.tr()).scale(F(1,2))
    ev,V=np.linalg.eigh(H.v);Vm=M(V);Lam=M(np.diag(ev));Id=M(np.eye(len(ev)))
    orth=Vm.tr().mul(Vm).add(Id.scale(F(-1)))
    eps=orth.n+orth.e;assert eps<F(1,2)
    res=H.mul(Vm).add(Vm.mul(Lam).scale(F(-1)))
    # Q=polar(V), ||Q-V|| <= ||V^T V-I|| <= eps.
    # ||H.v-Q Lambda Q^T|| <= ||H.v V - V Lambda|| + (||H.v||+||Lambda||)eps.
    num=uf(res.n+res.e+(H.n+Lam.n)*eps+H.e)
    return ev,num

def volume_T_spectrum(a,ahat,G,deltaW):
    # T=a(I+W)^-1 on the scalar optical channel. The trial acts as a scalar
    # on the orthogonal complement and has a finite set of shifted eigenvalues.
    # Hausdorff inclusion follows from self-adjoint operator-norm perturbation.
    Gm=M(G);ev,en=eigen_certificate(Gm.mul(Gm.tr()))
    amp=max(abs(fi(a[0])-ahat),abs(fi(a[1])-ahat));err=uf(point_upper(a)*deltaW+amp)
    base=ahat/(1+ahat/2)
    tr_intervals=[];cont_intervals=[]
    # GG^T may contain zero modes; these reproduce the essential scalar.
    for v in ev:
        l=max(F(0),fi(v)-en);h=max(F(0),fi(v)+en)
        lo=ahat/(1+ahat*(1+h)/2);hi=ahat/(1+ahat*(1+l)/2)
        tr_intervals.append([float(D(float(lo))),float(U(float(hi)))])
        cont_intervals.append([float(D(float(lo-err))),float(U(float(hi+err)))])
    return {'trial_essential_scalar':float(base),'trial_spectral_intervals':tr_intervals,'operator_norm_error_upper':float(uf(err)),
            'exact_spectrum_subset_union_of_intervals':cont_intervals+[[float(D(float(base-err))),float(U(float(base+err)))]],
            'exact_uniform_spectral_interval':[float(D(float(fi(a[0])/(1+point_upper(a))))),float(a[1])],
            'scope':'dimensionless susceptibility-dressed volume T, not exterior partial-wave T'}

def run(na,nb,N,solve=True):
    A,n,sw,ma,_=geomA(*na);B,mb,_=geomB(*nb)
    weights=mul(expand(ma,1),expand(mb,0));nm=np.column_stack([mid(t) for t in n]);nB=len(mb[0]);
    Bcenter=[sub(B[0],2),B[1],B[2]];oneB=ex(np.ones(nB));dy=np.tile([0.,1.,0.],(nB,1));dz=np.tile([0.,0.,1.],(nB,1))
    result=[];bl=F(0);bh=F(0);se=F(0);mtlo=F(0);mthi=F(0);pe=F(0)
    maxq=F(1,10**8);sqrtmu=sqrt(weights)
    for mode in range(N+1):
        tick=time.time();a,b=material(mode);aU,bU=point_upper(a),point_upper(b);w=F(1,2) if mode==0 else F(1)
        ky,kz=kernels(A,B,n,sw,mode);factor=div(sqrt(mul(mul(a,b),mul(VA,VB))),mul(4,pi))
        cy=mul(mul(ky,sqrtmu),factor);cz=mul(mul(kz,sqrtmu),factor)
        c,cp=hsfrob(cy),hsfrob(cz)
        assert c*c<maxq
        # Direct physical six-dimensional interval integral for the Born torque.
        bi=mul(2,mul(normfactor,mul(rat(w),sumint(mul(cy,cz)))))
        # Independent all-orders error using scalar optical channel S=(I+W)^-1.
        # ||W'_B||<=2b, ||S-I||<=a, and round trips <=maxq.
        err=w*point_upper(normfactor)*(2*(aU+bU)*c*cp+2*bU*c*c+maxq/(1-maxq)*(2*c*cp+2*bU*c*c))
        bl+=fi(bi[0]);bh+=fi(bi[1]);se+=err
        row={'n':mode,'born_lower':float(bi[0]),'born_upper':float(bi[1]),'allorders_Born_error_upper':float(uf(err)),'C_HS_upper':float(c),'Cprime_HS_upper':float(cp)}
        if solve:
            C=mid(cy);Cp=mid(cz);ct,ctprime=fnorm(C),fnorm(Cp);dc=delta_interval(cy,C);dcp=delta_interval(cz,Cp)
            assert ct*ct<maxq
            ah,bh0=fi(mid(a)),fi(mid(b));kap=float(mid(kappa1))*mode
            GA=fourier_trial(A,sw,ma,[nm],VA,kap)[0];GY,GZ=fourier_trial(Bcenter,oneB,mb,[dy,dz],VB,kap)
            dA,bandA,_,gA=spectral_trial_error(a,ah,VA,GA)
            dB,bandB,dWp,gB=spectral_trial_error(b,bh0,VB,np.hstack([GY,GZ]))
            assert gA<1 and gB<1
            # Full trial inverse actions (Neumann tails rigorously bounded).
            Cm,Cpm=M(C),M(Cp);SA_C=S_apply(GA,ah,Cm);SA_Cp=S_apply(GA,ah,Cpm)
            Y=Cm.tr().mul(SA_C);Yp=Cpm.tr().mul(SA_C).add(Cm.tr().mul(SA_Cp))
            RB=S_apply(GY,bh0,M(np.eye(nB)))
            GYm,GZm=M(GY),M(GZ)
            WBp=GZm.tr().mul(GYm).add(GYm.tr().mul(GZm)).scale(bh0/2)
            RBp=RB.mul(WBp).mul(RB).scale(F(-1))
            Z=Y.mul(RB);Zp=Yp.mul(RB).add(Y.mul(RBp))
            # (I-Z)^-1 Zp = Zp+Z Zp+Z^2 Zp+...; the full tail is bounded.
            Tm=Zp.add(Z.mul(Zp)).add(Z.mul(Z.mul(Zp)))
            trlo,trhi=Tm.trace_interval();rtail=maxq**3/(1-maxq)*(2*ct*ctprime+2*bh0*ct**2)
            tv=mul(mul(rat(w),normfactor),(rat(trlo-rtail)[0],rat(trhi+rtail)[1]));mtlo+=fi(tv[0]);mthi+=fi(tv[1])
            # Exact all-space error to stored full-order finite-matrix trial.
            # Bounds for S_A, S_B, W_B' include all omitted Fourier modes and
            # unknown self coupling outside the parametric partition.
            wp=max(2*bU,2*bh0);dRBp=dWp+2*wp*dB
            dY=dc*(c+ct)+dA*ct**2
            dYp=2*(dcp*c+ctprime*dc+ctprime*ct*dA)
            dZ=dY+ct**2*dB
            dZp=dYp+2*ct*ctprime*dB+wp*dY+ct**2*dRBp
            dtor=w*point_upper(normfactor)*(dZp/(1-maxq)+dZ*(2*ct*ctprime+wp*ct**2)/(1-maxq)**2)
            pe+=dtor
            # Compact round-trip eigenvalue bound: H=S_B^(1/2)Y S_B^(1/2).
            # Operator norm <= trace norm. Inverse-square-root perturbation
            # gives ||D_B-Dtilde_B||<=dB/2.
            spectral=dY+dB*ct**2
            DB=S_apply(GY,bh0,M(np.eye(nB)),invsqrt=True)
            H=DB.mul(Y).mul(DB);ev,en=eigen_certificate(H)
            total_spec=uf(spectral+en)
            # Weyl/min-max: all omitted eigenvalues of the positive compact
            # continuum round trip <= total_spec. No exterior multipole claim.
            row.update({'trial_torque_lower':float(tv[0]),'trial_torque_upper':float(tv[1]),'direct_trial_error_upper':float(uf(dtor)),
                        'cross_mesh_HS_error':float(dc),'cross_angle_mesh_HS_error':float(dcp),'self_WA_norm_error':float(dA),'self_WB_norm_error':float(dB),'self_WBprime_norm_error':float(dWp),
                        'roundtrip_spectral_distance_upper':float(uf(spectral)), 'trial_eigensolver_error_upper':float(en), 'roundtrip_trial_eigenvalues_descending':[float(v) for v in ev[::-1]], 'roundtrip_continuum_eigenvalue_intervals_descending':[[max(0.,float(D(float(fi(v)-total_spec)))),float(U(float(fi(v)+total_spec)))] for v in ev[::-1]], 'omitted_roundtrip_eigenvalues_upper':float(total_spec), 'trial_A_B_lowband_P_error':[float(bandA),float(bandB)], 'roundtrip_tail_trace_upper':float(uf(rtail)), 'volume_T_A':volume_T_spectrum(a,ah,GA,dA),'volume_T_B':volume_T_spectrum(b,bh0,GY,dB)})
        print('n',mode,'Born interval',float(bi[0]),float(bi[1]),'scatter error',float(err), 'trial',row.get('trial_torque_lower'), 'time',round(time.time()-tick,2),flush=True);result.append(row)
    tail=tail_bound(N)
    # Two independent error enclosures: direct integral + exact resolvent bound,
    # and direct all-roundtrip finite-matrix solution + global perturbation.
    direct=(bl-se-tail,bh+se+tail)
    trial=(mtlo-pe-tail,mthi+pe+tail) if solve else None
    final=(max(direct[0],trial[0]),min(direct[1],trial[1])) if solve else direct
    assert final[0]<=final[1]
    print('BORN',float(bl),float(bh),'SELF',float(se),'TAIL',float(tail),'DIRECT',list(map(float,direct)),'TRIAL',None if trial is None else list(map(float,trial)),'INTERSECTION',list(map(float,final)),flush=True)
    return {'mesh_A':list(na),'mesh_B':list(nb),'matsubara_N':N,'rows':result,'born_interval':[float(bl),float(bh)],'allorders_error_upper':float(uf(se)), 'tail_upper':float(uf(tail)),
            'independent_continuum_interval':[float(x) for x in direct],'trial_numeric_interval_0_N':[float(mtlo),float(mthi)] if solve else None,'trial_perturbation_interval':list(map(float,trial)) if solve else None,'intersection':[float(D(float(final[0]))),float(U(float(final[1])))], 'positive_certified':bool(final[0]>0), 'exact_bounds_binary64_as_fractions':[str(x) for x in final]}

def main():
    pa=argparse.ArgumentParser();pa.add_argument('--quick',action='store_true');args=pa.parse_args()
    coarse=run((64,1,4),(1,2,4),10,True)
    fine=run((128,2,8),(2,4,8),10,True)
    refined=run((256,3,8),(3,4,8),10,True) if not args.quick else fine
    assert fine['positive_certified'] and refined['positive_certified']
    if not args.quick:
        lower,upper=map(F,refined['exact_bounds_binary64_as_fractions']);assert lower>F(3149,1000) and upper<F(8679,1000)
        assert refined['trial_perturbation_interval'][0]>2.49
    out={'scope':'Actual full 3D domains, scalar optical channels unitarily equivalent to vector Maxwell volume response; true cross kernels interval integrated; full-order low Fourier band response trial; every unresolved self mode bounded by positive contraction. This is a coarse continuum observable/spectral-distance enclosure, NOT a resolved full multipole spectrum or precision field solution. All trial values normalized by tau_ref.','coarse':coarse,'fine':fine,'refined':refined}
    (ROOT/'results/r15_continuum_enclosure.json').write_text(json.dumps(out,indent=2)+'\n')
    print('R15 INDEPENDENT CONTINUUM TORQUE POSITIVITY INTERVAL PASS',flush=True)
if __name__=='__main__':main()
