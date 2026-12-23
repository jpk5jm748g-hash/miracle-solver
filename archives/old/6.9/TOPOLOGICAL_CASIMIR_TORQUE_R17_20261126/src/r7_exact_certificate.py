#!/usr/bin/env python3
"""R7 exact rational endpoint certificate for d=2 um, T=300K, variable contrasts.

Centerline continuum angular bins are bounded with rational enclosures (not
floating-point quadrature). Shape uses R4 static + R5 W0/W1/W2 Darboux bounds.
All-order scattering uses *unreplaced* Hilbert-Schmidt c_n,c'_n bounds.
All n>N tails bounded by exact rational generating functions and positivity.
This is a mathematical verification of the stated analytic interfaces; it is
not an independently computed nonperturbative T-matrix.
"""
import sys, json, argparse, time
from fractions import Fraction as F
from pathlib import Path
from math import factorial
sys.path.insert(0,str(Path(__file__).resolve().parent))
import r5_exact_certificate as r
Q=10**12
flo=lambda x: r.fl(x,Q)
cei=lambda x: r.ce(x,Q)

def geom_interval_sq(cl,ch):
    qlo=min(cl**2,ch**2) if not(cl<=0<=ch) else F(0)
    qhi=max(cl**2,ch**2)
    return F(1)-qhi,F(1)-qlo

def material(n,kl,ku,c):
    if n==0:return F(1),F(1),F(1),F(1)
    xiL=c*n*kl*10**6;xiH=c*n*ku*10**6
    def f(O,g,xi):return O*O/(O*O+g*xi+xi*xi)
    OmA,gA=F(15,10)*10**15,F(12,100)*10**15
    OmB,gB=F(18,10)*10**15,F(14,100)*10**15
    AL=f(OmA,gA,xiH);AU=f(OmA,gA,xiL)
    BL=f(OmB,gB,xiH);BU=f(OmB,gB,xiL)
    return flo(AL),cei(AU),flo(BL),cei(BU)

def centerline_enclosure(n,d,R,cosbins,kl,ku):
    yl=F(0);yu=F(0);zu=F(0)
    for cl,ch in cosbins:
        # r^2 decreases with c in [-1,1]
        rsqlo=d*d+R*R-2*d*R*ch
        rsqhi=d*d+R*R-2*d*R*cl
        rlo,_=r.sqrt_bounds(rsqlo,10**6)
        _,rhi=r.sqrt_bounds(rsqhi,10**6)
        xlo=n*kl*rlo; xhi=n*ku*rhi
        alo=F(1)+xlo+xlo*xlo;ahi=F(1)+xhi+xhi*xhi
        blo=F(3)+3*xlo+xlo*xlo;bhi=F(3)+3*xhi+xhi*xhi
        def t(c):return R*(d*c-R)/(d*d+R*R-2*d*R*c)
        pl=t(cl);ph=t(ch)
        pp=[blo*pl,blo*ph,bhi*pl,bhi*ph]
        dlo=alo+min(pp);dhi=ahi+max(pp)
        assert dlo>0,(n,cl,ch,dlo)
        slo,shi=geom_interval_sq(cl,ch)
        if n:
            el=flo(r.lower_exp_minus(2*xhi))
            eu=cei(r.upper_exp_minus(2*xlo))
        else:el=eu=F(1)
        gl=flo(el/rhi**6);gu=cei(eu/rlo**6)
        # y*z >= (1-c^2)/2 * A * D * exp(-2x) /rho^6
        yl+=flo(slo*alo*dlo*gl/2)
        yu+=cei((1+ch)*shi*dhi*dhi*gu/2)
        zu+=cei((1-cl)*ahi*ahi*gu/2)
    N=len(cosbins)
    return flo(yl/N),cei(yu/N),cei(zu/N)

def tail_bound(d,m,N,z0=F(23,20),M=9):
    g=d-m['R']-m['a']-m['rb']; rr=(d/g)**6
    chi=m['chi'];q0=F(22,7)*chi*chi*m['R']*m['a']*m['b']*m['rb']**3/g**6
    assert q0<F(1,100000)
    alpha=F(71,100);yR=alpha*(m['R']+m['a'])+m['rb'];zR=m['a']+m['rb']
    Uy=[F(1,2)+3*yR/g,F(1,2)+3*yR/g,F(1,2)+yR/g]
    Uz=[alpha+3*zR/g,alpha+3*zR/g,alpha+zR/g]
    yy=r.polys_convolve(Uy,Uy);yz=r.polys_convolve(Uy,Uz)
    ps=[x+y for x,y in zip(yy,yz)]
    pcs=[(6*chi+2*q0*chi/(1-q0))*x+(4*chi+2*q0/(1-q0))*y for x,y in zip(yy,yz)]
    assert r.exp_taylor(2*z0,40)>M
    q=F(1,M); ss=r.sums_0to4(q)
    sk=[ss[k]-sum(F(n)**k*q**n for n in range(1,N+1)) for k in range(5)]
    assert all(v>0 for v in sk)
    tb=8*rr*sum(ps[k]*z0**k*sk[k] for k in range(5))
    ts=4*rr*sum(pcs[k]*z0**k*sk[k] for k in range(5))
    return cei(tb),cei(ts),q0

def run(Nbins=256,Nmodes=8,out=None,chi_num=32,target=F(1,25)):
    t0=time.time();m={**r.input_model(),"chi":F(chi_num,1000)};d=F(2)
    pil,piu,pi_info=r.pi_bounds();kl,ku,kb,h,c=r.physical_modes(pil,piu)
    g=d-m['R']-m['a']-m['rb'];assert kl*g>F(23,20)
    gamma,Ezero,_,_,_=r.zero_geometry(d,m)
    cb=[(r.cosine_interval(j+1,Nbins,pil,piu)[0],r.cosine_interval(j,Nbins,pil,piu)[1]) for j in range(Nbins)]
    assert all(-1<=x<=y<=1 for x,y in cb)
    tb,ts,q0=tail_bound(d,m,Nmodes)
    Bn_low=F(0);scatt_up=F(0);records=[]
    for n in range(Nmodes+1):
        matAL,matAU,matBL,matBU=material(n,kl,ku,c)
        fL=flo(matAL*matBL);fU=cei(matAU*matBU)
        yzl,yyu,zzu=centerline_enclosure(n,d,m['R'],cb,kl,ku)
        # Geometry majorant for squared Y/Z uses exactly R5 scalar-product derivative bounds:
        # norm squares: 4 d^6 f * avg(Y^2), 4 d^6 f * avg(Y^2+Z^2).
        # Each square-volume correction is <= (f*E_geom)/2.
        # Zero-mode Born lower uses the sharper R4 integrated static enclosure.
        # For norm *upper* zero-mode use the safe R5 mode_shape_upper(0).
        Eg=cei(r.mode_shape_upper(d,n,kl,ku,m,pil,piu,N=128))
        norm_c=cei(4*d**6*fU*yyu+fU*Eg/2)
        norm_cp=cei(4*d**6*fU*(yyu+zzu)+fU*Eg)
        _,sqhi=r.sqrt_bounds(norm_c*norm_cp,10**9)
        deltaU=(m['chi']*matAU+m['chi']*matBU)/2
        aBU=m['chi']*matBU
        err=4*deltaU*sqhi+2*aBU*norm_c+2*q0/(1-q0)*(sqhi+aBU*norm_c)
        if n==0:err/=2
        err=cei(err);scatt_up+=err
        if n:
            centerlow=flo(8*d**6*fL*yzl)
            # physical Born lower for n>=1
            bphys=flo(centerlow-fU*Eg)
            Bn_low+=bphys
        else:centerlow=gamma;bphys=flo(gamma-Ezero)
        records.append({'n':n,'center_lower':float(centerlow),'shape_error_upper':float(fU*Eg),
                        'physical_Born_lower':float(bphys),'c2_norm_upper':float(norm_c),
                        'cp2_norm_upper':float(norm_cp),'scattering_error_upper':float(err),
                        'lower_material':float(fL),'upper_material':float(fU)})
        print('n',n,'center>=',float(centerlow),'geom<=',float(fU*Eg),'born>=',float(bphys),
             'c²<=',float(norm_c),'cprime²<=',float(norm_cp),'scatt<=',float(err),flush=True)
    staticlower=flo(gamma-Ezero)
    totalbornlow=flo(staticlower+Bn_low-tb)
    totalscattup=cei(scatt_up+ts)
    margin=flo(totalbornlow-totalscattup)
    print('SUMMARY: gamma',float(gamma),'staticlower',float(staticlower),'born_lower',float(totalbornlow),
          'scatt_upper',float(totalscattup),'tail_born',float(tb),'tail_scatt',float(ts),'margin',float(margin),
          'runtime_s',time.time()-t0,flush=True)
    info={'R7_model':'2 micrometer, 300 K, fixed Lorentz spectral shapes and geometry; equal endpoint susceptibilities', 'endpoint_chi':str(m['chi']), 'target_fraction':str(target),
          'geometry_um':{k:str(m[k]) for k in ['R','a','b','rb','chi']},
          'method':'Exact rational angular bin lower/upper, R4 and R5 geometric majorants, unreplaced all-order Hilbert-Schmidt derivative, exact rational Matsubara tails',
          'bins':Nbins,'modes_explicit':Nmodes,'sum_material_oscillator':'full causal Lorentz',
          'pi_bounds':pi_info,'kappa1_lower':str(kl),'kappa1_upper':str(ku),'gamma_exact':str(gamma),
          'R4_geometry_upper_exact':str(Ezero),'tail_born_upper':str(tb),'tail_scatt_upper':str(ts),
          'born_lower':str(totalbornlow),'scatt_upper':str(totalscattup),'margin_lower':str(margin),
          'float_display':{'born_lower':float(totalbornlow),'scatt_upper':float(totalscattup),'margin_lower':float(margin)},
          'mode_bounds':records,'elapsed_s':time.time()-t0}
    if out:
        p=Path(out);p.parent.mkdir(exist_ok=True,parents=True);p.write_text(json.dumps(info,indent=2)+'\n')
    if Nbins>=512 and Nmodes==8:
        assert margin>target, 'Failed to prove requested endpoint bound'
    elif Nbins>=256 and Nmodes==8:
        assert margin>0, 'Endpoint margin is not positive'
    else:
        assert margin>0, 'R6 certificate not positive; do not claim sign theorem'
    print('R7 ENDPOINT CERTIFICATE: PASS',flush=True)
    return info
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--bins',type=int,default=256);p.add_argument('--modes',type=int,default=8);p.add_argument('--out');p.add_argument('--chi-milli',type=int,default=32);p.add_argument('--target',type=str,default='1/25');args=p.parse_args()
    run(args.bins,args.modes,args.out,args.chi_milli,F(args.target))
