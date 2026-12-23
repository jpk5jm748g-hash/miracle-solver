#!/usr/bin/env python3
"""R02 exact certificates. Rates divided by 2*pi in MHz. Newton only proposes rational witnesses."""
from pathlib import Path
import json, math
import sympy as s
import numpy as np
P=Path(__file__).resolve().parent
R=s.Rational; I=s.I
u,v,w=s.symbols('u v w',real=True); X=R(9,400); Y=R(9,4); ie=R(1,1000); io=R(1,10); gamma=R(1,10000); h=R(1,200)
A=(u+ie)/2; B=(v+io)/2; C=gamma/2
abs2=lambda a:s.expand(a*s.conjugate(a))
D=(A-I*w)*(B-I*w)*(C-I*w)+X*(B-I*w)+Y*(A-I*w)
D2=s.Poly(abs2(D),w,u,v); edge=s.Poly(D2.as_expr().subs(w,h),u,v)
assert all(c>0 for _,c in edge.terms()) and len(edge.terms())==9
terms=[(i-1,j-1,c) for (i,j),c in edge.terms()]
m=R(1,100000)
assert 4*edge.coeff_monomial(u**2*v)*edge.coeff_monomial(v)>=m*m
assert 4*edge.coeff_monomial(u*v**2)*edge.coeff_monomial(u)>=m*m
z=np.log([.64,64.]); a=np.array([[i,j] for i,j,c in terms],float)
for _ in range(30):
    t=np.array([float(c) for i,j,c in terms])*np.exp(a@z); g=a.T@t; H=a.T@(t[:,None]*a); step=np.linalg.solve(H,g); z-=step
    if np.linalg.norm(step)<1e-12: break
q=[R(640003,10**6), R(64070732,10**6)] # fixed, portable exact witness
f=sum(c*q[0]**i*q[1]**j for i,j,c in terms); grad=[sum(c*(i if k==0 else j)*q[0]**i*q[1]**j for i,j,c in terms) for k in range(2)]
f_lower=f-sum(g*g for g in grad)/(2*m); assert f_lower>0
poly=s.Poly(D2.as_expr().subs({u:q[0],v:q[1]}),w)
assert poly.nth(6)==1 and poly.nth(4)>0 and all(poly.nth(k)==0 for k in [1,3,5])
assert poly.eval(h)>=poly.eval(0)
L=X*Y/f; U=X*Y/f_lower
assert U-L<R(1,10**8)
AA=R(1,2); BB=R(50); CC=C; base=(AA-I*h)*(BB-I*h)*(CC-I*h)
assert AA*CC>=h*h and BB*CC>=h*h
assert abs2(base+Y*(AA-I*h))>=X*X*abs2(BB-I*h)
assert abs2(base+X*(BB-I*h))>=Y*Y*abs2(AA-I*h)
old=s.Poly(abs2((AA-I*w)*(BB-I*w)*(CC-I*w)+X*(BB-I*w)+Y*(AA-I*w)),w)
assert old.nth(4)>0 and old.eval(h)>old.eval(0)
old_eta=R(999,1000)*R(999,10)*X*Y/old.eval(h)
a=gamma/8; b=X/2; c=Y/2; bb=a*ie+b; cc=a*io+c; dd=a*ie*io+b*io+c*ie
uc=s.sqrt(dd*bb/(a*cc)); vc=s.sqrt(dd*cc/(a*bb)); center_opt=X*Y/(4*(s.sqrt(a*dd)+s.sqrt(bb*cc))**2)
x=s.symbols('x',real=True); K=s.diag(q[0]+ie,q[1]+io,gamma); O=R(5000); G=s.Matrix([[0,0,R(3,20)],[0,0,R(3,2)],[R(3,20),R(3,2),0]])
M=K/2+I*G-I*x*s.eye(3); M6=M.row_join(I*G).col_join((-I*G).row_join(K/2-I*G-I*(2*O+x)*s.eye(3)))
def det(M):
    return s.Poly(s.interpolate([(j,M.subs(x,j).det(method='domain-ge')) for j in range(M.rows+1)],x),x)
def sq(p):return s.Poly(abs2(p.as_expr()),x)
def local_lower(p,mid,rad):
    coeff=[sum(p.nth(j)*s.binomial(j,k)*mid**(j-k) for j in range(k,p.degree()+1)) for k in range(p.degree()+1)]
    return coeff[0]-sum(abs(coeff[k])*rad**k for k in range(1,len(coeff)))
def certify_full(row):
    den0=det(M6); den=sq(den0); cof=[(-1)**(j+row)*det(M6.minor_submatrix(j,row)) for j in range(6)]; Q=[sq(p) for p in cof]; kout=q[row]
    num=q[0]*q[1]*Q[1-row]; noise=kout*(ie*Q[0]+gamma*Q[2])/10
    if row==0: noise+=sq(den0-q[0]*cof[0])/10
    noise+=kout*(R(11,10)*K[0,0]*Q[3]+K[1,1]*Q[4]+R(11,10)*gamma*Q[5])
    cells=16; rad=h/cells; bounds=[]
    for k in range(cells):
        mid=-h+(2*k+1)*rad
        def lo(p):return local_lower(p,mid,rad)
        dl=lo(den); assert dl>0
        def ratio(p):
            z=p.eval(mid)/den.eval(mid); r=p-z*den
            return z+min(R(0),lo(r))/dl,z+max(R(0),-lo(-r))/dl
        aa,bb=ratio(num); _,cc=ratio(noise); bounds.append((aa,bb,cc))
    lo=min(aa for aa,bb,cc in bounds); hi=max(bb for aa,bb,cc in bounds); nu=max(cc for aa,bb,cc in bounds)
    scale=10**8; lo=R(s.floor(lo*scale),scale);hi=R(s.ceiling(hi*scale),scale);nu=R(s.ceiling(nu*scale),scale)
    assert hi<1 and lo>R(99,100)
    return {'eta_lower':float(lo),'eta_upper':float(hi),'noise_upper':float(nu),'eta_lower_exact':str(lo),'eta_upper_exact':str(hi),'noise_upper_exact':str(nu),'center_eta':float(num.eval(0)/den.eval(0))}
full=certify_full(1); rev=certify_full(0)
assert O**2>4*(X+Y)
def ent(n):return (n+1)*math.log2(n+1)-n*math.log2(n) if n>0 else 0.
def cap(eta,n,E):
    aa=E+.5; bb=eta*E+n+.5; cc=math.sqrt(eta*E*(E+1)); d=math.sqrt((aa+bb)**2-4*cc*cc)
    pp=max(0,(d+aa-bb-1)/2); mm=max(0,(d-aa+bb-1)/2)
    low=max(0,ent(eta*E+n)-ent(pp)-ent(mm)); t=eta-n; amp=eta/t; t0=eta/(1+n); E1=amp*E+amp-1
    pure=lambda tt,ee:max(0,ent(tt*ee)-ent((1-tt)*ee)) if tt>.5 else 0.
    return {'E':E,'lower':low,'upper_reference_channel_only':min(pure(t,E1),pure(t0,E))}
metrics={k:[cap(r['eta_lower'],r['noise_upper'],E) for E in [1,10,100]] for k,r in [('forward',full),('reverse',rev)]}
def upper_sqrt(t,scale=10**12):
    n=s.ceiling(t*scale**2); k=math.isqrt(int(n)); k+=int(k*k<int(n)); return R(k,scale)
aq=(q[0]+ie)/2;bq=(q[1]+io)/2;cq=C
au=upper_sqrt(aq*aq+h*h);bu=upper_sqrt(bq*bq+h*h);cu=upper_sqrt(cq*cq+h*h)
ea=eb=R(1,10000); ec=R(1,10000)+R(1,200000)
rel=R(1,1000); ex=X*(2*rel+rel*rel); ey=Y*(2*rel+rel*rel)
derr=ea*(bu+eb)*(cu+ec)+au*eb*(cu+ec)+au*bu*ec+ex*(bu+eb)+X*eb+ey*(au+ea)+Y*ea
nom=upper_sqrt(poly.eval(h)); robust=q[0]*q[1]*X*Y*(1-rel)**4/(nom+derr)**2
from scipy.constants import h as hp,k as kb,c as light
nu=5e9; no=light/1550e-9; npump=225; keo=float(q[1])*1e6; kto=float(q[1]+io)*1e6
Poff=hp*(no-nu)*npump*2*math.pi*(nu**2+(kto/2)**2)/keo
Pon=hp*(no-nu)*npump*2*math.pi*(kto/2)**2/keo
Pabs=hp*(no-nu)*npump*2*math.pi*float(io)*1e6
Tmax=hp*nu/(kb*math.log(11)); Tb=.02
report={'old_cap_rectangle_global_eta':float(old_eta),'global_band_external_loading':{'u_MHz_exact':str(q[0]),'v_MHz_exact':str(q[1]),'u_MHz':float(q[0]),'v_MHz':float(q[1]),'eta_lower':float(L),'eta_upper':float(U),'gap':float(U-L),'eta_lower_exact':str(L),'eta_upper_exact':str(U),'strong_convexity_m':str(m),'gradient_exact':[str(t) for t in grad]},'center_global':{'u_MHz':float(uc),'v_MHz':float(vc),'eta':float(center_opt)},'full_forward':full,'full_reverse':rev,'finite_energy_capacity':metrics,'robust_passive_eta_lower':float(robust),'robust_passive_eta_exact':str(robust),'pump':{'detuned_W':Poff,'resonant_W':Pon,'ratio':Poff/Pon,'internal_loss_W_if_all_absorbed':Pabs,'bath_temperature_max_K':Tmax,'thermal_conductance_min_W_per_K':Pabs/(Tmax-Tb)}}
# Nominal 1D constitutive reference; not a device eigenmode certificate.
from scipy.constants import hbar,epsilon_0
rho=3260.; ce=395e9; ep=1.55; eps=9.5*epsilon_0; cd=ce+ep**2/eps; Om=2*math.pi*nu
thick=math.pi*math.sqrt(cd/rho)/Om; area=1e-12; Cp=eps*area/thick; Ct=1/(50*Om); f=Cp/Ct
mass=rho*area*thick/2; xz=math.sqrt(hbar/(2*mass*Om)); qz=math.sqrt(hbar*Ct*Om/2)
gref=2*f*ep/eps*xz*qz/hbar/(2*math.pi)
report['AlN_1D_reference']={'thickness_m':thick,'mass_kg':mass,'Cp_F':Cp,'Ct_F':Ct,'charge_fraction':f,'x_zpf_m':xz,'projected_bare_G_Hz':gref,'uniform_ring_g0_Hz':no*xz/1e-4,'target_equiv_length_m':no*xz/1e5,'scope':'ideal reference, not calibrated 3D cryogenic device'}
report['isolated_nonlinear']={'Kerr_Hz':1e5**2/nu,'max_displacement_per_photon':2e5/nu,'phase_upper_rad_per_n2_at_100us':(1e5/nu)**2*(Om*1e-4+1)}
report['fidelity_lower_E1']={k:r['eta_lower']/(1+r['noise_upper'])**3 for k,r in [('forward',full),('reverse',rev)]}
# Plot is a floating diagnostic; exact certificates above are authoritative.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
freq=np.linspace(-.015,.015,1001)
fig,ax=plt.subplots(figsize=(7,3.6),layout='constrained')
for tag,kk,uu,vv in [('R01',np.diag([1.,100.,.0001]),.999,99.9),('R02',np.diag([float(q[0]+ie),float(q[1]+io),.0001]),float(q[0]),float(q[1]))]:
    gg=np.array(G,float); eye=np.eye(3); vals=[]
    for w0 in freq:
        d=kk/2+1j*gg-1j*w0*eye
        d6=np.block([[d,1j*gg],[-1j*gg,kk/2-1j*gg-1j*(2*float(O)+w0)*eye]])
        vals.append(uu*vv*abs(np.linalg.inv(d6)[1,0])**2)
    ax.plot(freq*1000, np.array(vals)*100,label=tag+' doubled model')
ax.axvspan(-5,5,alpha=.12,label='10 kHz certified band'); ax.set(xlabel='Detuning (kHz)',ylabel='Photon transfer (%)'); ax.grid(alpha=.25); ax.legend(); fig.savefig(P/'r02_response.pdf'); plt.close(fig)
(P/'results_r02.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
