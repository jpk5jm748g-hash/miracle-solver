"""Local V5 cross-checks. Proofs in manuscript; no external solver claimed."""
from fractions import Fraction as F
from pathlib import Path
import math, json, csv, platform
import numpy as np
from scipy.constants import h,k,c
BASE=Path(__file__).resolve().parents[1]
# Exact rational checks of symmetrization: a*b = r^2.
count=0
for r in map(F,(1,2,3,5,10)):
 for ratio in [F(1,2),F(2,3),F(1),F(3,2),F(2)]:
  a,b=r*ratio,r/ratio; i=F(1,10)
  assert a>i and b>i
  for j in (F(1,2),F(2),F(5)):
   for x in (F(0),F(1),F(25),F(100)):
    na=4*(a-i)*(b-i)*j*j; ns=4*(r-i)**2*j*j
    da=(a*b+j*j-x)**2+(a+b)**2*x; ds=(r*r+j*j-x)**2+4*r*r*x
    assert na*ds<=ns*da; count+=1

def eta_cap(C):
 s=math.sqrt(1+C); return C/(s+1)**2

def frontier(eta,C,nm,no):
 B=C*(1-eta)-2*eta; D=B*B-4*(C+1)*eta*eta
 assert B>0 and D>=-1e-8
 s=math.sqrt(max(0,D)); lo=2*eta*eta/(B+s); hi=(B+s)/(2*(C+1))
 x0=eta*math.sqrt(no/(C*nm+no)) if no>0 else lo
 x=min(hi,max(lo,x0)); y=(eta+x)**2/(C*x)
 return x,y,nm*x+no*y,lo,hi

def direct_construct(eta,im,io,J,nm,no):
 C=J**2/(im*io); x,y,N,lo,hi=frontier(eta,C,nm,no)
 a=im*(1+eta/x); A=io+J**2/a
 # y=4 io e/(e+A)^2 with e=b-io. Choose low external-coupling root.
 b=io+(y*A*A)/(2*io-y*A+2*math.sqrt(max(0,io*(io-y*A))))
 # full ports: input, output, intrinsic m, intrinsic o
 L=np.array([[math.sqrt(2*(a-im)),0,math.sqrt(2*im),0],[0,math.sqrt(2*(b-io)),0,math.sqrt(2*io)]])
 H=np.array([[0,J],[J,0]])
 S=np.eye(4)-L.T@np.linalg.solve(L@L.T/2+1j*H,L)
 actual=abs(S[1,0])**2; xm=abs(S[1,2])**2; yo=abs(S[1,3])**2
 err=max(abs(actual-eta),abs(xm-x),abs(yo-y),np.linalg.norm(S.conj().T@S-np.eye(4),ord=2))
 assert err<2e-8,(err,eta,C,x,y,a,b)
 return dict(eta=eta,C=C,microwave_noise_occupation=nm,optical_noise_occupation=no,L_m=x,L_o=y,output_noise=N,input_referred_noise=N/eta,a_m=a,a_o=b,certificate_residual=err)

rng=np.random.default_rng(20261130)
worst=0.0
# Random passive multimode networks. At each sample verify the CUT in both directions.
for z in range(300):
 m,o=int(rng.integers(1,5)),int(rng.integers(1,5)); n=m+o
 im,io=rng.uniform(.1,1.,2)
 A=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)); A=(A+A.conj().T)/2
 B=rng.normal(size=(o,o))+1j*rng.normal(size=(o,o)); B=(B+B.conj().T)/2
 K=rng.normal(size=(m,o))+1j*rng.normal(size=(m,o)); J=np.linalg.norm(K,2)
 H=np.block([[A,K],[K.conj().T,B]])
 L=np.zeros((n,n+2),complex); L[0,0]=rng.uniform(.1,3); L[m,1]=rng.uniform(.1,3)
 L[:,2:]=np.diag(np.sqrt(2*np.r_[np.repeat(im,m),np.repeat(io,o)]))
 w=rng.uniform(-2,2); S=np.eye(n+2)-L.conj().T@np.linalg.solve(L@L.conj().T/2+1j*(H-w*np.eye(n)),L)
 eta=abs(S[1,0])**2; C=J*J/(im*io)
 xm=sum(abs(S[1,2:2+m])**2); yo=sum(abs(S[1,2+m:])**2)
 assert eta<=eta_cap(C)+1e-12
 assert (eta+xm)**2<=C*xm*yo+1e-12
 assert eta+xm+yo<=1+1e-12
 if eta>1e-12:
  nm,no=.1,.04; xx,yy,N,_,_=frontier(eta,C,nm,no)
  assert nm*xm+no*yo>=N-1e-12
 worst=max(worst,np.linalg.norm(S.conj().T@S-np.eye(n+2),ord=2))

nm=1/math.expm1(h*5e9/(k*.1)); J=20.; im=io=.1; C=J*J/(im*io)
rows=[direct_construct(e,im,io,J,nm,0) for e in (.95,.98,.9896164)]
# Independently verify nonzero optical bath cases and unequal intrinsic losses.
extra=[direct_construct(eta_cap(25)*f,.2,.8,2.,nm,no) for f in (.1,.5,.9,.999) for no in (0.,.05,.5)]
# Literature benchmark: Axline et al. arXiv:2606.12726, Table B.1.
# Q_m=1100 is an optimistic common comparison assumption, NOT per-device measured value.
# Red/blue intrinsic linewidths treated as pump/signal; all pump loss deposited cold.
records=[(1,1130,5.538,203,138,1560.70),(2,480,5.285,217,254,1562.74),(3,280,4.873,164,194,1562.00),(4,1150,5.140,359,201,1560.77),(5,54,4.961,290,286,1560.92),(6,150,4.985,235,342,1560.96)]
material=[]
P=1e-7; target=.99
for d,g0,fm,kr,kb,lam in records:
 fp=c/(lam*1e-9); i_m=fm*1e9/(2*1100); i_o=kb*1e6/2
 Pper=h*fp*2*math.pi*kr*1e6; J_hz=g0*math.sqrt(P/Pper); C0=J_hz**2/(i_m*i_o)
 Jr=math.sqrt(4*target*i_m*i_o)/(1-target)
 material.append(dict(device=d,g0_Hz=g0,fm_GHz=fm,pump_intrinsic_MHz=kr,signal_intrinsic_MHz=kb,pump_wavelength_nm=lam,assumed_Qm=1100,cold_budget_W=P,cut_C=C0,center_cap=eta_cap(C0),required_coupling_Hz_99=Jr,required_cold_W_99=Pper*(Jr/g0)**2,required_g0_Hz_99_at_100nW=Jr*math.sqrt(Pper/P)))
# V4 targets: linewidth 0.2 MHz at 5 GHz and 1550 nm.
fp=c/1550e-9-5e9; per=h*fp*2*math.pi*.2e6
requirements=[]
for e in (.95,.98,.99,.999,.9999):
 jr=2*math.sqrt(e)*.1e6/(1-e)
 requirements.append(dict(eta=e,required_J_Hz=jr,required_cold_W_at_g0_1kHz=per*(jr/1e3)**2,required_g0_Hz_at_100nW=jr*math.sqrt(per/1e-7)))
res=dict(version='V5',classification='local theorem cross-check, exact rational identities and floating point; not external or measured',exact_rational_checks=count,random_networks=300,max_scattering_residual=worst,max_constructive_residual=max(r['certificate_residual'] for r in rows+extra),center_caps=[dict(J_MHz=j,eta_cap=eta_cap((j/.1)**2)) for j in [1,5,10,15,20]],noise_frontier=rows,asymmetric_examples=extra,material_comparison=material,resource_requirements=requirements,V4_optical_intrinsic_Q=(c/1550e-9)/(.2e6),V4_microwave_intrinsic_Q=5e9/.2e6,V4_waveguide_loss_dB_cm=10/math.log(10)*2*math.pi*.2e6/(c/2.2)/100,environment=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()))
(BASE/'data/results_v5.json').write_text(json.dumps(res,indent=2)+'\n')
with (BASE/'data/tflt_literature_scenario_v5.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=material[0].keys()); w.writeheader(); w.writerows(material)
print(json.dumps({k:res[k] for k in ['exact_rational_checks','random_networks','max_scattering_residual','max_constructive_residual','center_caps','noise_frontier','material_comparison','resource_requirements','V4_optical_intrinsic_Q','V4_microwave_intrinsic_Q','V4_waveguide_loss_dB_cm']},indent=2))
