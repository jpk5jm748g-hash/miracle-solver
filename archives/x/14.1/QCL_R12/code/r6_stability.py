"""Exact local Lyapunov certificates of a dynamic reduced THz model.
All frozen floating-point constants are rationalized; heat capacity and interpolation are model choices.
State: three independent probabilities, stimulated rate / ps^-1, scaled lattice temperature.
No spatial PDE or physical global-stability certificate.
"""
import json, numpy as np, sympy as S
from scipy.linalg import solve_continuous_lyapunov
from scipy.constants import c,e,h
from r3 import D,CFG
from r4_thermal_design import guide
R=lambda x:S.Rational(str(float(x)))

def Qj(rows):
    Q=S.zeros(4);j=S.zeros(1,4)
    for a,b,d,g,lf,lb,rf,rb in rows:
        a,b,d=int(a),int(b),int(d);fw=R(lf)+R(rf);bw=R(lb)+R(rb)
        Q[b,a]+=fw;Q[a,a]-=fw;Q[a,b]+=bw;Q[b,b]-=bw;j[0,a]+=d*fw;j[0,b]-=d*bw
    return Q,j

def station(Q):
    A=Q.copy();A[-1,:]=S.ones(1,4);return A.inv()*S.Matrix([0,0,0,1])

def ldl(M):
    # Sylvester's criterion with exact LDL pivots, no floating arithmetic.
    M=M.copy();p=[]
    for i in range(M.rows):
        d=M[i,i];p.append(d)
        if d<=0:return p
        for j in range(i+1,M.rows):
            for k in range(j,M.rows):
                M[j,k]-=M[i,j]*M[i,k]/d;M[k,j]=M[j,k]
    return p

def build(T):
    v=json.loads((D/'r3_opt_cases.json').read_text());v0=v[1];a,b=v0['chosen']['a'],v0['chosen']['b'];E=R(v0['chosen']['gap_eV']);Evec=S.Matrix([R(x) for x in v0['energies_eV']]);sig=R(v0['chosen']['sigma']);lp=R(27.09e-9);ns=R(4.5e14);N=171;w=100e-6;x=R(27.6);th=N*lp;vp=R(CFG['THz']['field']*sum(CFG['THz']['th']));Rs=R(4.5e-8);Vc=S.Rational(1,2);C=ns*sig/(lp*100);vg=R(c/3.6/1e12);ai=R(float(guide(w,float(th),float(E)*e/h)));loss=ai+x;K=S.zeros(4);K[b,a]=K[a,b]=1;K[a,a]=K[b,b]=-1;d=S.zeros(1,4);d[0,a]=1;d[0,b]=-1
    v1,v2=next((u,vv) for u,vv in zip(v[:-1],v[1:]) if u['T_K']<T<vv['T_K']);q1,j1=Qj(v1['edge_table']);q2,j2=Qj(v2['edge_table']);span=R(v2['T_K']-v1['T_K']);qt=(q2-q1)/span;jt=(j2-j1)/span;Q=q1+(T-R(v1['T_K']))*qt;j=j1+(T-R(v1['T_K']))*jt
    p0=station(Q);p1=station(Q+K);d0=(d*p0)[0];kappa=d0/(d*p1)[0]-1;st=(d0*C/loss-1)/kappa;assert st>0 and kappa>0;p=station(Q+st*K);assert all(x>0 for x in p) and (d*p)[0]*C==loss
    Jfac=R(e)*ns*10**12;J=Jfac*(j*p)[0];assert J>0;Pin=J*(N*vp+Vc+Rs*J);Kg=R(e)*E*th/(vg*sig);Pout=Kg*vg*100*x*st*10**12;H=Pin-Pout;Rarea=(T-77)/H;CA=th*10**6;Rlo=th/48+S.Rational(1,200000000);Rhi=th/24+S.Rational(1,20000000)
    if not Rlo<=Rarea<=Rhi:return dict(T_K=T,within_thermal_range=False,R_area=float(Rarea),R_range=[float(Rlo),float(Rhi)])
    L=S.Matrix([[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]])
    fullp=(Q+st*K)*L;As=S.zeros(1,5);As[:,:3]=vg*100*C*st*d*L;Ap=S.zeros(4,5);Ap[:,:3]=fullp;Ap[:,3]=K*p;Ap[:,4]=100*qt*p;A=Ap[:3,:].col_join(As).col_join(S.zeros(1,5));Jder=S.zeros(1,5);Jder[:,:3]=Jfac*j*L;Jder[0,4]=100*Jfac*(jt*p)[0];Poutder=S.zeros(1,5);Poutder[0,3]=Kg*vg*100*x*10**12;cond=S.zeros(1,5);cond[0,4]=100/Rarea
    A[4,:]=((N*vp+Vc+2*Rs*J)*Jder-Poutder-10**12*(R(e)*N*ns*Evec.T*Ap+Kg*As)-cond)/(100*CA*10**12)
    Af=np.array(A,float);eig=np.linalg.eigvals(Af);Pnum=solve_continuous_lyapunov(Af.T,-np.diag([1.,1.,1.,1.,1e-7]));Pnum=(Pnum+Pnum.T)/2;P=S.Matrix(5,5,lambda i,j:R(Pnum[i,j]));B=-(A.T*P+P*A);pp=ldl(P);bb=ldl(B);ok=len(pp)==len(bb)==5 and min(pp)>0 and min(bb)>0
    assert ok,([float(x) for x in pp],[float(x) for x in bb],eig)
    # rate lower bound via B >= bI, P <= pI using Gershgorin when available
    bs=min(B[i,i]-sum(abs(B[i,j]) for j in range(5) if j!=i) for i in range(5));ps=max(sum(abs(P[i,j]) for j in range(5)) for i in range(5));rate=bs/ps/2
    return dict(T_K=T,within_thermal_range=True,R_area=float(Rarea),R_range=[float(Rlo),float(Rhi)],stim_ps=float(st),J_kAcm2=float(J/10**7),WPE=float(Pout/Pin),heat_Wm2=float(H),thermal_capacity_Jm2K=float(CA),alpha_i_cm=float(ai),alpha_out_cm=float(x),min_p=float(min(p)),max_eigen_real_per_ps=float(max(eig.real)),eigenvalues_per_ps=[[float(z.real),float(z.imag)] for z in eig],P_LDL=[float(x) for x in pp],negative_lyap_LDL=[float(x) for x in bb],norm_decay_lower_per_ps=float(rate),A_exact=[[str(x) for x in row] for row in A.tolist()],P_exact=[[str(x) for x in row] for row in P.tolist()],R_area_exact=str(Rarea),equilibrium_p_exact=[str(x) for x in p],equilibrium_s_exact=str(st),certified=True)
if __name__=='__main__':
    rows=[build(T) for T in [110,120,130,140,160,170]]
    (D/'r6_stability.json').write_text(json.dumps(rows,indent=2));print([{k:v for k,v in r.items() if not k.endswith('_exact')} for r in rows],flush=True)
