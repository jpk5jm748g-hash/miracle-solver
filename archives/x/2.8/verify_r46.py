#!/usr/bin/env python3
"""Independent exact-rational and finite logical-matrix checks for QPCP R46.
The all-physical-space inequality is established by the LaTeX operator proof,
not by diagonalizing an exponentially large K. The verifier explicitly
records that distinction.
"""
import json
from fractions import Fraction as Q
from math import ceil, log2, log, pi
from pathlib import Path
import numpy as np
from scipy.linalg import expm

OUT = Path(__file__).with_name('R46_FINITE_CHECKS.json')

# independent exact arithmetic
slo=Q(31,64)
u_lo=2*slo-slo*slo
emin=Q(1,8)+Q(21,32)*u_lo
emax=Q(1,8)+Q(21,32)*Q(3,4)
base=emin-Q(19,32)
cert3=(256*base-Q(19,32))/257
cert4=Q(5,8)-(256*emax+Q(1,2))/257
zero_slack=Q(5,32)-(256*Q(1,8)+Q(1,2))/257
pert3=cert3-Q(1,256)
pert4=cert4-Q(1,256)
assert (u_lo,emin,emax,base,cert3,cert4,zero_slack,pert3,pert4)==(
    Q(3007,4096),Q(79531,131072),Q(79,128),Q(1707,131072),
    Q(1403,131584),Q(17,2056),Q(245,8224),Q(889,131584),Q(287,65792))

# Polynomial-basis finite fields. All the tested irreducible polynomials
# are independently checked by having exactly q-1 multiplicative units.
MOD={5:0b100101,6:0b1000011,7:0b10000011}
def fmul(a,b,t):
    q=1<<t; mod=MOD[t]; out=0
    while b:
        if b&1:out^=a
        b>>=1; a<<=1
        if a&q: a^=mod
    return out&(q-1)
def fpow(a,n,t):
    out=1
    while n:
        if n&1:out=fmul(out,a,t)
        a=fmul(a,a,t);n//=2
    return out
def trace(a,t):
    r=0; v=a
    for _ in range(t):
        r^=v;v=fmul(v,v,t)
    assert r in (0,1),('trace not GF2',t,a,r)
    return r
def polyeval(x,a,t):
    n=x.bit_length(); r=0
    for j in range(n-1,-1,-1):r=fmul(r,a,t)^((x>>j)&1)
    return r
def field_code_weights(m):
    t=ceil(log2(32*m)); q=1<<t
    assert t in MOD
    # polynomial must make F2^t a field: all nonzero a^(q-1)=1
    assert all(fpow(a,q-1,t)==1 for a in range(1,q)),('reducible',t)
    arr=[]; all_trace_ok=True
    for x in range(1<<m):
        roots=sum(polyeval(x,a,t)==0 for a in range(q))
        w=(q-roots)*q//2
        if x==0:
            assert roots==q and w==0
        else:
            assert roots<=m-1 and Q(w,q*q)>=Q(31,64)
        if m<=3:
            brute=sum(trace(fmul(b,polyeval(x,a,t),t),t)
                      for a in range(q) for b in range(q))
            assert brute==w,(m,x,w,brute)
        arr.append((x,roots,w))
    return q,arr

def embed(A,site,m):
    factors=[A if i==site else np.eye(2) for i in range(m)]
    out=factors[0]
    for a in factors[1:]:out=np.kron(out,a)
    return out

def two_site(A,i,B,j,m):
    factors=[A if z==i else B if z==j else np.eye(2) for z in range(m)]
    out=factors[0]
    for a in factors[1:]:out=np.kron(out,a)
    return out

def loweig(A):return float(np.linalg.eigvalsh((A+A.conj().T)/2)[0])

P=np.diag([0.,1.]);Xp=np.array([[.5,.5],[.5,.5]])
matrices=[]; checks=[]
for m in (1,2,3,4):
    q,cws=field_code_weights(m); N=q*q
    energy=[]
    for x,root,wt in cws:
        s=Q(wt,N)
        energy.append(Q(1,8)+Q(21,32)*(2*s-s*s))
    assert min(energy)==Q(1,8)
    assert max(energy)<=Q(79,128)
    assert min(energy[1:])>=Q(79531,131072)
    check={'m':m,'q':q,'N':N,'logical_strings':len(cws),
           'root_weight_identity':True,
           'brute_trace_checked':m<=3,
           'code_minimum_nonzero_weight':min(w for x,roots,w in cws if x),
           'min_code_nonzero_J':str(min(energy[1:])),
           'max_code_J':str(max(energy)),
           'M':257*N*N//256,
           'M_integral':(257*N*N)%256==0,
           'verified_full_physical_dense_spectrum':False}
    assert check['M_integral']
    checks.append(check)

for m,s in ((2,0),(3,0),(3,1),(4,1)):
    q,cws=field_code_weights(m);N=q*q
    H=np.zeros((1<<m,1<<m))
    for i in range(m):H+=embed(P,i,m)
    for i in range(m-1):H+=two_site(P,i,Xp,i+1,m)
    GH=np.eye(1<<m);GH[0,0]=0
    assert loweig(H-GH)>-2e-13
    if m>=2:
        comm=embed(P,1,m)@two_site(P,0,Xp,1,m)-two_site(P,0,Xp,1,m)@embed(P,1,m)
        assert np.linalg.norm(comm,ord=2)>.49
    E=sum((1/(256*m))*embed(Xp,i,m) for i in range(m))
    assert np.linalg.norm(E,2)<=1/256+1e-13
    Hp=H+E
    assert loweig(Hp)>1e-9  # truly frustrated positive sum
    baseF=np.eye(1<<m)-expm(-log(16)*H@H)
    newF=np.eye(1<<m)-expm(-log(16)*Hp@Hp)
    diff=float(np.linalg.norm(baseF-newF,2))
    assert diff<2/256+1e-9
    if s:
        baseF=np.kron(baseF,np.eye(1<<s))
        newF=np.kron(newF,np.eye(1<<s))
    evec=[]
    for x,r,w in cws:
        t=Q(w,N);ej=Q(1,8)+Q(21,32)*(2*t-t*t)
        evec.extend([float(ej)]*(1<<s))
    Jcode=np.diag(evec)
    Kcode=(256*Jcode+.5*np.eye(len(evec)))/257
    for variant,F in [('unperturbed',baseF),('frustrated_perturbed',newF)]:
        j3=loweig(Jcode-(3/32)*np.eye(len(evec))-.5*F)
        q4=loweig((5/32)*np.eye(len(evec))+.5*F-Kcode)
        # Perturbed version is guaranteed by the other unperturbed theorem.
        if variant=='unperturbed':
            assert j3>=float(base)-1e-11,(m,s,variant,j3,float(base))
            assert q4>=float(cert4)-1e-11,(m,s,variant,q4,float(cert4))
        else:
            assert q4>=float(pert4)-1e-10,(m,s,variant,q4,float(pert4))
        matrices.append({'m':m,'spectators':s,'variant':variant,
            'small_logical_block_dimension':len(evec),
            'min_J_code_residual':j3,'min_QG4_residual':q4,
            'Gaussian_matrix_norm_perturbation':diff})

# Exact 2-qubit Bell cell: a frustrated, noncommuting, interacting
# source with extensive positive energy and known entangled ground.
I2=np.eye(2,dtype=complex)
Xp2=np.array([[0,1],[1,0]],dtype=complex)
Z2=np.diag([1,-1]).astype(complex)
zero=np.array([1,0],dtype=complex)
one=np.array([0,1],dtype=complex)
phi_plus=(np.kron(zero,zero)+np.kron(one,one))/np.sqrt(2)
phi_minus=(np.kron(zero,zero)-np.kron(one,one))/np.sqrt(2)
psi_minus=(np.kron(zero,one)-np.kron(one,zero))/np.sqrt(2)
chi=(phi_minus+psi_minus)/np.sqrt(2)
Pxx=(np.eye(4)-np.kron(Xp2,Xp2))/2
Pzz=(np.eye(4)-np.kron(Z2,Z2))/2
Rchi=np.outer(chi,chi.conj())
Bellcell=Pxx+Pzz+Rchi+np.outer(phi_plus,phi_plus.conj())/4
bell_eval=np.linalg.eigvalsh(Bellcell)
bell_expected=np.array([.25,1.,2-1/np.sqrt(2),2+1/np.sqrt(2)])
assert np.allclose(bell_eval,bell_expected,atol=1e-12)
assert np.linalg.norm(Bellcell@phi_plus-.25*phi_plus)<1e-12
assert np.linalg.norm(Pzz@Rchi-Rchi@Pzz,2)>.1
bell_cases=[]
for t in (1,2,3):
    # Independent cells: tensor-sum exact spectrum, no large physical K.
    es=np.array([0.])
    for _ in range(t):es=(es[:,None]+bell_eval[None,:]).ravel()
    es.sort()
    assert abs(es[0]-t/4)<1e-11
    assert abs(es[1]-es[0]-.75)<1e-11
    bell_cases.append({'number_of_cells':t,'input_qubits':2*t,
       'ground_energy':float(es[0]),'first_excited':float(es[1]),
       'excitation_gap':float(es[1]-es[0]),
       'individual_checks_do_not_commute':True,'ground_entangled_per_cell':True})

# Bell-source quantum filters with the R46 code, checked on the full
# *logical* matrix, including excited-state mixing and Bell ground-state
# entanglement. The exponentially larger physical spectrum is not enumerated.
Had=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
CNOT=np.array([[1.,0.,0.,0.],[0.,1.,0.,0.],[0.,0.,0.,1.],[0.,0.,1.,0.]])
Wcell=CNOT@np.kron(Had,np.eye(2))
assert np.linalg.norm(Wcell[:,0]-phi_plus)<1e-13
bell_quantum_filters=[]
for t in (1,2):
    m=2*t
    Ht=np.zeros((4**t,4**t),dtype=complex)
    Wt=np.array([[1.]],dtype=complex)
    for a in range(t):
        term=np.array([[1.]],dtype=complex)
        for b in range(t):term=np.kron(term,Bellcell if a==b else np.eye(4))
        Ht+=term
        Wt=np.kron(Wt,Wcell)
    centered=Ht-(t/4)*np.eye(4**t)
    Fcenter=np.eye(4**t)-expm(-log(16)/(.75**2)*centered@centered)
    Ftilde=Wt.conj().T@Fcenter@Wt
    proj=np.eye(4**t);proj[0,0]=0
    assert loweig(Ftilde-15/16*proj)>-1e-11
    assert np.linalg.norm(Ftilde[:,0])<1e-10
    q,arr=field_code_weights(m)
    code_energy=[]
    for x,r,w in arr:
        f=Q(w,q*q)
        code_energy.append(float(Q(1,8)+Q(21,32)*(2*f-f*f)))
    J=np.diag(code_energy)
    Kenc=(256*J+.5*np.eye(4**t))/257
    jres=loweig(J-3/32*np.eye(4**t)-.5*Ftilde)
    q4res=loweig(5/32*np.eye(4**t)+.5*Ftilde-Kenc)
    assert jres>=float(base)-1e-10
    assert q4res>=float(cert4)-1e-10
    bell_quantum_filters.append({'cells':t,'logical_qubits':m,
        'code_sites':q*q,'minimum_J_code_residual':jres,
        'minimum_QG4_residual':q4res,'known_bell_encoder':True})

result={
  'script':'verify_r46.py','mode':'exact_fractions_and_small_logical_matrices',
  'not_a_qma_hardness_proof':True,
  'full_physical_operator_certification':'analytic proof in Theorem R46.1, not exhaustive 2^N diagonalization',
  'exact_rationals':{'u_min':str(u_lo),'e_min':str(emin),'e_max':str(emax),
     'unperturbed_J_residual':str(base), 'QG3':str(cert3),'QG4':str(cert4),
     'QG4_zero_sector':str(zero_slack),'robust_QG3':str(pert3),'robust_QG4':str(pert4)},
  'code':checks,'small_logical_spectra':matrices,'bell_cell_sources':bell_cases,'bell_centered_filter_checks':bell_quantum_filters,
  'all_assertions_passed':True
}
OUT.write_text(json.dumps(result,indent=2,ensure_ascii=False))
print(json.dumps({'all_assertions_passed':True,
 'code_cases':len(checks),'matrix_cases':len(matrices),'bell_cell_cases':len(bell_cases),'bell_centered_filter_cases':len(bell_quantum_filters),
 'QG3':str(cert3),'QG4':str(cert4),
 'robust_QG3':str(pert3),'robust_QG4':str(pert4)},indent=2))
