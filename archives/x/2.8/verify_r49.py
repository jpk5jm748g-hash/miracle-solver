#!/usr/bin/env python3
"""R49 independent finite symbolic and GF(2) checks; not a substitute for universal proofs."""
import json, hashlib
from fractions import Fraction
import sympy as sp
from pathlib import Path

I=sp.eye(2)
Z=sp.diag(1,-1)
X=sp.Matrix([[0,1],[1,0]])
P=(I-Z)/2
f=sp.Rational(15,16)
a=sp.Rational(1,8)
qg3=sp.Rational(3,32)
qg4=sp.Rational(5,32)
g0=a*I+f/2*P
g1=a*I+f/2*P+sp.Rational(1,64)*X
Kbar=(g0+g1)/2
R3=Kbar-qg3*I-f/2*P
R4=qg4*I+f/2*P-Kbar
assert R3==sp.Rational(1,32)*I+sp.Rational(1,128)*X
assert R4==sp.Rational(1,32)*I-sp.Rational(1,128)*X
assert min(R3.eigenvals().keys())==sp.Rational(3,128)
assert min(R4.eigenvals().keys())==sp.Rational(3,128)
assert g0*g1!=g1*g0
assert all(float(ev)>0 and float(ev)<1 for gm in (g0,g1) for ev in gm.eigenvals().keys())
ground=sp.simplify(a+f/4-sp.sqrt((f/4)**2+sp.Rational(1,128**2)))
assert ground==min(Kbar.eigenvals().keys())

# General ideal P/Q algebra, with arbitrary positive logical filter, nontrivial code complement.
# Physical basis (logical state index x, flag b) - encode x into b=1.
V=sp.Matrix([[0,0],[1,0],[0,0],[0,1]])
assert V.T*V==I
Pcode=V*V.T
Q=sp.eye(4)-Pcode
F=sp.Matrix([[sp.Rational(1,8),sp.Rational(1,16)],
             [sp.Rational(1,16),sp.Rational(3,4)]])
assert all(x>=0 and x<=1 for x in [float(ev) for ev in F.eigenvals().keys()])
tau=sp.diag(sp.Rational(2,3),sp.Rational(1,3))
f_tau=sp.trace(tau*F)
Dstar=V*F*V.T+f_tau*Q
G=V*F*V.T+Q
Kideal=sp.Rational(1,8)*sp.eye(4)+sp.Rational(1,2)*G
res3=Kideal-sp.Rational(3,32)*sp.eye(4)-sp.Rational(1,2)*Dstar
res4=sp.Rational(5,32)*I+sp.Rational(1,2)*F-V.T*Kideal*V
assert res3==sp.Rational(1,32)*sp.eye(4)+sp.Rational(1,2)*(1-f_tau)*Q
assert res4==sp.Rational(1,32)*I
assert min([float(ev) for ev in res3.eigenvals().keys()])==float(sp.Rational(1,32))

# Copy-parity projector: n logical bits plus one flag, avoid high dimension.
# Check Pauli coefficient for all n up to 5 with exact matrices and orthogonality.
def kron_many(mats):
    return sp.kronecker_product(*mats)
copy=[]
for n in range(1,6):
    dim=2**(n+1)
    Zomega=kron_many([Z]*n+[I])
    Zflag=kron_many([I]*n+[Z])
    W=Zomega*Zflag
    Pn=(sp.eye(dim)+W)/2
    Qn=(sp.eye(dim)-W)/2
    Pf=(sp.eye(dim)-Zflag)/2
    Gn=f*Pn*Pf+Qn
    coeff=sp.trace(W*Gn)/dim
    assert coeff==-(2-f)/4== -sp.Rational(17,64)
    # Enumerate all single-site Pauli strings with at least one identity:
    # Their high-weight coefficient must vanish.
    for v in range(n+1):
        local=kron_many([I if j==v else Z for j in range(n+1)])
        assert sp.trace(W*local)==0
    copy.append({'n':n, 'G_high_weight_W_coeff':str(coeff), 'dim':dim})

# Aggregation circuit on C_L x P_L x P_L; exact GF2 column / support propagation.
def idx(x,y,z,L):return x*L*L+y*L+z
vol=[]
for L in (3,4,5,6,8):
    n=L**3
    ops=[]
    for x in range(L-1,0,-1):
        for y in range(L):
            for z in range(L):ops.append((idx(x,y,z,L),idx(x-1,y,z,L)))
    for y in range(L-1,0,-1):
        for z in range(L):ops.append((idx(0,y,z,L),idx(0,y-1,z,L)))
    for z in range(L-1,0,-1):ops.append((idx(0,0,z,L),idx(0,0,z-1,L)))
    assert len(ops)==n-1
    for u,v in ops:
        p=(u//(L*L),(u//L)%L,u%L)
        q=(v//(L*L),(v//L)%L,v%L)
        # Every gate must be nearest-neighbor in solid-torus graph.
        dx=min((p[0]-q[0])%L,(q[0]-p[0])%L)
        d=dx+abs(p[1]-q[1])+abs(p[2]-q[2])
        assert d==1, (L,p,q,d)
    # Track a complete GF(2) linear transform of n bits with n bit masks.
    masks=[1<<j for j in range(n)]
    for u,v in ops:masks[v]^=masks[u]
    assert masks[idx(0,0,0,L)]==(1<<n)-1
    upper=3*(L-1)
    lower=L//2+2*(L-1)
    assert lower<=upper
    vol.append({'L':L,'n':n,'cnot_count':len(ops),'depth_upper':upper,'depth_lower':lower,
                'root_support_bits':masks[0].bit_count(),'exact_all_input_parity':True})

# Exact one-bit NO physical escape for flag-only operator.
Konly=a*I+sp.Rational(1,2)*P
no_bound=qg3+sp.Rational(1,2)
flag_zero_energy=(sp.Matrix([[1,0]])*Konly*sp.Matrix([[1],[0]]))[0]
escape=no_bound-flag_zero_energy
assert escape==sp.Rational(15,32)

out={
  'scope':'R49 exact finite checks only; universal theorems are proved symbolically in R49_ADDITION.tex',
  'checks':{
    'two_noncommuting_one_local_positive_contractions':True,
    'qg3_margin':str(min(R3.eigenvals().keys())),
    'qg4_margin':str(min(R4.eigenvals().keys())),
    'ground_energy_density_exact':str(ground),
    'ground_energy_density_numerical':float(ground),
    'canonical_decoder_ideal_completion':True,
    'ideal_residual_min':str(sp.Rational(1,32)),
    'copy_parity_high_weight_obstruction':copy,
    'copy_parity_coefficient':str(sp.Rational(17,64)),
    'one_flag_no_sector_energy_deficit':str(escape),
    'torus_solid_torus_aggregation':vol,
  },
  'general_quantum_pcp':'NOT_CLOSED'
}
p=Path(__file__).with_name('R49_FINITE_CHECKS.json')
p.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(out,ensure_ascii=False,indent=2))
