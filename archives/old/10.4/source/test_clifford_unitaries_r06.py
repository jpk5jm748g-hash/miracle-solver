#!/usr/bin/env python3
"""Independent complex-matrix cross-check of R06 symplectic Clifford rules.
Also verifies that each ideal flagged extractor is QND on a projected codeword.
"""
import itertools
from math import sqrt
import numpy as np
from pathlib import Path
from certify_r06 import PAULI,GSTR,from_string,conj,make_check
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
H=np.array([[1,1],[1,-1]],complex)/sqrt(2)
P={'I':I,'X':X,'Y':Y,'Z':Z}
count=0
# qubit 0 = least-significant tensor factor, qubit 1 = most-significant
for g in [('H',0,-1),('H',1,-1),('CX',0,1),('CX',1,0)]:
 U=np.zeros((4,4),complex)
 for i in range(4):
  if g[0]=='H':continue
  dest=i^(((i>>g[1])&1)<<g[2])
  U[dest,i]=1
 if g[0]=='H':U=np.kron(H,I) if g[1]==1 else np.kron(I,H)
 for p0,p1 in itertools.product('IXYZ',repeat=2):
  pa=np.kron(P[p1],P[p0]);src=from_string(p0+p1)
  xx,zz=conj(src,g)
  inv={(0,0):'I',(1,0):'X',(0,1):'Z',(1,1):'Y'}
  tq=[inv[((xx>>q)&1,(zz>>q)&1)] for q in range(2)]
  pb=np.kron(P[tq[1]],P[tq[0]])
  overlap=abs(np.trace(pb.conj().T@(U@pa@U.conj().T)))/4
  assert abs(overlap-1)<1e-13,(g,p0,p1,tq,overlap)
  count+=1

# Check controlled-Z = H_target CX H_target exactly.
Ucz=np.diag([1,1,1,-1]);Ucx=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
calc=np.kron(I,H)@Ucx@np.kron(I,H)
assert np.allclose(calc,Ucz,atol=1e-14)
count+=1

# Independent 32-dimensional code-state projection and 256-dimensional
# statevector update check of four no-fault gadget circuits.
vec=np.zeros(32,complex);vec[0]=1
for g in GSTR:
 actions=[]
 for i,p in enumerate(g):
  actions.append(P[p])
 Gm=actions[4]
 for i in range(3,-1,-1):Gm=np.kron(Gm,actions[i])
 vec=(vec+Gm@vec)/2
vec/=np.linalg.norm(vec)
# encode |+> at bit5 with flags bit6=bit7=0
start=np.zeros(256,complex)
for i,x in enumerate(vec):
 start[i]+=x/sqrt(2);start[i+(1<<5)]+=x/sqrt(2)

def apply_gate(state,g):
 typ,c,t=g
 out=state.copy()
 if typ=='H':
  for i in range(256):
   if not ((i>>c)&1):
    j=i|(1<<c)
    a,b=state[i],state[j]
    out[i]=(a+b)/sqrt(2);out[j]=(a-b)/sqrt(2)
 elif typ=='CX':
  for i in range(256):
   j=i^(((i>>c)&1)<<t)
   out[j]=state[i]
 else:raise ValueError(g)
 return out

for j in range(4):
 state=start.copy()
 gates,_=make_check(j)
 for gate in gates:state=apply_gate(state,gate)
 assert np.linalg.norm(state-start)<2e-13,(j,np.linalg.norm(state-start))
 count+=1
print(f'R06 {count} independent exact-matrix Clifford and codespace-statevector checks passed.')
(Path(__file__).parent.parent/'data'/'TEST_CLIFFORD_UNITARIES_R06.txt').write_text(f'{count} independent exact-matrix checks passed.\n')
# Native XX -> CZ -> CX identities used by the physical trapped-ion front end.
Rz=np.diag([np.exp(-1j*np.pi/4),np.exp(1j*np.pi/4)])
Uxx_pos=np.cos(np.pi/4)*np.eye(4)+1j*np.sin(np.pi/4)*np.kron(X,X)
ucZ=np.exp(1j*np.pi/4)*np.kron(Rz,Rz)@np.kron(H,H)@Uxx_pos@np.kron(H,H)
assert np.allclose(ucZ,Ucz,atol=1e-13)
assert np.allclose(np.kron(I,H)@ucZ@np.kron(I,H),Ucx,atol=1e-13)
print('Trapped-ion native XX to CZ/CX exact 4x4 decomposition passed.')
# Independently verify exact native S and XX+ symplectic conjugation for all
# two-ion Paulis and the seven-pulse time-ordered CX compilation.
check_count=0
for gate in [('S',0,-1),('S',1,-1),('XXP',0,1)]:
    if gate[0]=='S':
        U=np.kron(I,Rz) if gate[1]==0 else np.kron(Rz,I)
    else:U=Uxx_pos
    for p0,p1 in itertools.product('IXYZ',repeat=2):
        initial=np.kron(P[p1],P[p0])
        xx,zz=conj(from_string(p0+p1),gate)
        rev={(0,0):'I',(1,0):'X',(0,1):'Z',(1,1):'Y'}
        after=np.kron(P[rev[((xx>>1)&1,(zz>>1)&1)]],P[rev[((xx>>0)&1,(zz>>0)&1)]])
        overlap=abs(np.trace(after.conj().T@(U@initial@U.conj().T)))/4
        assert abs(overlap-1)<2e-13,(gate,p0,p1,overlap)
        check_count+=1
native=[('H',0,-1),('XXP',0,1),('H',0,-1),('H',1,-1),('S',0,-1),('S',1,-1),('H',1,-1)]
U=np.eye(4,dtype=complex)
for kind,c,t in native:
    if kind=='H':M=np.kron(I,H) if c==0 else np.kron(H,I)
    elif kind=='S':M=np.kron(I,Rz) if c==0 else np.kron(Rz,I)
    else:M=Uxx_pos
    U=M@U
phase=U[0,0]
Ucx_01=np.zeros((4,4),complex)
for basis in range(4):
    Ucx_01[basis^(((basis>>0)&1)<<1),basis]=1
assert np.allclose(U/phase,Ucx_01,atol=2e-13)
print(f'{check_count} extra native-Pauli conjugation checks and seven-pulse CX identity passed.')
(Path(__file__).parent.parent/'data'/'TEST_CLIFFORD_UNITARIES_R06.txt').write_text(f'{count} standard + {check_count} native Pauli matrix checks + seven-pulse CX identity passed.\n')
