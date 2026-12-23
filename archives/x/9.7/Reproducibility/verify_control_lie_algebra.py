#!/usr/bin/env python3
"""Reference 3-level control + 12-gate syndrome check, error certificate, symmetry rank.
No physical electrode implementation or full-continuum leakage is certified.
"""
import json, numpy as np, sys
from pathlib import Path
from scipy.linalg import expm
from scipy.constants import hbar, elementary_charge as e, epsilon_0, electron_mass as me, pi
from numpy.linalg import norm
from optimize_R43 import D,V,X,S,TARGET,gate_and_der
ROOT=Path(__file__).resolve().parent
opt=json.loads((ROOT/'control_optimization.json').read_text())
u=np.array(opt['controls'])
Uplus,der=gate_and_der(u,opt['T_dimensionless']/len(u))
Uminus,_=gate_and_der(-u,opt['T_dimensionless']/len(u))
assert np.allclose(Uminus,S@Uplus@S,atol=1e-13)
np.set_printoptions(precision=15)
# exact target branch, partner sign flip
Tplus=TARGET
Tminus=S@TARGET@S
phase=np.angle(np.trace(Tplus.conj().T@Uplus))
uerr=max(norm(Uplus*np.exp(-1j*phase)-Tplus,ord=2),norm(Uminus*np.exp(-1j*phase)-Tminus,ord=2))
assert uerr<1e-6
print('control opnorm error',uerr)
# 3-level conditional entangler in basis data [-1,0,1], ancilla |0>,|1>.
U3c=np.zeros((6,6),dtype=complex)
Uideal=np.zeros((6,6),dtype=complex)
for i in range(3):
 for j in range(3):
  U3c[2*i,2*j]=Uplus[i,j]
  U3c[2*i+1,2*j+1]=Uminus[i,j]
  Uideal[2*i,2*j]=Tplus[i,j]
  Uideal[2*i+1,2*j+1]=Tminus[i,j]
assert norm(U3c.conj().T@U3c-np.eye(6))<1e-12
# conjugations to CNOT in signed branch sgn=+1
Z=np.diag([1.,-1.]); X2=np.array([[0.,1.],[1.,0.]])
H2=(Z+X2)/np.sqrt(2)
HL=np.eye(3,dtype=complex);HL[np.ix_([1,2],[1,2])]=H2
PL=np.diag([1.,np.exp(1j*pi/4),np.exp(-1j*pi/4)])
PC=np.diag([np.exp(1j*pi/4),np.exp(-1j*pi/4)])
left=np.kron(np.eye(3),H2)@np.kron(PL,PC)@np.kron(HL,np.eye(2))
right=np.kron(HL,np.eye(2))@np.kron(np.eye(3),H2)
G=left@U3c@right
Gideal=left@Uideal@right
CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
logic=[2,3,4,5]
print('ideal CNOT norm',norm(Gideal[np.ix_(logic,logic)]-CNOT,ord=2), 'spectator cross',norm(Gideal[0:2,2:]))
# Ancilla logic check. If ideal CNOT differs by phase, identify and correct common global phase
pi_phase=np.angle(np.trace(CNOT.conj().T@Gideal[np.ix_(logic,logic)]))
G*=np.exp(-1j*pi_phase)
Gideal*=np.exp(-1j*pi_phase)
print('ideal calibrated CNOT norm',norm(Gideal[np.ix_(logic,logic)]-CNOT,ord=2))
assert norm(Gideal[np.ix_(logic,logic)]-CNOT)<1e-12

def apply_gate(state,op,target_axis):
    perm=[target_axis,6]+[j for j in range(6) if j!=target_axis]
    tmp=np.transpose(state,perm).reshape(6,-1)
    tmp=op@tmp
    tmp=tmp.reshape((3,2)+(3,)*5)
    return np.transpose(tmp,np.argsort(perm))
def apply_local(state,unitary,target_axis):
    tmp=np.tensordot(unitary,state,axes=(1,target_axis))
    return np.moveaxis(tmp,0,target_axis)

shape=(3,)*6+(2,)
init=np.zeros(shape,dtype=complex)
for i in range(8):
    coords=[]
    for j in range(3):
        v=1+((i>>j)&1);coords.extend([v,v])
    init[tuple(coords)+(0,)]=2**(-1.5)

def syndrome(gate):
 state=init.copy()
 hist=[]
 for basis in ['Z','Z','Z','X','X','X']:
  j=len(hist)%3; axes=(2*j,2*j+1)
  if basis=='X':
   for k in axes: state=apply_local(state,HL,k)
  for k in axes: state=apply_gate(state,gate,k)
  if basis=='X':
   for k in axes: state=apply_local(state,HL,k)
  pn=np.sum(abs(state)**2,axis=tuple(range(6)))
  p0=float(pn[0]);p1=float(pn[1]);hist.append({'s':basis+str(j+1),'p0_joint':p0,'p1_joint':p1})
  state[...,1]=0
 p_all=float(np.sum(abs(state)**2))
 p_good=float(np.sum(abs(state[1:3,1:3,1:3,1:3,1:3,1:3,0])**2))
 p_bell=float(abs(np.vdot(init,state))**2)
 return {'p_all_plus':p_all,'p_all_plus_no_leakage':p_good,'p_bell':p_bell,'p_bell_conditional':p_bell/p_all,'history':hist}

model=syndrome(G)
reference=syndrome(Gideal)
print('simulated',model)
print('ideal',reference['p_all_plus'],reference['p_bell'])
assert abs(reference['p_all_plus']-1)<1e-10
assert abs(reference['p_bell']-1)<1e-10
assert model['p_all_plus']>0.999999
assert model['p_bell']>0.999999

# Direct Hermitian Lie rank test with exact integer matrices sympy
import sympy as sp
A=sp.I*sp.diag(0,0,1)
B=sp.I*sp.Matrix([[0,1,0],[1,0,1],[0,1,0]])
def rv(M):
 return sp.Matrix([sp.re(x) for x in M]+[sp.im(x) for x in M])
basis=[A,B]
it=0
while it<8:
 old=list(basis)
 for i in old:
  for j in old:
   C=i*j-j*i
   if C==sp.zeros(3):continue
   if sp.Matrix.hstack(*map(rv,basis),rv(C)).rank()>len(basis):basis.append(C)
 it+=1
 if len(basis)==9:break
assert len(basis)==9
J=np.array([[0,0,1],[0,1,0],[1,0,0]],dtype=complex)
gamma=np.sqrt(2.5-np.sqrt(2.))
assert abs(norm(TARGET-J@TARGET@J,ord=2)-gamma)<1e-13

R=20e-6; omega=hbar/(me*R**2)
eps=0.01/12
Tbound=(np.sqrt(1-eps)-np.sqrt(eps))/omega
Tbound_CNOT=(gamma-2*eps)/omega
Tfast=2.867572729911017e-10
delta=omega*Tfast
maxP=((delta+np.sqrt(2-delta**2))/2)**2
nu=0.0025039139697089732
EC=e*e/(4*pi*epsilon_0*1e-6)
gbare=nu*EC/(2*hbar)
physical_max=opt['control_max_abs']*omega
min_residual_g=eps/(np.sqrt(2)*opt['T_seconds'])
rate_limit=-np.log(0.99)/(12*opt['T_seconds'])
result={
'model':'Three-state R38 reference energies (0,0,hbar*delta_omega), real scalar exchange-symmetric cos theta control on |-1>,|0>,|1>, sign-controlled ancilla branches; NOT R42 Euclidean full Hamiltonian',
'analytic_theorem':'abs(a_target-a_wrong)<=abs(delta_omega)*T, no restriction on symmetric control strength; Lie algebra generated by iD,iV is u(3)',
'lie_rank':len(basis),'delta_omega_rad_s':omega,'fast_gate_T_seconds':Tfast,'fast_gate_delta_omega_T':delta,
'fast_gate_max_possible_target_probability_three_level':maxP,
'epsilon':eps,'min_full_transfer_time_s':Tbound,'min_12_full_transfer_time_s':12*Tbound,
'pi_over4_swap_norm_gamma':gamma,'min_pi_over4_gate_time_s':Tbound_CNOT,
'min_12_pi_over4_gate_time_s':12*Tbound_CNOT,
'fast_gate_operator_error_lower':(gamma-delta)/2,
'gate_optimized_T_s':opt['T_seconds'],'gate_segments':len(u),'segment_time_s':opt['T_seconds']/len(u),
'gate_max_angular_control_rad_s':physical_max,'gate_branch_calibrated_operator_norm_error':uerr,
'gate_12_composition_bound':12*uerr,
'gate_ideal_exact_six_syndrome':reference,
'gate_reference_optimized_six_syndrome':model,
'physical_static_bare_coulomb_coupling_half_rad_s':gbare,
'bare_to_desired_control_max_ratio':gbare/physical_max,
'gate_cancellation_per_gate_error_budget_rad_s':min_residual_g,
'gate_cancellation_per_gate_error_budget_relative_bare':min_residual_g/gbare,
'conditional_Markov_nojump_loss_rate_limit_per_s':rate_limit,
'confidence':'Double precision product check; no numerical interval certificate and no physical source for sign-controllable amplitude',
}
(ROOT/'verification_05.json').write_text(json.dumps(result,indent=2))
print('RESULT',json.dumps({k:v for k,v in result.items() if k not in ('gate_reference_optimized_six_syndrome','gate_ideal_exact_six_syndrome')},indent=2))
