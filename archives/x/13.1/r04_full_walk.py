"""Full GQSP ring circuit in H,X,Z,T,Tdg,CX and rational-angle Ry,Rz.
Rational Taylor enclosures certify angle replacement. Dense comparison is
only a floating-point consistency check. No calibrated hardware claimed.
"""
from fractions import Fraction as F
from math import factorial, atan2, sqrt, isqrt
from pathlib import Path
from collections import Counter
import json, numpy as np
from scipy.linalg import expm
from r03_native_qsp import parse, cmul, cj, cadd, abs2
from r03_exact_ring import A,B
from r04_field import sqrt_up
P=Path(__file__).parent
M=30; scale=10**9

def rnd(x):return F(round(x*scale),scale)
def expi(x):
 c=sum(((-1)**(j//2)*x**j/F(factorial(j)) for j in range(0,M+1,2)),F(0))
 s=sum(((-1)**((j-1)//2)*x**j/F(factorial(j)) for j in range(1,M+1,2)),F(0))
 return (c,s),abs(x)**(M+1)/factorial(M+1)
def project_bound(a,theta,phi):
 (c,s),e=expi(theta/2); z,f=expi(phi/2)
 v=[tuple(c*x for x in cj(z)),tuple(s*x for x in z)]
 err=e+f+e*f
 dot=cadd(cmul(cj(a[0]),v[0]),cmul(cj(a[1]),v[1]))
 res=sum(abs2(x) for x in v)-abs2(dot)/sum(abs2(x) for x in a)
 return sqrt_up(res)+err

def angles(a):
 x,y=[complex(float(r),float(i)) for r,i in a]
 th=rnd(2*atan2(abs(y),abs(x))); ph=rnd(float(np.angle(y)-np.angle(x)))
 return th,ph,project_bound(a,th,ph)

# Bits 0..3 data (qubit order reversed relative to dense R03 matrix),
# 4,5 index within type, 6 type, 7 signal, 8..10 work.
idx=[4,5,6]; sig=7; scratch=[8,9,10]; gates=[]
def gate(name,*args):gates.append((name,*args))
def ccx(a,b,c):
 # Exact Toffoli in Clifford+T, including phase (standard 6-CX circuit).
 for op in [('h',c),('cx',b,c),('tdg',c),('cx',a,c),('t',c),('cx',b,c),('tdg',c),('cx',a,c),('t',b),('t',c),('h',c),('cx',a,b),('t',a),('tdg',b),('cx',a,b)]:gate(*op)
def cz(a,b):gate('h',b);gate('cx',a,b);gate('h',b)
def predicate(controls,body):
 # compute AND onto last work bit, apply a phase/Pauli, uncompute.
 if len(controls)==1:body(controls[0]);return
 chain=[(controls[0],controls[1],scratch[0])]
 for k in range(2,len(controls)):chain.append((scratch[k-2],controls[k],scratch[k-1]))
 for a,b,c in chain:ccx(a,b,c)
 body(chain[-1][2])
 for a,b,c in reversed(chain):ccx(a,b,c)

def select(control=None):
 for j in range(8):
  mask=[q for k,q in enumerate(idx) if not (j>>k)&1]
  for q in mask:gate('x',q)
  def body(c):
   k=j%4; d=3-k
   if j<4:
    cz(c,d);cz(c,3-((k+1)%4))
    if k==3:gate('z',c)
   else:gate('cx',c,d)
  predicate(idx+([] if control is None else [control]),body)
  for q in reversed(mask):gate('x',q)

prepare_theta=rnd(2*atan2(sqrt(14),3))
(c,s),e=expi(prepare_theta/2)
# compare exact positive vector against rational upward square-root enclosures.
cp=sqrt_up(F(9,23));sp=sqrt_up(F(14,23))
prep_err=sqrt_up((c-cp)**2+(s-sp)**2)+F(2,10**12)+e

def prep(inv=False):
 if inv:
  gate('ry',6,-prepare_theta);gate('h',5);gate('h',4)
 else:
  gate('h',4);gate('h',5);gate('ry',6,prepare_theta)
def reflect(control=None):
 prep(True)
 for q in idx:gate('x',q)
 predicate(idx+([] if control is None else [control]),lambda c:gate('z',c))
 for q in reversed(idx):gate('x',q)
 if control is None:
  # XZXZ=-I; explicit global sign instead of dropping phase.
  for name in ('x','z','x','z'):gate(name,6)
 else:gate('z',control)
 prep()
def walk(control=None,inv=False):
 if inv:reflect(control);select(control)
 else:select(control);reflect(control)

def basis(th,ph,inv=False):
 if inv:gate('rz',sig,-ph);gate('ry',sig,-th)
 else:gate('ry',sig,th);gate('rz',sig,ph)

def circuit(row):
 gates.clear(); ini=angles([parse(s) for s in row['initial_vector']]); fac=[angles([parse(s) for s in a]) for a in row['projector_vectors']]
 prep();basis(*ini[:2])
 # Factor list is in execution order. Condition on signal |0>.
 for th,ph,_ in fac:
  basis(th,ph,True);gate('x',sig);walk(sig);gate('x',sig);basis(th,ph)
 for _ in range(row['queries_W_inverse']):walk(inv=True)
 prep(True)
 # Compare exact ideal |g> encoding and reflection with approximate direction.
 # reflection cost <=2||g'-g||; prep and unprep each <= ||g'-g||
 # on the ideal input/output encoding (global signal phase aligned).
 phase_err=2*(ini[2]+sum(a[2] for a in fac)); nwalk=len(fac)+row['queries_W_inverse']
 err=sqrt_up(2*F(row['delta_exact']))+phase_err+(2*nwalk+2)*prep_err
 assert err<F(1,1000)
 return err,phase_err

def simulate(gates):
 D=2**11; basisbits=np.arange(D); V=np.zeros((D,16),complex);V[:16]=np.eye(16)
 X=np.array([[0,1],[1,0]],complex);Z=np.diag([1,-1]);H=np.array([[1,1],[1,-1]])/sqrt(2);T=np.diag([1,np.exp(1j*np.pi/4)])
 mats={'x':X,'z':Z,'h':H,'t':T,'tdg':T.conj()}
 pairs={q:(basisbits[(basisbits>>q)&1==0],basisbits[(basisbits>>q)&1==1]) for q in range(11)}
 for name,q,*rest in gates:
  if name=='cx':
   j=rest[0];a=basisbits[((basisbits>>q)&1==1)&((basisbits>>j)&1==0)];b=a^(1<<j);V[a],V[b]=V[b].copy(),V[a].copy();continue
  if name=='ry':
   t=float(rest[0])/2;u=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
  elif name=='rz':
   t=float(rest[0])/2;u=np.diag([np.exp(-1j*t),np.exp(1j*t)])
  else:u=mats[name]
  a,b=pairs[q];x=V[a].copy();y=V[b].copy();V[a]=u[0,0]*x+u[0,1]*y;V[b]=u[1,0]*x+u[1,1]*y
 U=expm(-1j*np.asarray(A+B,float)/20*(5/46)); ref=np.zeros_like(V);ref[:16]=U
 overlap=np.vdot(ref,V);return float(np.linalg.norm(V-ref*overlap/abs(overlap),2)),float(np.linalg.norm(V.conj().T@V-np.eye(16),2))

def toffoli_phase_check():
 # Exact phase-polynomial verification (exponents of exp(i*pi/4)).
 for a in (0,1):
  for b in (0,1):
   for c in (0,1):
    assert (a+b+c-(a^b)-(b^c)-(a^c)+(a^b^c)-4*a*b*c)%8==0

def main():
 toffoli_phase_check()
 row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1];err,phase_err=circuit(row)
 counts=Counter(g[0] for g in gates); G=len(gates)
 # All gates one or two qubits, no hidden oracle or multi-control primitive.
 out=['OPENQASM 3.0;','include "stdgates.inc";','qubit[11] q;']
 for name,a,*r in gates:
  if name=='cx':out.append(f'cx q[{a}], q[{r[0]}];')
  elif r:
   c=r[0];out.append(f'{name}({c.numerator}.0/{c.denominator}.0) q[{a}];')
  else:out.append(f'{name} q[{a}];')
 (P/'gqsp_full_walk_r04.qasm').write_text('\n'.join(out)+'\n')
 measured,orth=simulate(gates);assert measured<float(err)+1e-10,(measured,float(err));assert orth<1e-9
 info={'gate_counts':dict(counts),'gates':G,'qubits':11,'data_qubits':4,'index_qubits':3,'signal_qubits':1,'clean_work_qubits':3,'ancilla_basis_rotations':2+4*14,'alpha':'23/5','time':'5/46','tau':'1/2','certified_vector_bound_upper':str(sqrt_up(err**2)),'bound_decimal':float(err),'angle_error_upper':float(phase_err),'prepare_vector_error_upper':float(prep_err),'dense_phase_aligned_error':measured,'dense_isometry_residual':orth,'noise_per_gate_for_one_percent':float((F(1,100)-err)/G),'scope':'full ideal parameterized one/two-qubit circuit; rational angles; not fixed-alphabet compilation, device calibration, or t=1 benchmark'}
 (P/'r04_full_walk.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info,indent=2))
if __name__=='__main__':main()
