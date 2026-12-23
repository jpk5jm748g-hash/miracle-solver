# Exact symplectic Pauli propagation for verified four-cat syndrome extraction.
# Abstract graph of direct two-qubit Clifford gates; no SWAP routing assumed.
from verify_qec import ST,st,dec,stab,correctable,pair,mul,syn,propagate
import itertools,json
# 5 data, 4 cat qubits 5..8, verifier 9. Faults after preparations/gates, before measurements.
def setbit(p,i,c):
 x,z=p;return (x^((c in 'XY')<<i),z^((c in 'YZ')<<i))
def h(p,i):
 x,z=p
 if ((x>>i)^(z>>i))&1:x^=1<<i;z^=1<<i
 return x,z
def reset(p,i):return p[0]&~(1<<i),p[1]&~(1<<i)
def cat_ops(s):
 ops=[('PREP',i) for i in range(5,9)]+[('H',5)]+[('CX',5,i) for i in range(6,9)]
 # three pairwise Z parity tests; fresh verifier every time
 for i in range(5,8):ops += [('PREP',9),('CX',i,9),('CX',i+1,9),('MZ',9)]
 for i,(j,c) in enumerate((j,c) for j,c in enumerate(s) if c!='I'):ops.append(('CX' if c=='X' else 'CZ',5+i,j))
 ops += [('MX',i) for i in range(5,9)]
 return ops
ops=[cat_ops(s) for s in ST]
def faults_at(op):
 if op[0] in ['CX','CZ']:
  return [(a,b) for a,b in itertools.product('IXYZ',repeat=2) if a+b!='II']
 if op[0]=='PREP':return [('X',),('Y',),('Z',)]
 if op[0]=='H':return [('X',),('Y',),('Z',)]
 if op[0]=='MZ':return [('X',)]
 if op[0]=='MX':return [('Z',)]
 raise ValueError(op)
def measure_stab(p,k,which=None):
 # if a verified cat is rejected, all data have not yet been touched; retry fault-free.
 retry=0
 while True:
  q=(p[0]&31,p[1]&31);sbit=0;reject=False
  for i,op in enumerate(ops[k]):
   kind=op[0];j=op[1];f=which[1] if which and i==which[0] and retry==0 else None
   if kind=='PREP':q=reset(q,j)
   elif kind=='H':q=h(q,j)
   elif kind in ['CX','CZ']:q=propagate(q,op)
   if f:
    for a,c in zip(op[1:],f):q=setbit(q,a,c)
   if kind=='MZ':
    if (q[0]>>j)&1:reject=True;break
    q=reset(q,j)
   elif kind=='MX':sbit^=(q[1]>>j)&1;q=reset(q,j)
  if not reject:return (q[0]&31,q[1]&31),sbit,retry
  retry+=1
  if retry>1:raise RuntimeError('unexpected second reject')
def cycle(p,fault=None):
 sy=[];retries=0
 for r in range(4):
  ss=0
  for k in range(4):
   q=(fault[2],fault[3]) if fault and fault[:2]==(r,k) else None
   p,b,rr=measure_stab(p,k,q);ss|=b<<k;retries+=rr
  sy.append(ss)
 selected=next((sy[i] for i in range(3) if sy[i]==sy[i+1]),None)
 if selected is None:return None,sy,retries
 return mul(p,dec[selected]),sy,retries
# One correctable input error and no fault; then one fault with zero input error.
for s in dec.values():
 p,sy,_=cycle(s);assert p in stab
n=bad=rejects=0;bad_examples=[]
for r in range(4):
 for k in range(4):
  for j,op in enumerate(ops[k]):
   for f in faults_at(op):
    p,sy,rr=cycle((0,0),(r,k,j,f));n+=1;rejects+=rr
    if p not in correctable:
     bad+=1
     if len(bad_examples)<10:bad_examples.append(dict(round=r,stabilizer=k,op=op,fault=f,syndrome=sy,residual=p))
# Count Clifford resources per complete four-round cycle, no retries.
count={kind:sum(op[0]==kind for x in ops for op in x)*4 for kind in ['PREP','H','CX','CZ','MX','MZ']}
out=dict(fault_free_input_errors=16,one_fault_cases=n,noncorrectable_residual=bad,rejected_cat_retries=rejects,examples=bad_examples,resource_counts=count,data_qubits=5,cat_qubits=4,verifier_qubits=1,minimum_abstract_qubits=10,physical_connectivity='Direct cat preparation, verification and cat-to-data edges assumed; reusable ten-qubit graph requires routing or additional ancillas. No physical routing certificate.',scope='one Pauli fault at enumerated abstract locations, fault-free classical decoder, no leakage or memory faults during idle; no simultaneous input error and fault')
json.dump(out,open('verified_cat_results.json','w'),indent=2);print(json.dumps(out,indent=2))
