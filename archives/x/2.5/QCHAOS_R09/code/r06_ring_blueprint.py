"""Gate-level six-site Clifford encoder/decoder and Bell-projection benchmark.
Uniform two-qubit Cliffords are sampled from an exhaustive signed-Pauli group,
not from support-only marks. Numerical dense matrix checks are not hardware data.
"""
import itertools, json
from collections import deque
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch
ROOT=Path(__file__).resolve().parents[1]
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1.,-1.]).astype(complex)
H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2);S=np.diag([1,1j]);CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex);SWAP=np.eye(4)[[0,2,1,3]]
paulis=[np.kron(a,b) for a,b in itertools.product([I,X,Y,Z],repeat=2)]
gates=[np.kron(H,I),np.kron(I,H),np.kron(S,I),np.kron(I,S),CNOT,SWAP@CNOT@SWAP]
def action(U):
    perm=[]
    for P in paulis:
        A=U@P@U.conj().T;c=np.array([np.trace(Q@A).real/4 for Q in paulis]);j=int(np.argmax(np.abs(c)));assert abs(abs(c[j])-1)<1e-12
        perm.append(j+16*int(c[j]<0))
    return tuple(perm)
acts=[action(U) for U in gates]
def compose(a,b):
    return tuple(a[z%16]^ (z&16) for z in b)
identity=tuple(range(16));parents={identity:None};todo=deque([identity]);words=[identity]
while todo:
    a=todo.popleft()
    for j,b in enumerate(acts):
        c=compose(b,a)
        if c not in parents: parents[c]=(a,j);todo.append(c);words.append(c)
assert len(words)==11520
# Clifford group modulo global phase, exact signed-permutation enumeration.
def matrix(a):
    seq=[];c=a
    while parents[c] is not None:c,j=parents[c];seq.append(j)
    U=np.eye(4,dtype=complex)
    for j in reversed(seq):U=gates[j]@U
    assert action(U)==a
    return U,list(reversed(seq))
def leftgate(U,G,a,b,n=6):
    # First two row axes become selected sites; columns are untouched.
    order=[a,b]+[j for j in range(n) if j not in (a,b)]
    v=U.reshape([2]*n+[2**n]).transpose(order+[n]).reshape(4,-1)
    return (G@v).reshape([2]*n+[2**n]).transpose(list(np.argsort(order))+[n]).reshape(2**n,2**n)
def reduced(A,b,c):return np.trace(A.reshape(b,c,b,c),axis1=1,axis2=3)/c
P=[np.kron(p,np.eye(32)) for p in (X,Y,Z)]
# Actual normalized Bell/gauge state. Axis order is reference, retained, lost.
phi=np.array([1,0,0,1],complex)/np.sqrt(2);bell=np.outer(phi,phi.conj());rho=np.kron(bell,np.eye(32)/32)
rng=np.random.default_rng(6092027);records=[]
for _ in range(24):
    t=1.25;times=np.sort(rng.uniform(0,t,rng.poisson(6*t)));U=np.eye(64,dtype=complex);log=[]
    for tt in times:
        a=int(rng.integers(6));b=(a+1)%6;G,seq=matrix(words[int(rng.integers(len(words)))]);U=leftgate(U,G,a,b);log.append({'time':float(tt),'edge':[a,b],'generator_word':seq})
    W=[]
    for p in P:
        B=reduced(U@p@U.conj().T,8,8);W.append(float(np.trace(B@B).real/8))
    bits=[int(round(x)) for x in W];assert all(abs(x-y)<1e-12 for x,y in zip(W,bits)) and sum(bits) in (0,1,3)
    ideal=(1+sum(bits))/4
    enc=np.kron(I,U);out=enc@rho@enc.conj().T
    # Trace out last three sites and reattach a fresh maximally mixed register.
    retained=np.trace(out.reshape(16,8,16,8),axis1=1,axis2=3)
    rec=enc.conj().T@np.kron(retained,np.eye(8)/8)@enc
    full=enc.conj().T@out@enc
    test=np.kron(bell,np.eye(32));f=float(np.trace(test@rec).real);ff=float(np.trace(test@full).real)
    assert abs(f-ideal)<1e-12 and abs(ff-1)<1e-12
    records.append({'marks':log,'retained_Paulis':bits,'ideal_partial_F_e':ideal,'calculated_partial_F_e':f,'full_F_e':ff})
summary={'group_order':len(words),'gate_generator_order':['H first','H second','S first','S second','CNOT first to second','CNOT second to first'],'seed':6092027,'trials':len(records),'max_partial_error':max(abs(r['calculated_partial_F_e']-r['ideal_partial_F_e']) for r in records),'max_full_error':max(abs(r['full_F_e']-1) for r in records),'partial_counts':{str(x):sum(r['ideal_partial_F_e']==x for r in records) for x in (.25,.5,1.)},'records':records}
(ROOT/'data/r06_ring_blueprint.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='records'},indent=2))
# English block-level experimental wiring; no physical pulse specifications.
fig,ax=plt.subplots(figsize=(11,4.3));ax.set_xlim(0,11);ax.set_ylim(0,4.3);ax.axis('off')
def box(x,y,w,h,text):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.035',facecolor='#f5f6f8',edgecolor='#273444',linewidth=1.1));ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=9)
def arrow(x,y,a,b):ax.add_patch(FancyArrowPatch((x,y),(a,b),arrowstyle='-|>',mutation_scale=10,linewidth=1,color='#273444'))
box(.15,2.64,1.65,.7,'Bell pair\nreference R + input 0');box(.15,1.18,1.65,.75,'Gauge 1–5\nmaximally mixed')
# ring with 6 sites and labels, connections
cx,cy=3.05,1.95;pts=[(cx+.91*np.cos(np.pi/2-j*np.pi/3),cy+.91*np.sin(np.pi/2-j*np.pi/3)) for j in range(6)]
for j in range(6):ax.plot([pts[j][0],pts[(j+1)%6][0]],[pts[j][1],pts[(j+1)%6][1]],color='#273444',lw=1.4)
for j,(x,y) in enumerate(pts):ax.add_patch(Circle((x,y),.16,facecolor='white',edgecolor='#273444'));ax.text(x,y,str(j),ha='center',va='center',fontsize=9)
ax.text(cx,.65,'Poisson Clifford encoder',ha='center',fontsize=9);arrow(1.8,2.96,2.6,2.8);arrow(1.8,1.55,2.1,1.55)
box(4.3,1.55,1.45,.8,'Access selector\nretain A');arrow(3.97,1.95,4.3,1.95)
box(6.15,1.55,1.6,.8,'Decoder\ninverse / CPTP');arrow(5.75,1.95,6.15,1.95)
box(8.35,1.55,2.4,.8,'Bell test\nCNOT, H, read 00');arrow(7.75,1.95,8.35,1.95)
ax.plot([.97,.97,9.55],[3.34,3.75,3.75],color='#273444',lw=1);arrow(9.55,3.75,9.55,2.35);ax.text(5.3,3.88,'Reference R bypasses encoding and decoding',ha='center',fontsize=9)
ax.text(5.02,1.35,'discard complement',ha='center',fontsize=8);arrow(5.02,1.55,5.02,.9)
fig.savefig(ROOT/'figures/r06_ring_blueprint.pdf',bbox_inches='tight',pad_inches=.1);plt.close(fig)
