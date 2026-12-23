"""Gray-address SELECT and exact compute/action/uncompute circuit.
Rational-angle acceptance inherited from R04; dyadic pulse alphabet optional.
All proposals/consistency simulations are local, not device runs.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import json, math
import numpy as np
from scipy.linalg import expm
import r04_full_walk as w
from r03_exact_ring import A,B
from r04_field import sqrt_up
P=Path(__file__).parent
idx=w.idx; sig=w.sig; flag,work=8,9
G=(0,1,3,2) # physical edge/vertex address -> Gray code

def gate(*g): w.gate(*g)
def rccx_word(a,b,c):
    return [('h',c),('t',c),('cx',b,c),('tdg',c),('cx',a,c),('t',c),('cx',b,c),('tdg',c),('h',c)]
def emit(seq,inv=False):
    for g in (reversed(seq) if inv else seq):
        if inv: g=({'t':'tdg','tdg':'t'}.get(g[0],g[0]),*g[1:])
        gate(*g)
def rccx(a,b,c,inv=False): emit(rccx_word(a,b,c),inv)
def ccz(a,b,c):
    for g in [('cx',b,c),('tdg',c),('cx',a,c),('t',c),('cx',b,c),('tdg',c),('cx',a,c),('t',b),('t',c),('cx',a,b),('t',a),('tdg',b),('cx',a,b)]: gate(*g)
def with_mask(bits,pattern,body):
    mask=[q for i,q in enumerate(bits) if not (pattern>>i)&1]
    for q in mask: gate('x',q)
    body()
    for q in reversed(mask): gate('x',q)
def group(type_bit,control,body):
    if not type_bit:gate('x',6)
    if control is None: body(6)
    else:
        rccx(6,control,flag);body(flag);rccx(6,control,flag,True)
    if not type_bit:gate('x',6)
def select(control=None):
    def z_group(f):
        for k in range(4):
            x,y=G[k],G[(k-1)%4]
            shared=1 if (x^y)==1 else 0
            bit=(x>>shared)&1; q=4+shared
            with_mask([q],bit,lambda:ccz(f,q,3-k))
        with_mask(idx[:2],G[3],lambda:ccz(f,4,5))
    def x_group(f):
        for k in range(4):
            def action():
                rccx(4,5,work);w.ccx(f,work,3-k);rccx(4,5,work,True)
            with_mask(idx[:2],G[k],action)
    group(0,control,z_group);group(1,control,x_group)
def reflect(control=None):
    w.prep(True)
    def negative():
        if control is None:ccz(*idx)
        else:
            rccx(4,5,flag);ccz(flag,6,control);rccx(4,5,flag,True)
    with_mask(idx,0,negative)
    if control is None:
        for g in ('x','z','x','z'):gate(g,6)
    else:gate('z',control)
    w.prep()

# Exact Z[zeta_8] arithmetic. H=(zeta-zeta^3)/2 times [[1,1],[1,-1]].
# Track one common denominator 2^h for all amplitudes.
ZERO=(0,0,0,0); ONE=(1,0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def zpow(a,k):
    b=[0]*4
    for i,x in enumerate(a):
        j=(i+k)%8;b[j%4]+=x if j<4 else -x
    return tuple(b)
def exact_column(seq,n,col):
    v=[ZERO]*(1<<n);v[col]=ONE;den=1
    for g in seq:
        name,q,*rest=g
        if name=='h':
            den*=2
            for a in range(1<<n):
                if a>>q&1:continue
                b=a^(1<<q);u=add(v[a],v[b]);s=add(v[a],neg(v[b]))
                v[a]=add(zpow(u,1),neg(zpow(u,3)));v[b]=add(zpow(s,1),neg(zpow(s,3)))
        elif name in ('t','tdg','z'):
            k={'t':1,'tdg':-1,'z':4}[name]
            v=[zpow(a,k) if x>>q&1 else a for x,a in enumerate(v)]
        elif name in ('x','cx'):
            target=q if name=='x' else rest[0]
            for a in range(1<<n):
                if (a>>target&1)==0 and (name=='x' or a>>q&1):
                    b=a^(1<<target);v[a],v[b]=v[b],v[a]
        else:raise ValueError(name)
    return v,den

def primitive_check():
    checks=0
    for a in range(8):
        u,d=exact_column(rccx_word(0,1,2),3,a);k=a^(4 if a&3==3 else 0)
        assert all(x==ZERO for i,x in enumerate(u) if i!=k)
        assert u[k] in [zpow((d,0,0,0),p) for p in range(8)]
        checks+=1
    for fn,expected in [(ccz,lambda x:(x,-1 if x==7 else 1)),(w.ccx,lambda x:(x^(4 if x&3==3 else 0),1))]:
        w.gates.clear();fn(0,1,2);seq=w.gates.copy()
        for a in range(8):
            u,d=exact_column(seq,3,a);k,s=expected(a)
            assert u[k]==(s*d,0,0,0) and all(x==ZERO for i,x in enumerate(u) if i!=k)
            checks+=1
    # Complete SELECT semantics at the level of flags/Gray addresses.
    truth=0
    for typ in (0,1):
        for k in range(4):
            for ctrl in (0,1):
                for data in range(16):
                    mask=0; phase=1
                    if ctrl:
                        if typ:mask=1<<(3-k)
                        else:
                            for j in range(4):
                                x,y=G[j],G[(j-1)%4];shared=1 if x^y==1 else 0
                                if ((G[k]>>shared)&1)==((x>>shared)&1):phase*=(-1)**((data>>(3-j))&1)
                            if k==3:phase*=-1
                    expected=1 if not ctrl or typ else (-1)**(((data>>(3-k))&1)+((data>>(3-((k+1)%4)))&1)+(k==3))
                    assert phase==expected and mask==(1<<(3-k) if typ and ctrl else 0)
                    truth+=1
    return checks,truth

def simulate(seq,n=10):
    D=1<<n; bits=np.arange(D); V=np.zeros((D,16),complex);V[:16]=np.eye(16)
    X=np.array([[0,1],[1,0]],complex); Z=np.diag([1,-1]); H=np.array([[1,1],[1,-1]])/np.sqrt(2); T=np.diag([1,np.exp(1j*np.pi/4)])
    mats={'x':X,'z':Z,'h':H,'t':T,'tdg':T.conj()}
    pairs={q:(bits[(bits>>q)&1==0],bits[(bits>>q)&1==1]) for q in range(n)}
    for name,q,*rest in seq:
        if name=='cx':
            j=rest[0];a=bits[((bits>>q)&1==1)&((bits>>j)&1==0)];b=a^(1<<j);V[a],V[b]=V[b].copy(),V[a].copy();continue
        if name=='ry':
            t=float(rest[0])/2;u=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
        elif name=='rz':
            t=float(rest[0])/2;u=np.diag([np.exp(-1j*t),np.exp(1j*t)])
        else:u=mats[name]
        a,b=pairs[q];x=V[a].copy();y=V[b].copy();V[a]=u[0,0]*x+u[0,1]*y;V[b]=u[1,0]*x+u[1,1]*y
    ref=np.zeros_like(V);ref[:16]=expm(-1j*np.asarray(A+B,float)/20*(5/46))
    overlap=np.vdot(ref,V)
    return float(np.linalg.norm(V-ref*overlap/abs(overlap),2)),float(np.linalg.norm(V.conj().T@V-np.eye(16),2))

def pi_bracket():
    # Machin's identity, alternating arctan series with rigorous next-term enclosure.
    def atan_bounds(q):
        n=32;s=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0))
        return s,s+F(1,(2*n+1)*q**(2*n+1))
    a,b=atan_bounds(5);c,d=atan_bounds(239)
    return 16*a-4*d,16*b-4*c

def dyadic(seq,K):
    lo,hi=pi_bracket(); mid=(lo+hi)/2; err=F(0); out=[]; used=set()
    for g in seq:
        name,q,*r=g
        if name not in ('ry','rz'):out.append(g);continue
        theta=r[0];m=round(theta*2**K/mid);v=F(m,2**K)
        err+=max(abs(theta-v*lo),abs(theta-v*hi))/2
        for j in range(abs(m).bit_length()):
            if abs(m)>>j&1:
                assert j<=K+1
                c=F(2**j,2**K)*(1 if m>0 else -1)
                out.append((name,q,c));used.add((name,c))
    return out,err,used

def qasm(seq,name,dyadic=False):
    out=['OPENQASM 3.0;','include "stdgates.inc";','qubit[10] q;']
    for g,a,*r in seq:
        if g=='cx':out.append(f'cx q[{a}], q[{r[0]}];')
        elif r:
            c=r[0];out.append(f'{g}({"pi*" if dyadic else ""}{c.numerator}.0/{c.denominator}.0) q[{a}];')
        else:out.append(f'{g} q[{a}];')
    (P/name).write_text('\n'.join(out)+'\n')

def main():
    checks,truth=primitive_check();w.select=select;w.reflect=reflect
    row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1]
    base,_=w.circuit(row);seq=w.gates.copy();assert max(q for g in seq for q in g[1:2])<=9
    e,ortho=simulate(seq);assert e<float(base)+1e-10 and ortho<1e-9
    K=24;ds,extra,alphabet=dyadic(seq,K);total=base+extra
    assert total<F(1,1000)
    qasm(seq,'gqsp_gray_r05.qasm');qasm(ds,'gqsp_dyadic_r05.qasm',True)
    # Simulate dyadic circuit with numerical radians for independently checked consistency.
    dsnum=[(g[0],g[1],float(g[2])*math.pi) if g[0] in ('ry','rz') else g for g in ds]
    ed,od=simulate(dsnum);assert ed<float(total)+1e-10 and od<1e-9
    upper=lambda x:str(sqrt_up(x*x))
    data={'exact_primitive_columns':checks,'select_truth_cases':truth,'parameterized_gates':len(seq),'parameterized_counts':dict(Counter(g[0] for g in seq)),'qubits':10,'t':'5/46','tau':'1/2','ideal_vector_upper':upper(base),'numeric_error':e,'numeric_isometry_defect':ortho,'dyadic_K':K,'dyadic_gates':len(ds),'dyadic_counts':dict(Counter(g[0] for g in ds)),'dyadic_distinct_axis_angles_used':len(alphabet),'dyadic_angle_error_upper':upper(extra),'dyadic_total_upper':upper(total),'dyadic_numeric_error':ed,'dyadic_isometry_defect':od,'noise_per_gate_for_one_percent':float((F(1,100)-total)/len(ds)),'scope':'finite dyadic rotation library, not Clifford+T synthesis or measured native hardware; one/two-qubit gate count; all-to-all logical connectivity'}
    (P/'r05_walk.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
