"""R06 exact arithmetic circuit certificate; ordinary Python, no external solver.
All angles are exact rational radians. Numerical block propagation is separate.
"""
from fractions import Fraction as F
from collections import Counter, deque
from math import isqrt
from itertools import permutations
from pathlib import Path
import json, hashlib
import numpy as np
from scipy.linalg import expm
from r04_field import sqrt_up
from r05_continuum import sqrt_bounds
from r05_walk import rccx_word, exact_column, ZERO, zpow
P=Path(__file__).parent
DATA=json.loads((P/'r05_continuum_matrix.json').read_text()); S=DATA['scale']; N=1024; d=997
E=F(1,10000); baseline=F(5512500001,10**12); eta=F(1,10**6)
D=[0]*N; edges=[]; used=set(); rows=[0]*N; vr=0
for block in DATA['blocks']:
    ix=block['basis_ids']; M=block['matrix_scaled']
    assert not used.intersection(ix); used.update(ix)
    for u,i in enumerate(ix):
        D[i]=M[u][u]
        for v,j in enumerate(ix):
            assert M[u][v]==M[v][u]
            if u!=v: rows[i]+=abs(M[u][v])
            if u<v and M[u][v]:
                a=M[u][v];edges.append((i,j,a))
                if i==0 or j==0:vr+=a*a
assert used==set(range(d)); assert len(edges)==481
O=F(max(rows),S); vac=sqrt_up(F(vr,S*S)); weighted_off=vac+O*sqrt_up(E)
energy_lo=[sum((sqrt_bounds(1+sum(x*x for x in DATA['modes'][k]))[0] for k in occ),F(0)) for occ in DATA['basis']]
assert energy_lo[0]==0 and min(energy_lo[1:])>=1

def fw(v):
    v=list(v); h=1
    while h<len(v):
        for i in range(0,len(v),2*h):
            for k in range(i,i+h):a,b=v[k],v[k+h];v[k],v[k+h]=a+b,a-b
        h*=2
    return v

def diagonal(vals,bits,scale=F(1)):
    # phase exp(-i * scale * vals[x]), up to a constant.
    n=len(vals); assert n==1<<len(bits)
    c=[F(x)*scale/n for x in fw(vals)]; ops=[]
    for p in range(len(bits)):
        curr=0
        for k in range(1<<p):
            m=k^(k>>1); a=c[(1<<p)|m]
            if not a:continue
            for j in range(p):
                if (curr^m)>>j&1:ops.append(('cx',bits[j],bits[p]))
            curr=m;ops.append(('rz',bits[p],2*a))
        for j in range(p):
            if curr>>j&1:ops.append(('cx',bits[j],bits[p]))
    return ops,c[0]

def inverse_word(w):return [({'t':'tdg','tdg':'t'}.get(x[0],x[0]),*x[1:]) for x in w[::-1]]

def edge_word(i,j,a):
    # map pair to a single-bit difference; exact clean AND, then controlled Rx.
    mask=i^j; p=(mask&-mask).bit_length()-1
    flip=[k for k in range(10) if k!=p and mask>>k&1]
    pre=[('cx',p,k) for k in flip]; z=i
    if i>>p&1:
        for k in flip:z^=1<<k
    control=[k for k in range(10) if k!=p]
    pre += [('x',k) for k in control if not z>>k&1]
    chain=[(control[0],control[1],10)]+[(k+8,control[k],k+9) for k in range(2,9)]
    assert chain[-1][-1]==17
    comp=[g for t in chain for g in rccx_word(*t)]
    # Rz(a) CX Rz(-a) CX gives Rz(2a) on flag=1.
    middle=[('h',p),('rz',p,a),('cx',17,p),('rz',p,-a),('cx',17,p),('h',p)]
    # Exhaustive Boolean proof for each pair, preserving all other labels.
    active=[]
    for x in range(N):
        y=x
        for g in pre:
            if g[0]=='x':y^=1<<g[1]
            elif y>>g[1]&1:y^=1<<g[2]
        if all(y>>k&1 for k in control):active.append(x)
    assert active==sorted([i,j])
    return pre+comp+middle+inverse_word(comp)+pre[::-1]

def write_qasm(name,seq,n):
    with (P/name).open('w') as f:
        f.write(f'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[{n}] q;\n')
        for g in seq:
            op,q,*v=g
            if op=='cx':f.write(f'cx q[{q}], q[{v[0]}];\n')
            elif op=='rz':
                a=F(v[0]);f.write(f'rz({a.numerator}.0/{a.denominator}.0) q[{q}];\n')
            else:f.write(f'{op} q[{q}];\n')

def grid(n,w):return [(i,j) for i in range(n) for j in range(i+1,n) if abs(i%w-j%w)+abs(i//w-j//w)==1]
def shortest(a,b,w):
    v=[a]; x=a
    while x%w!=b%w:x+=1 if b%w>x%w else -1;v.append(x)
    while x//w!=b//w:x+=w if b//w>x//w else -w;v.append(x)
    return v

def bridge(a,b,w):
    path=shortest(a,b,w); k=len(path)-1
    if k==1:return [('cx',a,b)]
    steps=list(range(k))+list(range(k-2,-1,-1))+list(range(1,k))+list(range(k-2,0,-1))
    seq=[('cx',path[i],path[i+1]) for i in steps]
    # verify linear reversible transformation on basis of F2^n.
    mask={j:1<<j for j in path}
    for _,u,v in seq:mask[v]^=mask[u]
    assert all(mask[j]==((1<<j)^(1<<a if j==b else 0)) for j in path)
    return seq

def route(seq,placement,w):
    out=[]; cache={}
    for g in seq:
        if g[0]=='cx':
            a,b=placement[g[1]],placement[g[2]]
            if (a,b) not in cache:cache[a,b]=bridge(a,b,w)
            out.extend(cache[a,b])
        else:out.append((g[0],placement[g[1]],*g[2:]))
    return out

def stats(seq,n):
    avail=[0]*n
    for g in seq:
        wires=g[1:3] if g[0]=='cx' else g[1:2];t=max(avail[k] for k in wires)+1
        for k in wires:avail[k]=t
    return {'gates':len(seq),'counts':dict(Counter(g[0] for g in seq)),'unit_depth':max(avail)}

def verify_diag(seq,vals,labels,constant,n=10):
    # exact phases and bit permutations for EVERY valid and padding label.
    mask=[1<<q for q in range(n)];terms=[]
    for g in seq:
        if g[0]=='cx':mask[g[2]]^=mask[g[1]]
        else:assert g[0]=='rz';terms.append((mask[g[1]],F(g[2])/2))
    assert mask==[1<<q for q in range(n)]
    for x,y in enumerate(labels):
        phase=sum(((-a if (x&m).bit_count()%2 else a) for m,a in terms),F(0))
        assert phase==vals[y]-constant,(x,y,phase)

def choose_eco():
    order=sorted(range(1,d),key=lambda k:(D[k],k)); candidates=[]
    for padding in range(15,28):
        labels=[0]+[-1]*padding+order+[-1]*(27-padding)
        for bits in (5,6,7):
            B=1<<(10-bits); vals=[]; maxsq=F(0)
            for k in range(0,N,B):
                ids=[i for i in labels[k:k+B] if i>=0]
                val=F(D[0],S) if not ids or 0 in ids else F(min(D[i] for i in ids)+max(D[i] for i in ids),2*S)
                vals.append(val)
                for i in ids:
                    if i:maxsq=max(maxsq,(F(D[i],S)-val)**2/energy_lo[i])
            assert vals[0]==F(D[0],S)
            diagerr=sqrt_up(E*maxsq)
            seq,c=diagonal(vals,list(range(10-bits,10)))
            err=baseline+weighted_off+diagerr
            if err+eta*len(seq)<F(1,100):candidates.append((len(seq),err,padding,bits,labels,vals,seq,c,diagerr))
    # route the fewest logical gates first; optimize six active placements exactly
    c0=min(candidates,key=lambda x:(x[0],x[1]));_,err,pad,bits,labels,vals,seq,c,diagerr=c0
    assert bits==6
    active=list(range(10-bits,10)); region=[0,1,2,5,6,7]
    count=Counter((g[1],g[2]) for g in seq if g[0]=='cx')
    def cost(perm):
        p=dict(zip(active,perm));return sum(v*len(bridge(p[a],p[b],5)) for (a,b),v in count.items())
    best=min(permutations(region),key=cost); ini=[None]*10
    for k,a in zip(active,best):ini[k]=a
    for k,a in zip(range(10-bits),sorted(set(range(10))-set(best))):ini[k]=a
    out=route(seq,ini,5);assert len(out)==sum(g[0]=='rz' for g in seq)+cost(best)
    verify_diag(seq,vals,[x>>(10-bits) for x in range(N)],c)
    # exact routed check in logical labels
    inv=[ini.index(i) for i in range(10)]
    logical=[(g[0],inv[g[1]],inv[g[2]]) if g[0]=='cx' else (g[0],inv[g[1]],g[2]) for g in out]
    verify_diag(logical,vals,[x>>(10-bits) for x in range(N)],c)
    total=err+eta*len(out);assert total<F(1,100)
    write_qasm('field_eco_r06.qasm',out,10)
    return {'encoding':'sorted energies, pad before first excitation; code_to_r05_basis_id=-1 means unused','code_to_r05_basis_id':labels,'bucket_bits':bits,'bucket_energies':[str(x) for x in vals],'padding_before_excited':pad,'logical_to_physical':ini,'grid_edges':grid(10,5),'logical':stats(seq,10),'routed':stats(out,10),'diagonal_weighted_error':str(diagerr),'ideal_error':str(err),'noise_budget_per_gate':str((F(1,100)-err)/len(out)),'total_hypothetical':str(total),'total_decimal':float(total),'candidate_count':len(candidates),'placement_permutations':720,'exact_basis_phase_checks':2048,'scope':'energy-class bound only; offdiagonal transitions omitted but bounded; encoding and reset/decoding ideal; no hardware calibration'}

def full(prefix="field"):
    # all nonzero off-diagonal matrix entries are retained; all 997 states.
    # exact RCCX primitive check on ALL columns, including phase.
    for x in range(8):
        u,s=exact_column(rccx_word(0,1,2),3,x); y=x^(4 if x&3==3 else 0)
        assert all(v==ZERO for k,v in enumerate(u) if k!=y)
        assert u[y] in [zpow((s,0,0,0),p) for p in range(8)]
    diag,c=diagonal([F(x,S) for x in D],list(range(10)),F(1,2))
    verify_diag(diag,[F(x,2*S) for x in D],list(range(N)),c)
    seq=diag.copy()
    for i,j,a in edges:seq.extend(edge_word(i,j,F(a,S)))
    seq+=diag
    # [D,O] and [D,[D,O]] row sums; [O,[D,O]] bounded by 2 norms.
    C1=[0]*N; C2=[0]*N; squares=[0]*N
    for i,j,a in edges:
        b=abs(a); dd=abs(D[i]-D[j]);
        for k in (i,j):C1[k]+=b*dd;C2[k]+=b*dd*dd;squares[k]+=b*b
    c1=F(max(C1),S*S); c2=F(max(C2),S**3)
    # each pair sharing one vertex counted once; exact commutator norm product
    pair=F(sum(rows[k]**2-squares[k] for k in range(N)),2*S*S)
    alg=c2/24+O*c1/6+pair/2
    ideal=baseline+alg;assert ideal<F(1,100)
    # All 705 block propagators compared numerically to exact dense expm of K.
    numerr=0.; maxorth=0.; worst=0
    for block in DATA['blocks']:
        ids=block['basis_ids']; mat=np.array(block['matrix_scaled'],dtype=float)/S
        n=len(ids); dd=np.diag(mat); U=np.eye(n,dtype=complex)
        # order must match edge list within block (built in same order)
        for i in range(n):
            for j in range(i+1,n):
                a=mat[i,j]
                if a:
                    u=U[i].copy();v=U[j].copy();U[i]=np.cos(a)*u-1j*np.sin(a)*v;U[j]=np.cos(a)*v-1j*np.sin(a)*u
        z=np.exp(-.5j*dd);U=z[:,None]*U*z[None,:]
        er=float(np.linalg.norm(U-expm(-1j*mat),2));maxorth=max(maxorth,float(np.linalg.norm(U.conj().T@U-np.eye(n),2)))
        if er>numerr:numerr=er;worst=n
    assert numerr<float(alg)+1e-12
    write_qasm(prefix+'_full_r06.qasm',seq,18)
    # static 3x6 blueprint, preserve logical labels and clean work wires.
    ini=list(range(18));out=route(seq,ini,6);assert all((min(g[1],g[2]),max(g[1],g[2])) in grid(18,6) for g in out if g[0]=='cx')
    write_qasm(prefix+'_full_grid_r06.qasm',out,18)
    return {'encoding':'R05 original indices, 27 pad states; work q10..q17 initialized zero','nonzero_offdiagonal_pairs':len(edges),'all_pairs_boolean_checks':len(edges)*N,'diag_phase_checks':N,'rccx_column_checks':8,'row_norm_offdiag':str(O),'commutator_1_bound':str(c1),'commutator_2_bound':str(c2),'edge_commutator_sum_bound':str(pair),'algorithm_error':str(alg),'algorithm_error_decimal':float(alg),'ideal_channel_error':str(ideal),'ideal_channel_decimal':float(ideal),'logical':stats(seq,18),'routed':stats(out,18),'grid_edges':grid(18,6),'logical_to_physical':ini,'routed_per_gate_budget':str((F(1,100)-ideal)/len(out)),'routed_per_gate_budget_decimal':float((F(1,100)-ideal)/len(out)),'numeric_block_error':numerr,'numeric_max_unitarity_defect':maxorth,'numeric_blocks':len(DATA['blocks']),'worst_block_size':worst,'scope':'complete finite evolution gate stream; proof via rational commutator sums and exact primitive identities; block numerical comparison not hardware or 18-qubit statevector simulation'}

if __name__=='__main__':
    a=choose_eco();b=full(); j={'baseline':str(baseline),'E':str(E),'T':1,'offdiag_row_norm':str(O),'vacuum_coupling_upper':str(vac),'weighted_offdiag_upper':str(weighted_off),'economy':a,'full':b}
    (P/'r06_field_compile.json').write_text(json.dumps(j,indent=2)+'\n')
    for name,x in [('economy',a),('full',b)]:print(name,{k:v for k,v in x.items() if k not in ('code_to_r05_basis_id','bucket_energies','grid_edges')})
