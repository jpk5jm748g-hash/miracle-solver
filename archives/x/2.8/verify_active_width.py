#!/usr/bin/env python3
"""Exact finite checks of the active-width Clifford reduction.
No general QPCP, PCP-of-proximity, or external solver is implemented here.
Requires Python 3 and SymPy. Run: python verify_active_width.py
"""
import itertools as it
import json, random
from fractions import Fraction as Q
from pathlib import Path
import sympy as sp

# Unsigned vectors: lower n bits X, upper n bits Z. Y has both.
def vector(s):
    n=len(s)
    return sum((c in 'XY')<<i for i,c in enumerate(s)) | sum((c in 'ZY')<<(n+i) for i,c in enumerate(s))
def string(v,n):
    return ''.join('IXZY'[((v>>i)&1)+2*((v>>(n+i))&1)] for i in range(n))
def pairing(a,b,n):
    mask=(1<<n)-1
    return (((a&mask)&(b>>n)).bit_count()+((b&mask)&(a>>n)).bit_count())%2

def basis(vs):
    rows={}; out=[]
    for v in vs:
        u=v
        while u:
            k=u.bit_length()-1
            if k in rows: u^=rows[k]
            else: rows[k]=u; out.append(v); break
    return out

def symplectic_split(vs,n):
    vs=basis(vs); pairs=[]
    while True:
        pivot=next(((i,j) for i in range(len(vs)) for j in range(i+1,len(vs)) if pairing(vs[i],vs[j],n)),None)
        if pivot is None: return pairs,vs
        i,j=pivot; p,q=vs[i],vs[j]; pairs.append((p,q))
        vs=[v^(p if pairing(v,q,n) else 0)^(q if pairing(v,p,n) else 0) for t,v in enumerate(vs) if t not in (i,j)]

# Paulis are Hermitian tensor strings with a separate phase i**phase.
TAB={('X','Y'):(1,'Z'),('Y','Z'):(1,'X'),('Z','X'):(1,'Y'),('Y','X'):(3,'Z'),('Z','Y'):(3,'X'),('X','Z'):(3,'Y')}
def mul(a,b):
    ph=(a[0]+b[0])%4; out=[]
    for x,y in zip(a[1],b[1]):
        if x=='I': c=y
        elif y=='I': c=x
        elif x==y: c='I'
        else: p,c=TAB[x,y]; ph=(ph+p)%4
        out.append(c)
    return ph,''.join(out)

def conj(a,g):
    ph,s=a; s=list(s); typ,*idx=g; i=idx[0]
    if typ=='H':
        if s[i]=='Y': ph+=2
        s[i]={'I':'I','X':'Z','Z':'X','Y':'Y'}[s[i]]
    elif typ=='S':
        if s[i]=='Y': ph+=2
        s[i]={'I':'I','X':'Y','Y':'X','Z':'Z'}[s[i]]
    elif typ=='SWAP':
        j=idx[1]; s[i],s[j]=s[j],s[i]
    elif typ=='CX':
        j=idx[1]; x,y=s[i],s[j]
        # CNOT images: XI->XX, YI->YX, ZI->ZI; IX->IX, IY->ZY, IZ->ZZ.
        a0={'I':'II','X':'XX','Y':'YX','Z':'ZI'}[x]
        b0={'I':'II','X':'IX','Y':'ZY','Z':'ZZ'}[y]
        d,t=mul((0,a0),(0,b0)); ph+=d; s[i],s[j]=t
    else: raise ValueError(g)
    return ph%4,''.join(s)

def components(strings):
    strings=sorted(set(strings)-{'I'*len(strings[0])}); n=len(strings[0]) if strings else 0
    vs=[vector(s) for s in strings]; seen=set(); groups=[]
    for i in range(len(vs)):
        if i in seen: continue
        seen.add(i); todo=[i]; c=[]
        while todo:
            j=todo.pop(); c.append(strings[j]);
            for k in range(len(vs)):
                if k not in seen and pairing(vs[j],vs[k],n): seen.add(k); todo.append(k)
        groups.append(c)
    return groups

def canonicalize(strings,n=None):
    if n is None: n=len(strings[0])
    groups=components(strings) if strings else []
    pairs=[]; radical=[]; active_by_string={}; comp_info=[]
    for c in groups:
        ps,rs=symplectic_split([vector(s) for s in c],n)
        active=tuple(range(len(pairs),len(pairs)+len(ps)))
        pairs+=ps; radical+=rs; comp_info.append((len(c),len(ps)))
        for s in c: active_by_string[s]=active
    radical=basis(radical); r=len(pairs); t=len(radical)
    assert r+t<=n
    # All pairs are mutually orthogonal except within each pair; all radical vectors commute.
    order=[u for p in pairs for u in p]+radical
    assert len(basis(order))==len(order)
    for a,u in enumerate(order):
        for b,v in enumerate(order):
            assert pairing(u,v,n)==int(a<2*r and b==(a^1))
    assert len(basis([vector(s) for s in strings]))==2*r+t
    work=[(0,string(v,n)) for v in order]
    images=[(0,s) for s in strings]; gates=[]
    def apply(g):
        nonlocal work,images
        gates.append(g); work=[conj(a,g) for a in work]; images=[conj(a,g) for a in images]
    def move_to_z(row,i):
        for j in range(i,n):
            c=work[row][1][j]
            if c=='Y': apply(('S',j))
            if work[row][1][j]=='X': apply(('H',j))
        if work[row][1][i]=='I':
            j=next(j for j in range(i+1,n) if work[row][1][j]=='Z'); apply(('SWAP',i,j))
        for j in range(i+1,n):
            if work[row][1][j]=='Z': apply(('CX',j,i))
        assert work[row][1][i:]=='Z'+'I'*(n-i-1)
    for i in range(r):
        move_to_z(2*i,i)
        row=2*i+1
        assert work[row][1][i] in 'XY'
        if work[row][1][i]=='Y': apply(('S',i))
        for j in range(i+1,n):
            c=work[row][1][j]
            if c=='Y': apply(('S',j))
            if work[row][1][j]=='Z': apply(('H',j))
            if work[row][1][j]=='X': apply(('CX',i,j))
        assert work[row][1]=='I'*i+'X'+'I'*(n-i-1)
        assert work[2*i][1]=='I'*i+'Z'+'I'*(n-i-1)
    for a in range(t):
        i=r+a; row=2*r+a
        # Clear earlier Z entries by row operations (no physical operation).
        for j in range(r,i):
            if work[row][1][j]=='Z': work[row]=mul(work[row],work[2*r+j-r])
        move_to_z(row,i)
        assert work[row][1]=='I'*i+'Z'+'I'*(n-i-1)
    for s,(phase,image) in zip(strings,images):
        assert phase%2==0
        assert all(c in 'IZ' for c in image[r:r+t])
        assert all(c=='I' for c in image[r+t:])
        allowed=set(active_by_string.get(s,()))
        assert all(c=='I' or i in allowed for i,c in enumerate(image[:r]))
    return {'r':r,'t':t,'components':comp_info,'gates':gates,'images':images,'active_by_string':active_by_string}

I=sp.eye(2); X=sp.Matrix([[0,1],[1,0]]); Y=sp.Matrix([[0,-sp.I],[sp.I,0]]); Z=sp.diag(1,-1)
PM={'I':I,'X':X,'Y':Y,'Z':Z}
def pauli(s,phase=0):
    return sp.I**phase * (sp.kronecker_product(*(PM[c] for c in s)) if s else sp.ones(1,1))
def gate_matrix(g,n):
    typ,*idx=g; i=idx[0]
    if typ in ['H','S']:
        A=sp.Matrix([[1,1],[1,-1]])/sp.sqrt(2) if typ=='H' else sp.diag(1,sp.I)
        return sp.kronecker_product(*(A if j==i else I for j in range(n)))
    j=idx[1]; A=sp.zeros(2**n)
    for v in range(2**n):
        bits=list(f'{v:0{n}b}')
        if typ=='SWAP': bits[i],bits[j]=bits[j],bits[i]
        elif bits[i]=='1': bits[j]='1' if bits[j]=='0' else '0'
        A[int(''.join(bits),2),v]=1
    return A

def exact_operator_checks():
    # Nontrivial Clifford conjugated family: two active blocks, two central bits.
    base=['XIII','ZIII','IXII','IZII','IIZI','IIIZ','XIZI','IZIZ']
    scramble=[('CX',0,2),('H',2),('S',0),('CX',1,3),('H',1),('SWAP',0,3)]
    source=[]; source_ph=[]
    for s in base:
        a=(0,s)
        for g in scramble: a=conj(a,g)
        source_ph.append(a[0]); source.append(a[1])
    info=canonicalize(source); n=4
    W=sp.eye(2**n)
    for g in info['gates']: W=gate_matrix(g,n)*W
    W=sp.simplify(W)
    assert sp.simplify(W*W.H)==sp.eye(2**n)
    for s,(p,u) in zip(source,info['images']): assert sp.simplify(W*pauli(s)*W.H-pauli(u,p))==sp.zeros(2**n)
    # Contexts consist of commuting projectors. Both active blocks appear; per context at most one.
    contexts=[[0,4,5,6],[1,4,5],[2,4,5],[3,4,5,7]]
    F=sp.zeros(2**n); Ft=sp.zeros(2**n); widths=[]
    for context in contexts:
        A=sp.eye(2**n); B=sp.eye(2**n); vectors=[]
        for i in context:
            P=pauli(source[i],source_ph[i]); p,u=info['images'][i]; P2=pauli(u,p+source_ph[i]); vectors.append(vector(source[i]))
            A=A*(sp.eye(2**n)+P)/2; B=B*(sp.eye(2**n)+P2)/2
        assert all(pairing(a,b,n)==0 for a in vectors for b in vectors)
        assert A*A==A and A==A.H
        assert B*B==B and B==B.H
        F+=sp.eye(2**n)-A; Ft+=sp.eye(2**n)-B
        widths.append(len(set().union(*(set(info['active_by_string'].get(source[i],())) for i in context))))
    F/=len(contexts); Ft/=len(contexts)
    assert sp.simplify(W*F*W.H-Ft)==sp.zeros(2**n)
    assert info['r']==2 and info['t']==2 and widths==[1,1,1,1]
    # Reconstruct sector matrices from signs, independently of full matrix compression.
    sector_checks=0
    for z in it.product((0,1),repeat=info['t']):
        A=sp.zeros(2**info['r'])
        for context in contexts:
            B=sp.eye(2**info['r'])
            for i in context:
                p,u=info['images'][i]; phase=p+source_ph[i]+2*sum(b for b,c in zip(z,u[info['r']:]) if c=='Z')
                B=B*(sp.eye(2**info['r'])+pauli(u[:info['r']],phase))/2
            A+=sp.eye(2**info['r'])-B
        A/=len(contexts)
        indices=[int(''.join(map(str,q+z)),2) for q in it.product((0,1),repeat=info['r'])]
        assert A==Ft.extract(indices,indices); sector_checks+=1
    return {'n':n,'active_pairs':info['r'],'central_bits':info['t'],'widths':widths,'clifford_gates':len(info['gates']),'exact_pauli_conjugations':len(source),'exact_context_projections':len(contexts),'exact_sector_reconstructions':sector_checks}

def verify():
    rng=random.Random(20261128); cases=0; conjugations=0
    for n in range(1,9):
        for trial in range(30):
            S=[''.join(rng.choice('IXYZ') for _ in range(n)) for _ in range(rng.randint(1,4*n+1))]
            info=canonicalize(S,n)
            # Check all commutator pairings, and an inverse-circuit round trip on every string.
            for i,(p,a) in enumerate(info['images']):
                for j,(q,b) in enumerate(info['images']): assert pairing(vector(S[i]),vector(S[j]),n)==pairing(vector(a),vector(b),n)
                image=(p,a)
                for g in reversed(info['gates']):
                    for _ in range(3 if g[0]=='S' else 1): image=conj(image,g)
                assert image==(0,S[i]); conjugations+=1
            cases+=1
    exact=exact_operator_checks()
    # Scalable noncommuting long contexts: one active Pauli factor and many central checks.
    widths=[]
    for b,c in [(4,6),(12,20),(20,30)]:
        n=b+c; S=[]
        for j in range(b):
            for p in 'XZ': S.append('I'*j+p+'I'*(n-j-1))
        S+=['I'*(b+j)+'Z'+'I'*(c-j-1) for j in range(c)]
        info=canonicalize(S); w=max(len(set().union(*(set(info['active_by_string'].get(s,())) for s in [p]+S[2*b:]))) for p in S[:2*b])
        assert info['r']==b and info['t']==c and w==1
        widths.append({'n':n,'contexts':2*b,'long_context_length':c+1,'active_width':w,'active_pairs':b})
    # General family not covered: all-X and all-Z contexts each use every active component.
    n=8; S=['I'*j+p+'I'*(n-j-1) for p in 'XZ' for j in range(n)]
    info=canonicalize(S); w=len(set().union(*(set(info['active_by_string'][s]) for s in S[:n])))
    assert info['r']==n and info['t']==0 and w==n
    # Exact error budget: rational repair and dropped-wide-context midpoint.
    budget_checks=0
    for d in [1,2,4,8,16]:
        for tau in [Q(1,64),Q(1,128),Q(3,200)]:
            h=tau/(4*d); z=2*d*h
            assert z==tau/2 and 2*z/(1+2*z)<=tau
            for beta in [Q(0),Q(1,100),Q(1,64)]:
                E=beta/2+tau; assert 2*(Q(1,32)-E/2)==Q(1,16)-E; budget_checks+=1
    # One non-Pauli rational projection and exact repaired quantized sector.
    B=sp.Matrix([[sp.Rational(9,25),sp.Rational(12,25)],[sp.Rational(12,25),sp.Rational(16,25)]])
    assert B*B==B
    tau=sp.Rational(1,64); d=2; h=tau/(4*d); z=tau/2
    C=B.applyfunc(lambda x:h*sp.floor(x/h+sp.Rational(1,2))); D=(C+z*sp.eye(2))/(1+2*z)
    def psd2(A): return A==A.H and A[0,0]>=0 and A[1,1]>=0 and A.det()>=0
    for A in [D,sp.eye(2)-D,tau*sp.eye(2)+D-B,tau*sp.eye(2)+B-D]: assert psd2(A)
    return {'status':'PASS','random_symplectic_instances':cases,'signed_roundtrip_checks':conjugations,'exact_matrix_example':exact,'scalable_families':widths,'unbounded_width_example':{'n':n,'active_width':w},'exact_error_budget_checks':budget_checks,'non_Pauli_exact_PSD_checks':4,'scope':'Finite tests of the Clifford/sector construction and repair; not a test or implementation of the external asymptotic PCPP theorem or general QPCP.'}
if __name__=='__main__':
    result=verify(); out=Path(__file__).with_name('ACTIVE_WIDTH_FINITE_CHECKS.json'); out.write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
