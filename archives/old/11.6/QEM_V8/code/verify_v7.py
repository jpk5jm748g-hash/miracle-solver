"""Local numerical proposals and exact 2x2 Gram-tree certificates."""
from pathlib import Path
from fractions import Fraction as F
import json, numpy as np
from scipy.optimize import minimize, minimize_scalar
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
S=np.array([[1.,1.],[0.,1.]]); E=np.diag([1.,0.]); eta=.95; q=1-eta

def nodes(n):return [format(j,f'0{k}b') if k else '' for k in range(n+1) for j in range(2**k)]
def onlyloss(h):return '0' not in h

def layout(n):
    hs=nodes(n); internal=hs[:2**n-1]; leaves=hs[2**n-1:]; idx={}; z=0
    for h in internal:
        d=1 if onlyloss(h) else 3; idx[h]=slice(z,z+d);z+=d
    return internal,leaves,idx,z

def unpack(x,n):
    internal,leaves,idx,z=layout(n); G={'':E.copy()}; M={}
    for h in internal:
        v=x[idx[h]]; m=np.diag([v[0],0.]) if onlyloss(h) else np.array([[v[0],v[1]],[v[1],v[2]]]);M[h]=m
        G[h+'0']=G[h]-m+eta*S.T@m@S;G[h+'1']=q*m
    return G,M,internal,leaves

def base(n,p):
    internal,leaves,idx,z=layout(n); x=np.zeros(z);G={'':E.copy()}
    for h in internal:
        m=p*G[h];x[idx[h]]=[m[0,0]] if onlyloss(h) else [m[0,0],m[0,1],m[1,1]]
        G[h+'0']=G[h]-m+eta*S.T@m@S;G[h+'1']=q*m
    return x

def value(G,leaves):return sum(g[1,1]-g[0,1]**2/max(g[0,0],1e-20) for h in leaves for g in [G[h]])
def optimize(n,mu):
    internal,leaves,idx,z=layout(n); scales=np.ones(z)
    for h in internal:scales[idx[h]]=q**h.count('1')
    def obj(y):
        G,M,_,_=unpack(y*scales,n);return -value(G,leaves)
    def cons(y):
        G,M,_,_=unpack(y*scales,n);c=[mu-sum(m[0,0] for m in M.values())]
        for h,m in M.items():
            a=G[h];scale=q**h.count('1')
            for g in (m,a-m):
                if onlyloss(h):c.append(g[0,0]/scale)
                else:c.extend(np.linalg.eigvalsh(g/scale))
        return np.array(c)
    r=minimize(obj,base(n,mu/n*.9)/scales,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],options={'maxiter':600,'ftol':1e-11})
    print('proposal',n,r.success,r.message,'QFI',-4*r.fun,'min constraint',min(cons(r.x)),flush=True)
    return r.x*scales

def mat(a=0,b=0,d=0):return (F(a),F(b),F(d))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def mul(a,x):return tuple(a*b for b in x)
def stms(m):a,b,d=m;return (a,a+b,a+2*b+d)
def slst(l):a,b,d=l;return (a+2*b+d,b+d,d)
def psd(x):a,b,d=x;return a>=0 and d>=0 and a*d>=b*b

def exact_tree(n,x,blend=1e-5):
    internal,leaves,idx,z=layout(n);xe=(1-blend)*x+blend*base(n,.45)
    G={'':mat(1)};M={};ee=F(19,20);qq=1-ee
    for h in internal:
        g=G[h];v=xe[idx[h]];vv=[F(float(t)).limit_denominator(10**12) for t in v];m=mat(vv[0]) if onlyloss(h) else tuple(vv)
        for j in range(60):
            if psd(m) and psd(sub(g,m)):break
            m=mul(F(1,2),add(m,mul(F(1,2),g)))
        else:m=mul(F(1,2),g)
        M[h]=m;G[h+'0']=add(sub(g,m),mul(ee,stms(m)));G[h+'1']=mul(qq,m)
    return G,M,internal,leaves

def arr(m):return np.array([[float(m[0]),float(m[1])],[float(m[1]),float(m[2])]])
def rat(m):return tuple(F(float(t)).limit_denominator(10**10) for t in (m[0,0],m[0,1],m[1,1]))
def mk_dual(G,internal,leaves,lam,eps=1e-9):
    L={};Y={};R={};ee=F(19,20);qq=1-ee
    for h in leaves:
        a,b,d=G[h];r=b/a if a else F(0);R[h]=r;L[h]=mat(r*r,-r,1)
    for h in reversed(internal):
        l0,l1=L[h+'0'],L[h+'1'];H=sub(add(sub(mul(ee,slst(l0)),l0),mul(qq,l1)),mat(lam))
        gg=arr(G[h]);hh=arr(H);w,U=np.linalg.eigh(gg);w=np.maximum(w,eps*max(w[-1],1e-10));root=(U*np.sqrt(w))@U.T;inv=(U/np.sqrt(w))@U.T
        v,Q=np.linalg.eigh(root@hh@root);yy=inv@((Q*np.maximum(v,0))@Q.T)@inv;y=rat(yy);delta=F(1,10**12)
        while not(psd(y) and psd(sub(y,H))):y=add(y,mat(delta,0,delta));delta*=2
        Y[h]=y;L[h]=add(l0,y)
    return L[''][0],Y,R

def cert(n,mu):
    x=optimize(n,float(mu));G,M,internal,leaves=exact_tree(n,x);cost=sum(m[0] for m in M.values())
    if cost>mu:
        f=mu/cost;G={h:add(mul(f,g),mat(1-f) if '1' not in h else mat()) for h,g in G.items()};M={h:mul(f,m) for h,m in M.items()};cost=mu
    low=4*sum(d-b*b/a if a else F(0) for a,b,d in (G[h] for h in leaves))
    def candidate(v):
        lam=F(float(v)).limit_denominator(10**9);u,Y,R=mk_dual(G,internal,leaves,lam);return 4*(u+lam*mu),lam,Y,R
    rr=minimize_scalar(lambda v:float(candidate(v)[0]),bounds=(0,10),method='bounded',options={'xatol':1e-8});up,lam,Y,R=min([candidate(rr.x)]+[candidate(i) for i in range(5)],key=lambda z:z[0]);assert low<=up and cost<=mu
    print('cert',n,float(low),float(up),float(up-low),float(cost),'lambda',float(lam),flush=True)
    return {'N':n,'eta':'19/20','budget':str(mu),'M':{h:list(map(str,m)) for h,m in M.items()},'leaf_r':{h:str(r) for h,r in R.items()},'Y':{h:list(map(str,y)) for h,y in Y.items()},'lambda':str(lam),'lower':str(low),'upper':str(up),'cost':str(cost),'display':[float(low),float(up),float(up-low),float(cost)]}
if __name__=='__main__':
    out=[]
    for n in (2,3,4):
        out.append(cert(n,F(n,2)));(DATA/'v7_tree_certificates.json').write_text(json.dumps(out,indent=2))
