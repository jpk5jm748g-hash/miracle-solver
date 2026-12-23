#!/usr/bin/env python3
"""Exact infinitesimal Hermite trace-form tests, no floating point.
The generic quotient implementation is intended for small systems.
Run from the package root: python code/verify_r30.py
"""
import itertools,json,platform,time
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
T=s.Symbol('t'); K=s.QQ.frac_field(T)

def sign(a):
    if not a: return 0
    def low(p): return min(p.terms(),key=lambda t:t[0])[1]
    return 1 if low(a.numer)*low(a.denom)>0 else -1

def inertia(A):
    A=[list(row) for row in A]; pos=neg=zero=0
    while A:
        m=len(A); i=next((i for i in range(m) if A[i][i]),None)
        if i is None:
            pair=next(((i,j) for i in range(m) for j in range(i+1,m) if A[i][j]),None)
            if pair is None: zero+=m; break
            # congruence: replace basis e_i by e_i+e_j
            i,j=pair
            for k in range(m): A[k][i]+=A[k][j]
            for k in range(m): A[i][k]+=A[j][k]
        a=A[i][i]; z=sign(a); assert z
        pos+=z>0; neg+=z<0
        ids=[j for j in range(m) if j!=i]
        A=[[A[j][k]-A[j][i]*A[i][k]/a for k in ids] for j in ids]
    return [pos,neg,zero]

class Quotient:
    def __init__(self,gens,xx,limits):
        self.xx=xx; self.G=s.groebner(gens,*xx,domain=K,order='grlex');
        self.mons=list(itertools.product(*(range(m) for m in limits))); self.D=len(self.mons)
        self.idx={m:i for i,m in enumerate(self.mons)}
        assert set(g.LM(order=self.G.order).exponents for g in self.G.polys)=={tuple(limits[i] if i==j else 0 for i in range(len(xx))) for j in range(len(xx))}
        self.basis=[s.prod(x**e for x,e in zip(xx,m)) for m in self.mons]
        self.cache={}; self.count=0
    def red(self,p):
        return s.Poly(self.G.reduce(p)[1],*self.xx,domain=K)
    def trace(self,p):
        p=self.red(p); ans=K.zero
        for mo,c in p.rep.terms():
            if mo not in self.cache:
                b=self.basis[self.idx[mo]]; tr=K.zero
                for k,a in enumerate(self.basis):
                    v=self.red(b*a)
                    tr+=dict(v.rep.terms()).get(self.mons[k],K.zero)
                self.cache[mo]=tr
            ans+=c*self.cache[mo]
        return ans
    def sig(self,p):
        b=self.red(p).as_expr(); A=[[K.zero]*self.D for _ in range(self.D)]
        for i in range(self.D):
            for j in range(i,self.D): A[i][j]=A[j][i]=self.trace(b*self.basis[i]*self.basis[j])
        ans=inertia(A); self.count+=1
        return ans[0]-ans[1],ans
    def count_ge(self,preds):
        # indicator of b>=0: 1 + sign(b)/2 - sign(b)^2/2
        result=s.Rational(0); details=[]
        for powers in itertools.product(range(3),repeat=len(preds)):
            c=s.prod([s.Integer(1),s.Rational(1,2),s.Rational(-1,2)][k] for k in powers)
            sig, inert=self.sig(s.prod(p**k for p,k in zip(preds,powers)))
            result+=c*sig; details.append({'powers':powers,'signature':sig,'inertia':inert})
        assert result.is_Integer and result>=0
        return int(result),details

def make_case(name, F, xx, reg, budget, limits, extra=(), expected=None):
    g=F+T*reg; Q=Quotient([s.diff(g,x) for x in xx],xx,limits)
    c,details=Q.count_ge([budget*T-g,*extra]); assert (c>0)==expected
    print(name,'D=',Q.D,'accepted=',c,'trace forms=',Q.count,flush=True)
    return {'name':name,'dimension':Q.D,'positive_decision':c>0,'accepted_critical_points':c,'trace_forms':details,'objective':str(g),'budget':budget}

def run():
    x,y,w=s.symbols('x y w'); cases=[]
    # Full qubit objective is reduced analytically to w=x^2=y^2>=0 in R29.
    # F at a zero of this polynomial is zero in the full chart.
    cases.append(make_case('SIC d=2 reduced exact',3*(4*w*w-8*w+1)**2,[w],2*w**5,2,[4],[w],True))
    cases.append(make_case('positive minimum (NO)',(x*x-1)**2+1,[x],x**6,1,[5],[],False))
    cases.append(make_case('real zeros (YES)',(x*x-1)**2,[x],x**6,1,[5],[],True))
    cases.append(make_case('complex zeros only (NO)',(x*x+1)**2,[x],x**6,1,[5],[],False))
    cases.append(make_case('nonreduced zero and equality budget (YES)',x**4,[x],x**6,0,[5],[],True))
    cases.append(make_case('two-coordinate regularization (YES)',(x-1)**2+(y+1)**2,[x,y],x**4+y**4,2,[3,3],[],True))
    # Explicit off-diagonal inertia and infinitesimal sign tests.
    assert inertia([[K.zero,K.one],[K.one,K.zero]])==[1,1,0]
    assert sign(K.from_sympy((T-2*T*T)/(T**3)))==1
    assert sign(K.from_sympy((T-T*T)/(T**2-T)))==-1
    # Exact independent reduced witness: w0 is small positive root, w in (0,1/2).
    pol=4*w*w-8*w+1; assert s.Poly(pol,w).count_roots(0,s.Rational(1,2))==1
    for p in range(2):
        for k in range(2):
            a,b=s.symbols('a b',real=True); z=[1,a+s.I*a]; N=1+2*a*a
            v=s.expand(3*sum(z[j]*s.conjugate(z[(j+p)%2])*s.conjugate(z[(j+k)%2])*z[(j+p+k)%2] for j in range(2))-(int(p==0)+int(k==0))*N*N)
            assert s.rem(v,4*a**4-8*a*a+1,a)==0
    result={'environment':{'python':platform.python_version(),'sympy':s.__version__},'cases':cases,'form_count':sum(len(c['trace_forms']) for c in cases),'inertia_sign_regressions':3,'qubit_witness_quartics':4,'scope':'Reduced qubit and small synthetic systems only. No full 81-dimensional infinitesimal trace run, no high-dimensional solver run.'}
    out=Path(__file__).resolve().parent.parent/'certificates/r30_exact.json';out.write_text(json.dumps(result,indent=2)+'\n'); print('PASS',result['form_count'],'exact trace forms')
if __name__=='__main__': run()
