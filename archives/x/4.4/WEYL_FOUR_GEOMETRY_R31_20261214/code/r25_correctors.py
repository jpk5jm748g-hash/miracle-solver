"""Exact noncommuting Gaussian corrector trial spaces, using R24 kernel arithmetic."""
from r24_hermite_moments import *
from itertools import product
from math import lcm

def split(rows, which):
    out=[{} for _ in range(4)]
    for x,row in enumerate(rows):
        for (v,H,d),A in row.items():
            if which=='V':
                if v!=O:
                    for p,sign in [(O,1),(v,-1)]:
                        for H1,m in mult_xi(H,p):insert(out[x],(v,H1,d+1),sc(A,(2*sign*m,0)))
                continue
            insert(out[x],(v,H,d),sc(add(mat(Z,A),neg(mat(A,Z))),(-4,0)))
            for j,s,e in DIRS:
                w=plus(v,e)
                insert(out[x],(w,H,d),neg(mat(A,hop(x+v[0],j,s))))
                y=(x-e[0])%4
                insert(out[y],(w,shift(H,e),d),mat(hop(y,j,s),A))
    shift.cache_clear();mult_xi.cache_clear()
    return out

def evaluated(rows,s):
    out=[{} for _ in range(4)]
    dmax=max((d for row in rows for (_,_,d) in row),default=0)
    for x,row in enumerate(rows):
        for (v,H,d),A in row.items():insert(out[x],(v,H),sc(A,(s.numerator**d*s.denominator**(dmax-d),0)))
    return out

def dot(A,B):
    val=0
    for a,b in zip(A,B):
        if len(a)>len(b):a,b=b,a
        for (v,H),X in a.items():
            Y=b.get((v,H))
            if Y is not None:val+=prod(factorial(m) for _,m in H)*sum(i*k+j*l for (i,j),(k,l) in zip(X,Y))
    return Q(val,16)

def optimum(base, cols):
    g=[[dot(a,b) for b in cols] for a in cols]; v=[dot(base,a) for a in cols]; active=[]
    for j in range(len(cols)):
        if not active: pivot=g[j][j]
        else:
            x=solve([[g[i][k] for k in active] for i in active],[g[i][j] for i in active]);pivot=g[j][j]-sum(g[j][i]*a for i,a in zip(active,x))
        assert pivot>=0
        if pivot>0:active.append(j)
    x=solve([[g[i][j] for j in active] for i in active],[v[i] for i in active])
    R=dot(base,base)-sum(v[i]*a for i,a in zip(active,x));assert R>=0
    return R,active,x

def main():
    root=Path(__file__).resolve().parents[1]; start=time.monotonic();base=initial();rows=base
    kry=[]
    for n in range(1,7):
        rows=advance(rows)
        if n%2==0:kry.append(rows)
    cols=[];labels=[]
    for length in (1,3):
        for w in product('0V',repeat=length):
            a=base
            for c in w:a=split(a,c)
            cols.append(advance(a));labels.append('C '+''.join(reversed(w)))
    old=json.loads((root/'data/r24_moments.json').read_text());records=[]
    for s in [Q(1,4),Q(1),Q(4),Q(128)]:
        ev=lambda a:evaluated(a,s)
        B=ev(base); K=list(map(ev,kry)); W=list(map(ev,cols)); r0,_,_=optimum(B,K)
        ref=next(x for x in old['certificates'] if x['sigma_over_t']==str(s));assert r0==Q(ref['corrector_bounds'][-1]['upper_squared'])
        r1,_,_=optimum(B,W[:2]);r2,_,_=optimum(B,W);r3,active,coef=optimum(B,K+W)
        assert r3<=min(r0,r2)<=1 and r2<=r1<=1
        den=lcm(*(x.denominator for x in coef)); residual=[{k:sc(a,(den,0)) for k,a in row.items()} for row in B]
        for j,c in zip(active,coef):
            f=int(c*den)
            for x,row in enumerate((K+W)[j]):
                for key,a in row.items():insert(residual[x],key,sc(a,(-f,0)))
        assert dot(residual,residual)/den**2==r3
        assert all(dot(residual,(K+W)[j])==0 for j in active)
        records.append(dict(s=str(s),r24=str(r0),split_order1=str(r1),split_order3=str(r2),combined=str(r3),combined_float=float(r3),rank=len(active),trial_labels=['C^2','C^4','C^6']+labels,active=active,coefficients=[str(-x) for x in coef]))
        print(s,float(r0),float(r1),float(r2),float(r3),'rank',len(active),flush=True)
    (root/'data/r25_correctors.json').write_text(json.dumps(dict(records=records,scope='Exact rational variational upper bounds on invariant current; no zero-limit claim.',runtime_s=time.monotonic()-start),indent=2)+'\n')
if __name__=='__main__':main()
