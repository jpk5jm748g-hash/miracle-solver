"""Optional independent QuTiP check. Not executed if QuTiP is unavailable."""
from verify import *
import qutip as qt

def run():
    n=4; ws=[word(n,[(i,'X')]) for i in range(n)]+[word(n,[(i,'Z'),(i+1,'Z')]) for i in range(n-1)]; h=np.array([.19,-.16,.11,.21,.20,-.18,.14]); pa={'I':qt.qeye(2),'X':qt.sigmax(),'Y':qt.sigmay(),'Z':qt.sigmaz()}
    H=sum(a*qt.tensor([pa[c] for c in w]) for a,w in zip(h,ws)); psi=qt.tensor([qt.basis(2,0)]*n); A=qt.tensor([pa[c] for c in word(n,[(0,'Z')])]); times=np.linspace(0,1,11); out=qt.sesolve(H,psi,times,e_ops=[A],options={'atol':1e-11,'rtol':1e-11}); rows=[]
    hd=ham(ws,h); v=psi.full().ravel()
    for t,q in zip(times,out.expect[0]):
        x=uni(hd,t)@v; ref=np.vdot(x,A.full()@x).real; err=abs(q-ref);assert err<1e-8;rows.append(dict(time=t,qutip=float(q),scipy=float(ref),abs_error=float(err)))
    write_csv('qutip_check.csv',rows)
if __name__=='__main__':run()
