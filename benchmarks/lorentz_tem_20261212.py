"""Standard passive, axially layered PEC TEM transfer; generic synthetic benchmark."""
from flint import arb, acb, ctx
import flint, sys, json, hashlib, csv
from pathlib import Path
ctx.prec=160
j=acb(0,1); zero=acb(0); one=acb(1)
f0=arb(10**8); k=2*arb.pi()*f0/299792458
ell=arb(1)/2000; L=arb(100)
def mm(A,B):
    return [A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]]
def layer(x):
    d=1-(x/100)**2+j*x/5000
    eps=1+(arb(11)/10)/d
    ep=-(arb(11)/10)*(-2*x/10000+j/5000)/d**2
    n=eps.sqrt(); np=ep/(2*n)
    z=1/n; zp=-np/n**2
    y=j*k*ell*x*n; yp=j*k*ell*(n+x*np)
    ch=y.cosh(); sh=y.sinh()
    a=(z+1/z)/2; b=(1/z-z)/2
    ap=zp*(1-1/z**2)/2; bp=-zp*(1+1/z**2)/2
    return [ch+a*sh,b*sh,-b*sh,ch-a*sh],[yp*sh+ap*sh+a*yp*ch,bp*sh+b*yp*ch,-bp*sh-b*yp*ch,yp*sh-ap*sh-a*yp*ch]
def check(x):
    S,Sp=layer(x)
    M=[one,zero,zero,one]; D=[zero]*4
    for i in range(20):
        l=arb(5*i)+arb(9999)/4000
        p=[-j*k*ell,j*k*(2*l+ell),-j*k*(2*l+ell),j*k*ell]
        phase=[(v*x).exp() for v in p]
        A=[s*v for s,v in zip(S,phase)]
        B=[(sp+s*q)*v for sp,s,q,v in zip(Sp,S,p,phase)]
        D=[a+b for a,b in zip(mm(D,A),mm(M,B))]
        M=mm(M,A)
    assert abs(M[0])>0
    T=abs(1/M[0])**2; R=abs(M[2]/M[0])**2
    tau=(k*L+(D[0]/M[0]).imag)*arb(10)/(2*arb.pi())
    return T,R,tau
N=16384
# Exact rational centers and radii enclose all cells of [19/20,21/20].
lowT=arb("0.9999"); highR=arb("0.000003")
loTau=arb("333.57"); hiTau=arb("333.60")
out=Path("certificate")
out.mkdir(exist_ok=True)
with (out/"cells.csv").open("w") as f:
    w=csv.writer(f); w.writerow(["cell","T_ball","R_ball","tau_ns_ball"])
    for i in range(N):
        x=arb(19)/20+arb(2*i+1)/(20*N)+arb(0,arb(1)/(20*N))
        T,R,tau=check(x)
        assert T>lowT and R<highR and tau>loTau and tau<hiTau,(i,T,R,tau)
        w.writerow([i,T,R,tau])
summary={"cells":N,"precision":ctx.prec,"python":sys.version,"python_flint":flint.__version__,
         "strict_T_lower":str(lowT),"strict_R_upper":str(highR),"strict_tau_ns_lower":str(loTau),
         "strict_tau_ns_upper":str(hiTau),"cells_sha256":hashlib.sha256((out/"cells.csv").read_bytes()).hexdigest()}
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("PASS continuous frequency band [0.95,1.05]",json.dumps(summary))
