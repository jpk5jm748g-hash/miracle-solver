from flint import arb,ctx
import flint,os,platform
ctx.prec=160
print("Python",platform.python_version(),"python-flint",flint.__version__,"SHA",os.getenv("GITHUB_SHA"))
G=[(i,j) for i in range(-3,4) for j in range(-3,4)]
n=len(G)
r=arb(1)/5
cache={}
for i,j in G:
    for u,v in G:
        m=(i-u)**2+(j-v)**2
        if m not in cache:
            z=2*arb.pi()*r*arb(m).sqrt()
            cache[m]=11*arb.pi()*r*r*(1 if m==0 else 2*z.bessel_j(1)/z)+(1 if m==0 else 0)
M=[[cache[(i-u)**2+(j-v)**2] for u,v in G] for i,j in G]
def inertia(kx,ky,f,shift):
    lam=f*f
    A=[[-lam*M[i][j] for j in range(n)] for i in range(n)]
    for i,(u,v) in enumerate(G):
        A[i][i]+=(kx+u)**2+(ky+v)**2-shift
    active=list(range(n)); neg=0
    for _ in range(n):
        p=max(active,key=lambda i:abs(float(A[i][i].mid())))
        pivot=A[p][p]
        assert pivot>0 or pivot<0, (kx,ky,f,pivot)
        neg+=int(pivot<0)
        active.remove(p)
        for ii,i in enumerate(active):
            a=A[i][p]/pivot
            for j in active[ii:]:
                A[j][i]=A[i][j]=A[i][j]-a*A[p][j]
    return neg
lo=arb(295)/1000
hi=arb(365)/1000
s=arb(51)/1000
assert hi**4*(arb(11)/2)**2/((arb(7)/2)**2-12*hi**2)<s
cells=0
for i in range(21):
    for j in range(i+1):
        x,y=arb(i)/40,arb(j)/40
        assert inertia(x,y,lo,arb(0))==1
        assert inertia(x,y,hi,s)==1
        cells+=1
print("CERTIFIED_INERTIA_PAIRS",cells)
print("N",n,"frequency thresholds",lo,hi,"upper tail correction",s)
print("PASS: every interval LDL pivot has a certified sign; 462 matrix inertias")
