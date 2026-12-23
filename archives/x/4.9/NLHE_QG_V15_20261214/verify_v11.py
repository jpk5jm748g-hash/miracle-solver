"""V11: exact rational bounds and independent small-matrix checks.
No external solver, experimental data, or certified floating-point claims.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product, permutations
import json, csv, math, sys
import numpy as np
from math import factorial
P=Path(__file__).resolve().parent
# Exact inequalities in the divergent correlation-length sequence.
assert sum(F(5,2)**j/factorial(j) for j in range(6))>10
assert F(7*2,2*27)<1  # zeta(3)<2, pi>3
# For z>=800, z^4/384 >= 4(1+z+z^2) by z^4/384 >= 12 z^2.
assert F(800**2,384)>12
assert F(800**4,384)>896
assert 64*F(3*4,64)<64 and F(3*4,64)<F(1,4)
eta0=F(1,10**8); s=F(1,10**5); beta=10**6
assert F(beta,4)+3/eta0<=4/eta0
# For all l>=8, R=44800*l/eta+4 <=45000*l/eta.
assert 4<=200*8/eta0
# Relative to eta^{-1}, both truncation and covariance errors.
local=12*beta**2*eta0**18
cov=288*s*45000**5/F(10**33)
clean=3840*eta0**2/(1-4*eta0**2)
assert max(local,cov,clean)<F(1,10**10)
assert F(7,10**9)-local-cov-clean>F(6,10**9)
phase_lower=F(19,25)*(2-F(16,97)); phase_upper=4+F(16,97)
assert phase_lower>0
assert F(34,3)*1728/2==9792
print('RATIONAL correlation schedule bounds relative to 1/eta:',float(local),float(cov),float(clean))
print('RATIONAL reflected moment multiplier:',phase_lower, 'upper unweighted flux multiplier:',phase_upper)
# Direct polynomial discriminant check, two sites, with arbitrary fixed disorder offsets.
# Characteristic polynomial from the trace-free 2x2 on-site blocks, one x hopping.
# For a monic quartic use the discriminant resultant via exact determinant of Sylvester matrix.
def det(a):
    a=[[F(x) for x in row] for row in a]; ans=F(1); n=len(a)
    for k in range(n):
        ix=next((i for i in range(k,n) if a[i][k]),None)
        if ix is None:return F(0)
        if ix!=k:a[k],a[ix]=a[ix],a[k];ans=-ans
        pivot=a[k][k];ans*=pivot
        for i in range(k+1,n):
            v=a[i][k]/pivot
            for j in range(k+1,n):a[i][j]-=v*a[k][j]
            a[i][k]=0
    return ans
# det(lambda-H), polynomial coefficients recovered by exact interpolation at integer lambda.
def interp(xs,ys):
    p=[F(0)]*len(xs)
    for i,x in enumerate(xs):
        q=[F(1)]; den=F(1)
        for j,y in enumerate(xs):
            if j==i:continue
            z=[F(0)]*(len(q)+1)
            for k,c in enumerate(q):z[k]-=y*c;z[k+1]+=c
            q=z;den*=x-y
        for k,c in enumerate(q):p[k]+=ys[i]*c/den
    return p

def disc(t,offsets):
    d1,d2=[F(a)+t*(i+1) for i,a in enumerate(offsets)]
    h=[[d1+3,2,0,0],[2,d1-3,1,0],[0,1,d2+3,2],[0,0,2,d2-3]]
    xs=list(range(5)); ys=[det([[F(x)*(i==j)-h[i][j] for j in range(4)] for i in range(4)]) for x in xs]
    c=interp(xs,ys)[::-1]; assert c[0]==1
    dp=[(4-i)*c[i] for i in range(4)]; mat=[]
    for j in range(3):mat.append([0]*j+c+[0]*(2-j))
    for j in range(4):mat.append([0]*j+dp+[0]*(3-j))
    return det(mat)
for offsets in [(0,0),(F(1,3),-F(7,5))]:
    xs=list(range(13)); p=interp(xs,[disc(F(t),offsets) for t in xs]); assert p[8]==52**2 and not any(p[9:]); assert p[8]>0
print('RATIONAL two-site discriminant degree=8 and leading coefficient=2704 PASS')
# Exact synthetic inverse-field reconstruction. Symmetric last two indices.
S=[F(2),F(3),F(3)]; A,B0,C0=F(1,7),F(5,11),-F(3,13)
chi=[[[F(0) for c in range(3)] for b in range(3)] for a in range(3)]
chi[0][0][0]=A
for j in [1,2]:chi[0][j][j]=B0;chi[j][0][j]=chi[j][j][0]=C0

def act(T,u):return [sum(T[a][b][c]*u[b]*u[c] for b in range(3) for c in range(3)) for a in range(3)]
def project(T):return [[[T[a][b][c]-(T[a][b][c]+T[b][a][c]+T[c][a][b])/3 for c in range(3)] for b in range(3)] for a in range(3)]
Hhall=project(chi); kap=2*(B0-C0)/3
for u in product(range(-2,3),repeat=3):
    h=act(Hhall,u);assert sum(x*y for x,y in zip(h,u))==0
    assert h==[kap*(sum(x*x for x in u)*(a==0)-u[0]*u[a]) for a in range(3)]
# Artificial polynomial inverse with quartic errors; Richardson removes them exactly.
def field(t,u):
    q=act(chi,u)
    return [t*u[a]-q[a]/S[a]*t*t+F(a+1,17)*sum(u)**4*t**4 for a in range(3)]
def Q(t,u):
    p,m=field(t,u),field(-t,u); return [-S[a]*(p[a]+m[a])/(2*t*t) for a in range(3)]
e=[[int(i==j) for i in range(3)] for j in range(3)]
u=e+[[x+y for x,y in zip(e[i],e[j])] for i,j in [(0,1),(0,2),(1,2)]]
t=F(1,10);vals=[]
for v in u:
    q=[(4*a-b)/3 for a,b in zip(Q(t/2,v),Q(t,v))];assert q==act(chi,v);vals.append(q)
for ii,(i,j) in enumerate([(0,1),(0,2),(1,2)],3):
    for a in range(3):assert (vals[ii][a]-vals[i][a]-vals[j][a])/2==chi[a][i][j]
# Check the fixed-power formula in both regimes with exact rational squared objectives.
for sx,sp in [(F(3),F(2)),(F(2),F(4)),(F(1),F(4))]:
    y=1/sp if sp<=2*sx else 1/(2*(sp-sx)); obj=lambda z:z*(1/sx+(1-sp/sx)*z)
    target=1/sp**2 if sp<=2*sx else 1/(4*sx*(sp-sx));assert obj(y)==target
    assert all(obj(F(j,100)/sp)<=target for j in range(101))
print('RATIONAL six-direction reconstruction, Hall projection and power maximum PASS')
# Independent matrix recursion / Frechet cancellation.
def box(nx,ny,nz):
    sites=list(product(range(nx),range(ny),range(nz))); n=len(sites)
    ix={r:i for i,r in enumerate(sites)}; sx=np.array([[0.,1.],[1.,0.]]); sz=np.diag([1.,-1.])
    H=np.kron(np.eye(n),2*sx+3*sz)
    for i,r in enumerate(sites):
        for a,T in enumerate([np.array([[0.,0.],[1.,0.]]),sz/2,-sz/2]):
            q=list(r);q[a]+=1;j=ix.get(tuple(q))
            if j is not None:H[2*i:2*i+2,2*j:2*j+2]=T;H[2*j:2*j+2,2*i:2*i+2]=T.T
    coords=np.array(sites,dtype=float); positions=[np.diag(np.repeat(coords[:,a]-coords[:,a].mean(),2)) for a in range(3)]
    return sites,H,positions

def spectral(H,xyz,beta=20,mu=math.sqrt(2)+.002):
    ev,U=np.linalg.eigh(H); x=[U.T@v@U for v in xyz];f=1/(1+np.exp(np.clip(beta*(ev-mu),-700,700)));return ev,x,f

def recurse(ev, X,Y,f,eta):
    gaps=ev[:,None]-ev[None,:];R1=1/(eta+1j*gaps);R2=1/(2*eta+1j*gaps);d=lambda A:1j*(Y@A-A@Y)
    r1=-R1*d(np.diag(f));r2=-R2*d(r1);return r1,r2

def frechet(ev,Y,f,beta):
    N=len(ev); fp=-beta*f*(1-f);fpp=beta**2*f*(1-f)*(1-2*f)
    dd=np.empty((N,N))
    for i in range(N):
        for j in range(N):dd[i,j]=fp[i] if ev[i]==ev[j] else (f[i]-f[j])/(ev[i]-ev[j])
    B=dd*Y; C=np.zeros((N,N))
    for i,j,k in product(range(N),repeat=3):
        a,b,c=sorted([i,j,k],key=lambda z:ev[z]);d2=fpp[a]/2 if ev[a]==ev[c] else (dd[a,b]-dd[b,c])/(ev[a]-ev[c])
        C[i,j]+=d2*Y[i,k]*Y[k,j]
    return B,C
rng=np.random.default_rng(20261201); etas=[.1,.01,.001,.0001,.00001,.000001]; rows=[]; max_identity=0.; max_current_diff=0.; max_comm=0.
for dims in [(2,2,2),(3,2,2)]:
    sites,H0,xyz=box(*dims);n=len(sites);r=np.array(sites);cov0=.05**2*np.exp(-np.sum((r[:,None,:]-r[None,:,:])**2,axis=-1)/2)
    samples=rng.multivariate_normal(np.zeros(n),cov0,16)
    values={eta:[] for eta in etas}
    for d0 in samples:
        ev,x,f=spectral(H0+np.diag(np.repeat(d0,2)),xyz);X,Y=x[:2];gaps=ev[:,None]-ev[None,:]
        Bf,Cf=frechet(ev,Y,f,20);delta=lambda A:1j*(Y@A-A@Y)
        max_comm=max(max_comm,float(np.linalg.norm(1j*gaps*Cf+delta(Bf))))
        for eta in etas:
            r1,r2=recurse(ev,X,Y,f,eta)
            R1=1/(eta+1j*gaps);R2=1/(2*eta+1j*gaps)
            r2c=(1-2*eta*R2)*Cf+eta*R2*delta(R1*Bf)
            v=float(np.real(-2*eta*np.trace(X@r2)/n));vc=float(np.real(-2*eta*np.trace(X@r2c)/n))
            Jx=-1j*gaps*X;vj=float(np.real(np.trace(Jx@r2)/n))
            max_identity=max(max_identity,abs(v-vc));max_current_diff=max(max_current_diff,abs(v-vj));values[eta].append(v)
    for eta,arr in values.items():rows.append([*dims,eta,float(np.mean(arr)),float(np.max(np.abs(arr))),float(np.mean(arr)/eta)])
assert max_identity<1e-11 and max_current_diff<1e-10 and max_comm<1e-8
print('Finite-box numerical cancellation max current difference',max_identity,'polarization residual',max_current_diff,'Frechet commutator residual',max_comm)
with (P/'finite_dc_v11.csv').open('w',newline='') as fp:
    writer=csv.writer(fp);writer.writerow(['nx','ny','nz','eta','mean_chi_16_draws','max_abs_chi_16_draws','mean_chi_over_eta']);writer.writerows(rows)
# Exact degeneracy via assigned repeated eigenvalues, common orthogonal basis of commuting X,Y.
U,_=np.linalg.qr(rng.normal(size=(4,4)));ev=np.array([0.,0.,1.,1.]);X=U.T@np.diag([0,1,2,3])@U;Y=U.T@np.diag([1,0,1,0])@U;f=1/(1+np.exp(4*(ev-.5)))
Bf,Cf=frechet(ev,Y,f,4);mask=ev[:,None]==ev[None,:];Pdb=mask*(1j*(Y@(mask*Bf)-(mask*Bf)@Y));assert np.linalg.norm(Pdb)<1e-14
print('Degenerate eigenspace cancellation numerical check PASS')
# Ensemble symmetry: exact finite group orbit average for a single disorder realization, NOT Gaussian mean.
sites,H0,xyz=box(3,2,2); ix={r:i for i,r in enumerate(sites)}; D=rng.normal(0,.05,len(sites)); eta=.1; qq=[]
for a,b,swap in product([0,1],repeat=3):
    ds=[]
    for xx,yy,zz in sites:
        y=1-yy if a else yy;z=1-zz if b else zz
        if swap:y,z=z,y
        ds.append(D[ix[(xx,y,z)]])
    ev,x,f=spectral(H0+np.diag(np.repeat(ds,2)),xyz);gaps=ev[:,None]-ev[None,:];ans=[]
    for v in u:
        Y=sum(v[i]*x[i] for i in range(3));_,r2=recurse(ev,x[0],Y,f,eta)
        ans.append([float(np.real(-2*eta*np.trace(X@r2)/len(sites))) for X in x])
    qq.append(ans)
q=np.mean(qq,axis=0);T=np.zeros((3,3,3));
for i in range(3):T[:,i,i]=q[i]
for ii,(i,j) in enumerate([(0,1),(0,2),(1,2)],3):T[:,i,j]=T[:,j,i]=(q[ii]-q[i]-q[j])/2
shape=np.zeros_like(T);shape[0,0,0]=T[0,0,0];shape[0,1,1]=shape[0,2,2]=(T[0,1,1]+T[0,2,2])/2
for j in [1,2]:shape[j,0,j]=shape[j,j,0]=(T[1,0,1]+T[2,0,2])/2
symerr=float(np.max(abs(T-shape)));assert symerr<1e-12
print('Finite group orbit all-response tensor symmetry max deviation',symerr)
# Reflection phase independent derivative of complex amplitude on energy shell.
mu=math.sqrt(2)+.002

def shell(v,w,eps):
    m=3-math.cos(v)-math.cos(w); cc=(mu**2-5-m*m)/4
    k=math.acos(cc);aa=eps*(mu+m);r=-(1+2*np.exp(-1j*k)+1j*aa)/(1+2*np.exp(1j*k)+1j*aa)
    return m,k,aa,r
phase_error=0.; nphase=0; minratio=10.;maxratio=-10.
for v,w in product(np.linspace(-.04,.04,9),repeat=2):
    m=3-math.cos(v)-math.cos(w);cc=(mu**2-5-m*m)/4
    if cc<=-.999999:continue
    for eps in [0.,.001,.01]:
        m,k,aa,r=shell(v,w,eps);sin=math.sin(k);bx=2*sin/mu;wgt=(mu-m)/(2*mu); phik=(1+2*math.cos(k))/(5+4*math.cos(k))
        for j,mj in enumerate([math.sin(v),math.sin(w)]):
            if abs(mj)<1e-12:continue
            kj=m*mj/(2*sin);num=1+2*np.exp(-1j*k)+1j*aa;den=1+2*np.exp(1j*k)+1j*aa
            darg=np.imag((-2j*np.exp(-1j*k)*kj+1j*eps*mj)/num-(2j*np.exp(1j*k)*kj+1j*eps*mj)/den)
            h=1e-7; a=[v,w];b=[v,w];a[j]+=h;b[j]-=h
            finite=np.angle(shell(*a,eps)[3]/shell(*b,eps)[3])/(2*h)
            shift=2*wgt*phik*kj-darg;sh0=2*(1-(1-wgt)*phik)*kj; by=m*mj/mu
            phase_error=max(phase_error,abs(darg-finite));ratio=bx*shift/by
            minratio=min(minratio,ratio);maxratio=max(maxratio,ratio); nphase+=1
            assert abs(bx*(shift-sh0))<=float(F(16)*F(str(eps))/(1-3*F(str(eps))))*abs(by)+1e-12
            assert ratio>=2-16/97-1e-10 and ratio<=4+16/97+1e-10
assert phase_error<1e-5
print('Reflection phase numerical tests',nphase,'max derivative difference',phase_error,'flux ratio sample',minratio,maxratio)
result={'exact_schedule_relative_error_bounds':{'local':str(local),'covariance':str(cov),'clean':str(clean)},'phase_exact_lower_multiplier':str(phase_lower),'phase_exact_upper_multiplier':str(phase_upper),'two_site_discriminant_leading_coefficient':2704,'synthetic_rational_reconstruction':'PASS','finite_box_numerical':{'max_cancellation_current_difference':max_identity,'max_polarization_residual':max_current_diff,'max_frechet_commutator_residual':max_comm},'orbit_symmetry_max_deviation':symerr,'reflection_numerical':{'tests':nphase,'max_derivative_difference':phase_error,'sample_flux_ratio':[minratio,maxratio]},'python':sys.version,'numpy':np.__version__,'disclaimer':'Exact rational inequalities and synthetic algebra; floating checks are not interval certificates, measurements, or the thermodynamic DC limit.'}
(P/'certificate_v11.json').write_text(json.dumps(result,indent=2)+'\n')
print('V11 CHECKS PASS')
