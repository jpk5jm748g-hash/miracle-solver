#!/usr/bin/env python3
"""Finite numerical regressions only. Oscillator cutoff is not the analytic proof."""
from pathlib import Path
import math,json
import numpy as np
from scipy.linalg import eigh, null_space
root=Path(__file__).resolve().parent
# Bare two-site spinful Holstein system with a real spin-exchange link.
c=[]
for i in range(4):
    a=np.zeros((16,16))
    for j in range(16):
        if j>>i&1: a[j^(1<<i),j]=(-1)**((j&((1<<i)-1)).bit_count())
    c.append(a)
I=np.eye(16); ne=[c[2*x].T@c[2*x]+c[2*x+1].T@c[2*x+1] for x in range(2)]
nd=[(c[2*x].T@c[2*x])@(c[2*x+1].T@c[2*x+1]) for x in range(2)]
t=.9; U=2.4; g=.7; w0=1.3; mu=.25; v=[.35,-.71]
link=c[3].T@c[0]+c[2].T@c[1]
def bound(beta,g,w0,kmax):
    B=[1.]
    for k in range(1,kmax+1):
        r=np.exp(-beta*k*w0/2)
        B.append((16*(g/w0)**2*B[k-1]+r*sum(math.comb(k,j)**2*math.factorial(k-j)*B[j] for j in range(k)))/(1-r))
    return B
for beta in [.2,.91,3.]:
    # Uncoupled infinite oscillator exact thermal factorial moment.
    B=bound(beta,0.,w0,4); occ=1/np.expm1(beta*w0)
    assert all(math.factorial(k)*occ**k <= B[k]+1e-12 for k in range(1,5))
rows=[]; force_errors=[]; psd_min=[]
for cut in [3,5,7]:
    a=np.diag(np.sqrt(np.arange(1,cut)),1); ii=np.eye(cut)
    bs=[np.kron(a,ii),np.kron(ii,a)]; Ip=np.eye(cut**2)
    hop=np.kron(-t*(link+link.T),Ip); J=np.kron(1j*t*(link-link.T),Ip)
    hs=[]
    for x in range(2):
        h=np.kron(U*nd[x]+(v[x]-mu)*ne[x],Ip)+np.kron(I,w0*bs[x].T@bs[x])+g*np.kron(ne[x],bs[x]+bs[x].T)+hop/2
        hs.append(h)
    H=hs[0]+hs[1]; JQ=1j*(hs[0]@hs[1]-hs[1]@hs[0]); F=1j*(H@J-J@H)
    en,V=eigh(H); j=V.T.conj()@J@V; q=V.T.conj()@JQ@V; ff=V.T.conj()@F@V
    delta=en[:,None]-en[None,:]
    force_err=float(np.max(np.abs(ff-1j*delta*j))); force_errors.append(force_err)
    assert force_err<2e-11
    for beta in [.2,.91,3.]:
        pp=np.exp(-beta*(en-en[0])); pp/=pp.sum(); B=bound(beta,g,w0,3)
        mom=[]
        for x in range(2):
            for k in range(1,4):
                ak=np.linalg.matrix_power(bs[x],k); op=np.kron(I,ak.T@ak)
                val=float(np.dot(pp,np.diag(V.T@op@V).real)); mom.append({'site':x,'k':k,'moment':val,'bound':B[k]})
                assert val<=B[k]+1e-10
        # Stable logarithmic mean of Gibbs probabilities (row m, column n).
        z=beta*delta; w=np.empty_like(z); good=np.abs(z)>1e-9
        p1=np.broadcast_to(pp[:,None],z.shape); p2=np.broadcast_to(pp[None,:],z.shape)
        w[good]=(p2[good]-p1[good])/z[good]; w[~good]=(p1[~good]+p2[~good])/2
        fmass=float(np.sum(w*np.abs(ff)**2)/2); j2=float(np.sum(w*delta**2*np.abs(j)**2)/2)
        assert abs(fmass-j2)<1e-11
        K=w*.4/(.4**2+delta**2)/2
        M=np.array([[np.sum(K*abs(j)**2),np.sum(K*(j.conj()*q).real)],[np.sum(K*(j.conj()*q).real),np.sum(K*abs(q)**2)]])
        mn=float(np.linalg.eigvalsh(M)[0]); psd_min.append(mn); assert mn>=-1e-12
        rows.append({'cut_per_site':cut,'beta':beta,'moments':mom,'force_second_moment_residual':abs(fmass-j2),'heat_matrix_min_eigenvalue':mn})
# A small explicit finite thermal Liouvillian: two real symmetric density columns,
# centered and normalized in the exact Kubo--Mori metric. Finite-rank Schur check.
energies=np.array([-.7,.1,.9,2.]); beta=.8
p=np.exp(-beta*energies); p/=p.sum(); d=energies[:,None]-energies[None,:]; z=beta*d
w=np.empty_like(z); mask=np.abs(z)>1e-12
p1=np.broadcast_to(p[:,None],z.shape);p2=np.broadcast_to(p[None,:],z.shape)
w[mask]=(p2[mask]-p1[mask])/z[mask];w[~mask]=(p1[~mask]+p2[~mask])/2
A=np.array([[1,.3,.2,0],[.3,0,.8,.1],[.2,.8,.5,.2],[0,.1,.2,-.8]])
B=np.array([[0,.1,.6,.4],[.1,2,.1,.2],[.6,.1,-1,.5],[.4,.2,.5,.7]])
cols=[]
for a in [A,B]:
    a=a-np.dot(p,np.diag(a))*np.eye(4);cols.append((np.sqrt(w)*a).ravel())
Uq=np.linalg.qr(np.stack(cols,axis=1))[0]; D=np.diag(d.ravel()); Q=null_space(Uq.T)
assert np.linalg.norm(Uq.T@D@Uq)<1e-12
l=2*np.sin(.4/2); Fq=Q.T@D@Uq/l;Dq=Q.T@D@Q
schur=[]
for zz in [.03,.2,1.,4.]:
    G=Uq.T@np.linalg.solve(zz*np.eye(16)-1j*D,Uq)
    K=Fq.T@np.linalg.solve(zz*np.eye(14)-1j*Dq,Fq)
    err=float(np.max(np.abs(G-np.linalg.inv(zz*np.eye(2)+l*l*K))))
    schur.append(err);assert err<1e-12
# Verify the exact thermodynamic free-band Riemann-sum Ward identity converges.
free=[]
for L in [12,24,48]:
    k=2*np.pi*np.arange(L)/L
    eps=-2*(np.cos(k[:,None,None])+.7*np.cos(k[None,:,None])+.4*np.cos(k[None,None,:]))
    beta=1.2; f=1/(1+np.exp(beta*(eps-.25)))
    m=2*np.mean((2*np.sin(k[:,None,None]))**2*f*(1-f)); kappa=2*np.mean(2*np.cos(k[:,None,None])*f)
    free.append({'L':L,'m':float(m),'ward_residual':float(abs(kappa-beta*m))})
assert free[-1]['ward_residual']<1e-11 and free[-1]['m']>0
out={'status':'PASS','scope':'Finite oscillator cutoffs; exact uncoupled thermal moments; finite Liouvillian Schur algebra; free-band Riemann sums. No thermodynamic interacting dc computation.', 'oscillator_checks':rows,'max_force_operator_residual':max(force_errors),'max_force_moment_residual':max(r['force_second_moment_residual'] for r in rows),'minimum_heat_matrix_eigenvalue':min(psd_min),'max_density_schur_residual':max(schur),'free_band_ward_checks':free}
(root/'verified_v10_results.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v for k,v in out.items() if k!='oscillator_checks'})
