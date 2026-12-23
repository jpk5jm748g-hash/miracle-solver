#!/usr/bin/env python3
"""Exact rational finite-measure intervals and finite clean Hubbard regressions.
Not a numerical evaluation of thermodynamic dc or of the cluster error bound.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.linalg import eigh
root=Path(__file__).resolve().parent
# Exactly rational positive even measure (pushforward to omega squared).
y=list(map(sp.Rational,[0,1,4,9])); w=[sp.Rational(1,10),sp.Rational(2,10),sp.Rational(3,10),sp.Rational(4,10)]
eta=sp.Rational(3,5); s=eta**2; M=[sum(a*b**k for a,b in zip(w,y)) for k in range(10)]
actual=eta*sum(a/(s+b) for a,b in zip(w,y)); exact=[]; prev=(sp.Rational(0),M[0]/eta)
for n in range(4):
    G=sp.Matrix(n+1,n+1,lambda i,j:s*M[i+j]+M[i+j+1]); b=sp.Matrix(M[:n+1]);
    G2=sp.Matrix(n+1,n+1,lambda i,j:s*M[i+j+1]+M[i+j+2]); b2=sp.Matrix(M[1:n+2]);
    low=eta*(b.T*G.inv()*b)[0]; high=(M[0]-(b2.T*G2.pinv()*b2)[0])/eta
    assert prev[0]<=low<=actual<=high<=prev[1]; prev=(low,high)
    exact.append(dict(degree=n,lower=str(low),upper=str(high),width=str(high-low),width_float=float(high-low)))
assert prev==(actual,actual)
# Clean three-site interacting Hubbard ring, Z2 exchange on the seam.
L=3; dim=2**(2*L); t=1.; U=3.2; mu=.25
c=[]
for i in range(2*L):
    a=np.zeros((dim,dim))
    for j in range(dim):
        if j>>i&1:a[j^(1<<i),j]=(-1)**((j&((1<<i)-1)).bit_count())
    c.append(a)
n=[c[2*x].T@c[2*x]+c[2*x+1].T@c[2*x+1] for x in range(L)]
ons=[U*(c[2*x].T@c[2*x])@(c[2*x+1].T@c[2*x+1]) for x in range(L)]
B=[sum(c[2*((x+1)%L)+(1-s if x==L-1 else s)].T@c[2*x+s] for s in (0,1)) for x in range(L)]
hop=[-t*(a+a.T) for a in B]; jc=[1j*t*(a-a.T) for a in B]
hE=[ons[x]+(hop[x]+hop[(x-1)%L])/2 for x in range(L)]
H=sum(hE)-mu*sum(n); J=sum(jc); en,V=eigh(H); d=en[:,None]-en[None,:]
# Check exact finite-volume spectral identities at a tiny beta and at ordinary beta.
rows=[]; source_res=[]; continuity_res=[]; bracket_rows=[]
for beta in [1e-5,.7]:
    p=np.exp(-beta*(en-en[0])); p/=p.sum(); z=beta*d
    pp=np.broadcast_to(p[:,None],z.shape); qq=np.broadcast_to(p[None,:],z.shape)
    wkm=np.empty_like(z); mask=np.abs(z)>1e-8
    wkm[mask]=(qq[mask]-pp[mask])/z[mask]; wkm[~mask]=(pp[~mask]+qq[~mask])/2
    je=V.T@J@V; weights=wkm*abs(je)**2/L
    scale=max(1.,float(np.max(d*d))); yy=d*d/scale
    # Rescale y to [0,1] for numerical conditioning; exact rational test above handles singular matrices.
    MM=np.array([np.sum(weights*yy**k) for k in range(14)])
    for eta in [.4,1.3,3.]:
        ss=eta**2/scale; target=float(np.sum(weights*eta/(eta**2+d*d)))
        prev=(0.,float(MM[0]/eta))
        for degree in range(6):
            ix=np.add.outer(np.arange(degree+1),np.arange(degree+1));
            G=ss*MM[ix]+MM[ix+1]; GG=ss*MM[ix+1]+MM[ix+2]
            b=MM[:degree+1]; bb=MM[1:degree+2]
            # Trial polynomials, evaluate objectives directly on the nonnegative finite spectrum.
            a=np.linalg.pinv(G,rcond=1e-12)@b; aa=np.linalg.pinv(GG,rcond=1e-12)@bb
            pol=np.polynomial.polynomial.polyval(yy,a); pol2=np.polynomial.polynomial.polyval(yy,aa)
            lo=eta/scale*float(np.sum(weights*(2*pol-(ss+yy)*pol**2)))
            hi=(MM[0]-float(np.sum(weights*yy*(2*pol2-(ss+yy)*pol2**2))))/eta
            lo=max(lo,prev[0]); hi=min(hi,prev[1]); assert lo<=target+1e-9 and target<=hi+1e-9
            prev=(lo,hi); bracket_rows.append(dict(beta=beta,eta=eta,degree=degree,lower=lo,upper=hi,exact_finite=target))
    q=2*np.pi/L; f=np.sqrt(2/L)*np.cos(q*np.arange(L)); ell=2*np.sin(q/2)
    charge_dot=-sum((f[x]-f[(x+1)%L])*jc[x] for x in range(L))
    energy_dot=-sum((f[x]-f[y])*1j*(hE[x]@hE[y]-hE[y]@hE[x]) for x in range(L) for y in range(x+1,L))
    for name,a,b_dot in [('charge',n,charge_dot),('energy',hE,energy_dot),('mixed',[n[x]+.37*hE[x] for x in range(L)],charge_dot+.37*energy_dot)]:
        uq=sum(f[x]*a[x] for x in range(L)); u=V.T@uq@V; u-=np.dot(p,np.diag(u))*np.eye(dim)
        dot=1j*(H@uq-uq@H); err=float(np.max(abs(dot-b_dot)));continuity_res.append(err); assert err<1e-10
        j=V.T@(b_dot/ell)@V
        specerr=float(np.max(abs(ell**2*wkm*abs(j)**2-d*d*wkm*abs(u)**2))); assert specerr<1e-10
        for s in [.2,.9,2.]:
            # Direct retarded Lehmann response with no Duhamel divided difference.
            chi=float(np.sum((qq-pp)*d*abs(u)**2/(s*s+d*d)))
            a1=s*chi/ell**2; a2=beta*float(np.sum(wkm*s/(s*s+d*d)*abs(j)**2)); res=abs(a1-a2)
            source_res.append(res); assert res<1e-10
            rows.append(dict(beta=beta,source=name,s=s,mechanical_response=a1,KM_response=a2,residual=res,spectral_residual=specerr))
out=dict(status='PASS',scope='Exact rational finite spectral enclosures and floating point finite interacting Hubbard checks; no thermodynamic dc computation.',rational_exact_value=str(actual),exact_rational_brackets=exact,hubbard_brackets=bracket_rows,source_checks=rows,max_continuity_residual=max(continuity_res),max_source_residual=max(source_res))
(root/'verified_v11_results.json').write_text(json.dumps(out,indent=2)+'\n')
print('exact brackets:',exact);print('continuity residual',max(continuity_res),'source residual',max(source_res));print('Hubbard examples:',[r for r in bracket_rows if r['degree']==5])
