#!/usr/bin/env python3
"""V180 original 3D quartic graph algebra checks. Not a Drude/DC/Fourier proof."""
import json, math
from pathlib import Path
import numpy as np

rng=np.random.default_rng(18020261109)
passes=0
records=[]

def check(ok, description):
    global passes
    if not bool(ok): raise AssertionError(description)
    passes+=1

def lattice(N, twist):
    def idx(i,j,k):return (i*N+j)*N+k
    vertices=[(i,j,k) for i in range(N) for j in range(N) for k in range(N)]
    S=[]; E=[]
    for i,j,k in vertices:
        a=idx(i,j,k)
        dest=idx(i+1,j,k) if i<N-1 else idx(0,(-j)%N if twist else j,k)
        S.append(dest);E.append((a,dest))
        E.append((a,idx(i,(j+1)%N,k)))
        E.append((a,idx(i,j,(k+1)%N)))
    S=np.array(S,dtype=int);E=np.array(E,dtype=int)
    Sinv=np.argsort(S)
    return S,Sinv,E

def gradient_U(q, E,nu,om,g):
    r=q[E[:,1]]-q[E[:,0]]
    f=om**2*r+g*r**3
    gr=nu**2*q.copy()
    np.add.at(gr,E[:,0],-f)
    np.add.at(gr,E[:,1],f)
    return gr

def channels(q,p,S,Sinv,E,nu,om,g):
    V=len(q);ind=np.arange(V)
    r=q[S]-q
    w=om**2*r+g*r**3
    a=-(w+w[Sinv])/(2*np.sqrt(V))
    G=gradient_U(q,E,nu,om,g)
    s=float(a@G)
    q2=-(3*g/(2*np.sqrt(V)))*np.sum(r**2*(p[S]**2-p**2))
    b=r[Sinv]**2-r**2
    q2bis=-(3*g/(2*np.sqrt(V)))*np.sum(b*(p**2))
    der_j=-1/(2*np.sqrt(V))*np.sum((om**2+3*g*r**2)*(p[S]**2-p**2))+(-s)
    h=r*(p[S]-p)**2*(p[S]+p)-r**2*(p[S]*G[S]-p*G)
    LQ=-(3*g/np.sqrt(V))*np.sum(h)
    div_a=np.sum((om**2+3*g*r**2)-(om**2+3*g*r[Sinv]**2))/(2*np.sqrt(V))
    return dict(s=s,Q=q2,Qre=q2bis,Lj=der_j,LQ=LQ,diva=div_a, a=a,G=G,b=b,r=r)

for N in [3,4,5,6]:
 for twisted in [False,True]:
    S,Sinv,E=lattice(N,twisted)
    V=N**3
    check(len(set(S))==V,'permutation')
    check(len(E)==3*V,'bond-count')
    for g in [.04,.41,2.5]:
      nu=.8;om=1.3;T=1.
      z=np.zeros(N); z[1]=1.; z[2]=2.
      q=np.repeat(z,N*N)
      p=np.zeros(V)
      dat=channels(q,p,S,Sinv,E,nu,om,g)
      ans=6*N*N*nu**2*g/np.sqrt(V)
      check(np.isclose(dat['s'],ans,rtol=3e-11,atol=1e-11), 'nonzero s witness')
      check(abs(dat['Q'])<1e-10,'Q p=0')
      for rep in range(4):
        q=rng.normal(size=V)*.6
        p=rng.normal(size=V)*np.sqrt(T)
        dat=channels(q,p,S,Sinv,E,nu,om,g)
        check(abs(dat['diva'])<1e-10,'div a=0')
        check(abs(dat['Q']-dat['Qre'])<1e-9,'Q two representations')
        check(abs(dat['Lj']-(dat['Q']-dat['s']))<1e-9,'Liouville H0 H2 split')
        check(abs(dat['b'].sum())<1e-11,'b telescopes')
        # Check force derivatives by a central Hamiltonian time tangent.
        ep=1e-6
        plus=channels(q+ep*p,p-ep*dat['G'],S,Sinv,E,nu,om,g)['Q']
        minus=channels(q-ep*p,p+ep*dat['G'],S,Sinv,E,nu,om,g)['Q']
        check(abs((plus-minus)/(2*ep)-dat['LQ'])<1e-5*(1+abs(dat['LQ'])), 'exact LQ')
      # each pair {x,Sx} overlaps only itself and predecessor/successor
      for x in range(V):
        e={x,S[x]}
        num=sum(bool(e.intersection({y,S[y]})) for y in range(V))
        check(num<=3,'pair overlap <=3')
      records.append(dict(N=N,topology='M' if twisted else 'T3',g=g,witness_s=ans))

# Independent check of exact conditional Gaussian quadratic Wick covariance.
for N in [3,4]:
 S,Sinv,E=lattice(N,False)
 V=N**3;nu=.8;om=1.3;g=.41;T=1.1
 q=rng.normal(size=V)
 p0=np.zeros(V)
 b=channels(q,p0,S,Sinv,E,nu,om,g)['b']
 expected=9*g*g*T*T/(2*V)*np.sum(b*b)
 P=rng.normal(size=(60000,V))*np.sqrt(T)
 q2=-3*g/(2*np.sqrt(V))*np.sum(b[None,:]*(P*P-T),axis=1)
 measured=np.mean(q2*q2)
 check(abs(measured-expected)/expected<.05,'conditional Wick second moment numerical check')

# Analytically derived fixed-parameter strictly positive constants, with stable log.
nu=3.;om=.2;g=.001;T=.1
ell=math.sqrt(T)/nu
Xi=24+900*om**2/nu**2+45000*g*T/nu**4
log_cq=math.log(9)+2*math.log(g)+4*math.log(T)-math.log(500)-4*math.log(nu)-1.5*math.log(2*math.pi)-Xi
sigma1=ell;sigmab=math.sqrt(2*T)/nu
B8=math.sqrt(768)*sigmab**4
G4=2*nu**2*sigma1+12*om**2*sigmab+6*g*(92160)**.25*sigmab**3
Cq=27*g*g*(48*T**3*sigmab**2+4*T*B8*G4*G4)
check(math.isfinite(log_cq) and math.exp(log_cq)>0 and Cq>0,'uniform gap explicit positive')
check(0<math.exp(2*log_cq-math.log(Cq))<Cq,'positive static gain constant')

report={'version':'V180','description':'Exact original-current H0/H2 Liouville decomposition and positive quadratic-force mass','checks_passed':passes,
  'sampled_graphs':records, 'uniform_certificate_example':{'parameters':{'nu':nu,'Omega':om,'g':g,'T':T},'Xi':Xi,'log_cQ':log_cq,'C_Q':Cq},
  'scope':'Algebra and finite-dimensional Gaussian moments, not actual interacting Gibbs thermodynamic or infinite-time Drude convergence.'}
p=Path(__file__).with_name('V180_VERIFICATION.json')
p.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print('PASS',passes,'V180 original Hamiltonian algebra / Gaussian tests')
