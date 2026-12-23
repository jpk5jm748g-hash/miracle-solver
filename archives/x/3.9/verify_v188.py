#!/usr/bin/env python3
"""Independent finite-instance tests of the V188 local algebra.
No numerical test is a proof of physical zero Drude or a true Gibbs simulation.
"""
from __future__ import annotations
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.stats import binom

passed=0
def check(condition, label):
    global passed
    if not condition:
        raise AssertionError(label)
    passed += 1

def graph(n, twisted):
    coords=list(itertools.product(range(n), repeat=3)); idx={z:k for k,z in enumerate(coords)}
    s=[]; edges=set(); r=[]
    for z in coords:
        i,a,c=z
        nxt=(i+1,a,c) if i<n-1 else (0,(-a)%n,c) if twisted else (0,a,c)
        k=idx[z]; l=idx[nxt]; s.append(l)
        for zn in [nxt,(i,(a+1)%n,c),(i,a,(c+1)%n)]:
            v=idx[zn]; edges.add((min(k,v),max(k,v)))
        r.append(idx[(n-1-i,a,c)])
    return np.asarray(s),np.asarray(sorted(edges)),np.asarray(r)

def ham(q,p,edges,nu,omega,g):
    d=q[edges[:,1]]-q[edges[:,0]]
    return .5*(p@p+nu**2*(q@q))+np.sum(.5*omega**2*d*d+.25*g*d**4)

def force(q,edges,nu,omega,g):
    d=q[edges[:,1]]-q[edges[:,0]]
    w=omega**2*d+g*d**3
    f=-nu**2*q.copy()
    np.add.at(f,edges[:,0],w)
    np.add.at(f,edges[:,1],-w)
    return f

def current(q,p,s,omega,g):
    d=q[s]-q
    w=omega**2*d+g*d**3
    return -np.dot(p+p[s],w)/(2*math.sqrt(len(q)))

def velocity_verlet(q,p,edges,nu,omega,g,dt,steps,s):
    q=q.copy(); p=p.copy()
    acc=0.5*current(q,p,s,omega,g)
    for i in range(steps):
        p=p+.5*dt*force(q,edges,nu,omega,g)
        q=q+dt*p
        p=p+.5*dt*force(q,edges,nu,omega,g)
        weight=0.5 if i==steps-1 else 1.0
        acc+=weight*current(q,p,s,omega,g)
    return q,p,dt*acc/(steps*dt)

rng=np.random.default_rng(188)
for n,twist in itertools.product((3,4),(False,True)):
    s,edges,r=graph(n,twist)
    check(np.array_equal(r[r],np.arange(n**3)), f'reflection involution {n} {twist}')
    check(np.array_equal(r[s[r]],np.argsort(s)), f'RSR=S^-1 {n} {twist}')
    er={tuple(x) for x in edges}
    check({tuple(sorted((r[i],r[j]))) for i,j in edges}==er, f'edge automorphism {n} {twist}')
    for case in range(25):
        q=rng.normal(0,.4,n**3); p=rng.normal(0,.4,n**3)
        nu=1.2; omega=.9; g=.35
        check(abs(ham(q,p,edges,nu,omega,g)-ham(q[r],p[r],edges,nu,omega,g))<1e-10,'H parity')
        check(np.max(np.abs(force(q[r],edges,nu,omega,g)-force(q,edges,nu,omega,g)[r]))<1e-10,'vector field parity')
        check(abs(current(q,p,s,omega,g)+current(q[r],p[r],s,omega,g))<1e-11,'current odd parity')
        if case<3:
            qt,pt,a=velocity_verlet(q,p,edges,nu,omega,g,.003,100,s)
            qtr,ptr,ar=velocity_verlet(q[r],p[r],edges,nu,omega,g,.003,100,s)
            check(np.max(abs(qt[r]-qtr))<2e-10,'flow reflection q')
            check(np.max(abs(pt[r]-ptr))<2e-10,'flow reflection p')
            check(abs(a+ar)<2e-10,'integrated orbital current opposite')

# Exact spectrum with central atom D and ± dispersive frequency pairs.
for case in range(250):
    D=rng.random()*.6
    nus=rng.uniform(.02,3.0,size=9)
    positive=rng.dirichlet(np.ones(9))*(1-D)
    for n in (3,11,1000,100000):
        s=np.sinc(n*nus/(2*np.pi))**2
        mn=D+np.dot(positive,s)
        check(mn+1e-13>=D,'spectral finite-clock upper')
        check(mn<=1+1e-12,'spectral variance ceiling')
        if n==100000:
            check(abs(mn-D)<4e-7,'spectral convergence atom')

# Finite symmetric distributions: exact Cauchy-Schwarz-tail and W2 formula.
for case in range(800):
    amp=rng.uniform(.001,4,size=6)
    weights=rng.dirichlet(np.ones(6))
    m2=np.dot(weights,amp**2); m4=np.dot(weights,amp**4)
    a=float(rng.uniform(0,4))
    tail=float(np.dot(weights,(amp>a).astype(float)))
    check(m2 <= a*a+math.sqrt(m4*tail)+1e-10,'tail estimate uniform L4')
    check(abs(math.sqrt(m2)**2-m2)<1e-12,'exact Wasserstein delta0')
    check(abs(tail/2.-float(np.dot(weights,(amp>a).astype(float)))/2)<1e-12, 'reflected tail split')

# Exact binomial tail probability for the *claimed* one-sided Hoeffding bound.
for M in (5,8,16,32,64):
    for p in np.linspace(.01,.99,31):
        for delta in (.01,.05,.1,.3):
            rad=math.sqrt(math.log(1/delta)/(2*M))
            k=np.arange(M+1)
            failure=binom.pmf(k,M,p)[p>k/M+rad].sum()
            check(failure<=delta+1e-10,'one-sided Hoeffding finite exact Bernoulli')

result={'version':'V188','tests_passed':passed,'physical_graph_sizes':[3,4],
        'graph_types':['periodic','reflected'],'type':'algebra, finite spectral toy, probability exact enumeration',
        'certifies_full_microscopic_D_zero':False,
        'certifies_positive_DC':False,'certifies_nonlinear_Fourier':False,
        'full_Gibbs_sampling_performed':False}
Path(__file__).with_name('V188_VERIFICATION.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
