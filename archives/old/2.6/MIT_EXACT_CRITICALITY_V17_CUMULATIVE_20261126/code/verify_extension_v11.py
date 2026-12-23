#!/usr/bin/env python3
"""V11: exact rational path enumeration and spectral-gap/memory crossover checks.

No numerical test is presented as a proof of an infinite-volume limit.
"""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import argparse, json, math, csv


def exact_distribution(T: int, theta: F):
    # X_j is a stationary symmetric two-state reversible chain.
    # q(+1)=3/4, q(-1)=1/4; P(stay)=(1+theta)/2.
    q = {-1: F(1,4), 1: F(3,4)}
    P = {(x,z): (1+theta)/2 if x==z else (1-theta)/2
         for x in (-1,1) for z in (-1,1)}
    state = {(x,0): F(1,2) for x in (-1,1)}
    for t in range(T):
        nxt=defaultdict(F)
        for (x,k),mass in state.items():
            for y in (0,1):
                emitted=mass*(q[x] if y else 1-q[x])
                if t==T-1:
                    nxt[(x,k+y)]+=emitted
                else:
                    for z in (-1,1):
                        nxt[(z,k+y)]+=emitted*P[(x,z)]
        state=nxt
    counts=defaultdict(F)
    for (_,k),mass in state.items():counts[k]+=mass
    return [counts[k] for k in range(T+1)]


def exact_variance(T: int, theta: F):
    mu=F(1,2); V=F(1,16)
    return mu*(1-mu)/T + F(2)*V/(T*T)*sum((T-k)*theta**k for k in range(1,T))


def exact_gap_envelope(T:int,theta:F):
    V=F(1,16); mu=F(1,2)
    return mu*(1-mu)/T+2*V*theta*((T-1)-T*theta+theta**T)/(T*T*(1-theta)**2)


def asymptotic_diffusion(theta:F):
    return F(1,4)+F(1,8)*theta/(1-theta)


def finite_remainder(T:int,theta:F):
    return F(1,8)*theta*(1-theta**T)/(T*(1-theta)**2)


def quad_variance(T, rate, exponent):
    delta=rate/T**exponent
    k=range(1,T)
    cross=sum((T-j)*math.exp(-delta*j) for j in k)
    return 0.25/T + (2*0.0625/(T*T))*cross


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--outdir',default='data')
    args=parser.parse_args()
    out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    certs=[]
    for theta in [F(1,4),F(1,2),F(3,4)]:
        for T in range(1,9):
            dist=exact_distribution(T,theta)
            assert sum(dist)==1
            assert all(dist[j]==dist[T-j] for j in range(T+1))
            mean=sum(F(j,T)*dist[j] for j in range(T+1))
            var=sum((F(j,T)-mean)**2*dist[j] for j in range(T+1))
            assert mean==F(1,2)
            assert var==exact_variance(T,theta)
            assert var==exact_gap_envelope(T,theta)
            D=asymptotic_diffusion(theta)
            assert D-T*var==finite_remainder(T,theta)
            assert var>=F(1,4*T)
            assert var<= (F(1,4)+F(1,8)*theta/(1-theta))/T
            certs.append({'T':T,'theta':str(theta),'mean':str(mean),
                          'variance':str(var),'remainder':str(D-T*var),
                          'symmetric_count_law':True})
    # Verify asymptotic crossover values numerically (diagnostics only).
    # beta=1 exactly OU occupation variance for single eigenmode:
    # V * 2 (d-1+e^-d)/d^2 with V=1/16.
    d=1.0; V=1/16
    thresholds={
        'kappa_0.5_coefficient':2*V/d,
        'kappa_1_variance':2*V*(d-1+math.exp(-d))/(d*d),
        'kappa_1.5_variance':V,
    }
    tab=[]
    for T in [16,32,64,128,256,512,1024,2048,4096]:
        row={'T':T}
        for kappa in [0.5,1.0,1.5]:
            row[f'var_kappa_{kappa}']=quad_variance(T,d,kappa)
        row['scaled_var_kappa_0.5']=row['var_kappa_0.5']*(T**0.5)
        tab.append(row)
    assert abs(tab[-1]['scaled_var_kappa_0.5']-thresholds['kappa_0.5_coefficient'])<0.005
    assert abs(tab[-1]['var_kappa_1.0']-thresholds['kappa_1_variance'])<0.0001
    assert abs(tab[-1]['var_kappa_1.5']-thresholds['kappa_1.5_variance'])<0.005
    with open(out/'v11_exact_two_state.json','w') as f:
        json.dump({'exact_certificates':certs,'number_of_exact_cases':len(certs),
                   'limits_for_reference_only':thresholds},f,indent=2)
    with open(out/'v11_memory_crossover.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(tab[0]));w.writeheader();w.writerows(tab)
    print('V11 exact two-state history enumerations:',len(certs),'PASS')
    print('Mean/variance/response-symmetry and finite-T spectral remainder: PASS')
    print('Three-regime crossover numerical diagnostics: PASS (not asymptotic proof)')
    print('V11 results written to',out)


if __name__=='__main__':main()
