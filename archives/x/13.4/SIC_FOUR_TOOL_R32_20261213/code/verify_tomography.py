#!/usr/bin/env python3
"""Independent high precision diagnostic of WH Gaussian tomography (NOT an exact proof)."""
import json
import mpmath as mp
mp.mp.dps = 100

def test(d):
    tau=mp.mpf(1)/(4*d)
    eta=mp.e**(mp.pi*1j/(2*d))
    omega=mp.e**(2*mp.pi*1j/d)
    coeff=[tau**(j*j)*eta**j for j in range(d)]
    norm=mp.sqrt(sum(abs(x)**2 for x in coeff))
    psi=mp.matrix([x/norm for x in coeff])
    U={}
    for p in range(d):
        for q in range(d):
            m=mp.zeros(d)
            for j in range(d):m[(j+p)%d,j]=omega**(q*j)
            U[p,q]=m
    dag=lambda A:A.transpose_conj()
    P=psi*dag(psi)
    c={g:mp.trace(dag(U[g])*P) if hasattr(mp,'trace') else sum((dag(U[g])*P)[j,j] for j in range(d)) for g in U}
    # Two distinct density operators for reconstruction.
    rho=mp.eye(d)/d
    noise=mp.matrix([mp.mpc(j+1,2*j+1) for j in range(d)])
    noise/=mp.sqrt(sum(abs(v)**2 for v in noise))
    rho=mp.mpf('0.4')*rho+mp.mpf('0.6')*noise*dag(noise)
    probs={}
    for h in U:
        Ph=U[h]*P*dag(U[h]); probs[h]=sum((rho*Ph)[j,j] for j in range(d))/d
    recovered=mp.zeros(d)
    for (p,q), Ug in U.items():
        s=mp.mpc(0)
        for (a,b),m in probs.items():
            chi=omega**(b*p-a*q)
            s+=mp.conj(chi)*m
        recovered+=(s/c[p,q])*dag(Ug)/d
    err=max(abs((rho-recovered)[j,k]) for j in range(d) for k in range(d))
    assert err < mp.mpf('1e-60'),(d,err)
    smallest=min(abs(v) for v in c.values())
    return {'d':d,'max_error':mp.nstr(err,8),'min_abs_overlap':mp.nstr(smallest,15)}

if __name__=='__main__':
    res=[test(d) for d in range(2,7)]
    print(json.dumps({'checks':res,'status':'PASS high precision diagnostics; exact proof in Main'},indent=2))
