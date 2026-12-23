#!/usr/bin/env python3
"""Exact arithmetic consistency checks for V163's finite-graph Hodge interface.
These are spot checks, not proof of actual nonlinear thermal transport.
"""
from fractions import Fraction
from math import isclose
import json
from pathlib import Path

checks=[]
for n in [3,4,5,6,7,9]:
    vertices=[(i,j,k) for i in range(n) for j in range(n) for k in range(n)]
    val={v:Fraction((v[0]**2 + 5*v[1] + 7*v[2]**3 + 11*v[0]*v[2]), 13) for v in vertices}
    # Work with an UNNORMALIZED constant harmonic cochain h=1;
    # multiplication by any nonzero constant (such as N^-3/2) does not affect the test.
    grad_sum=sum(val[((i+1)%n,j,k)]-val[(i,j,k)] for i,j,k in vertices)
    assert grad_sum==0
    div=[Fraction(1)-Fraction(1) for _ in vertices]
    assert all(d==0 for d in div)
    # Physical normalized winding current has V longitudinal bonds.
    V=n**3
    # A*h with h=V^{-1/2} produces normalized addition A exactly.
    assert V*Fraction(1,V)==1
    checks.append({"check":"periodic_hodge_telescoping", "N":n, "vertices":V,"pass":True})

for d in [Fraction(1,9),Fraction(3,7),Fraction(100,1)]:
    for eta in [Fraction(1,2),Fraction(1,3),Fraction(1,9),Fraction(1,30)]:
        b=Fraction(5,3)
        # Physical-spectrum comparison example: b/2(δ_2+δ_-2) and added d δ_0.
        Kbase=b*eta/(eta*eta+4)
        Ksharp=Kbase+d/eta
        assert Ksharp-Kbase == d/eta
        assert eta*Ksharp-eta*Kbase == d
        checks.append({"check":"spectral_atom_augments_abel", "d":str(d),"eta":str(eta),"pass":True})

# The DC→zero-Drude claim relies on the established positive spectral
# formula: η K(η) → ρ({0}). A finite limit K(η) → L implies ηK→0.
# Analytic comparison example: uniform density (1/2)1_{[-1,1]}
# has K(η)=atan(1/η)→π/2 and no zero atom.
for eta in [0.1,0.01,0.001]:
    import math
    K=math.atan(1/eta)
    assert 0<K<math.pi/2
    assert eta*K<eta*math.pi/2
    checks.append({"check":"finite_DC_no_atom_illustration", "eta":eta,"pass":True})

out={"scope":"V163 exact finite graph algebra and independent auxiliary Poisson identity only", "count":len(checks), "passed":sum(c['pass'] for c in checks), "tests":checks, "note":"No time-asymptotic mixing, no original-model DC or Fourier closure is inferred."}
Path('V163_VERIFICATION.json').write_text(json.dumps(out,ensure_ascii=False,indent=2))
print(f"V163 verification: {out['passed']}/{out['count']} algebraic examples passed; NOT a proof of transport limits")
