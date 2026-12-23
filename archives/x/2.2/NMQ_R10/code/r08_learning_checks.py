"""Exact arithmetic checks of constants used in analytical R08 learning proofs."""
from fractions import Fraction as F
from pathlib import Path
import json
checks=0
# Rational conservative estimate for directed-edge risk, eta=3072 eps.
for D in (4,16,64,256,1024):
    for t in (1,2,4,8,16,32,64,128):
        eta=min(F(1,2),F(1,t))
        # b beta sqrt(D) <= 1/2, relative chi-square coefficient <= 3/4
        assert F(t)*eta/(4*(1-eta))<=F(1,2)
        assert F(4,3)*F(3,4)**2<=1
        risk=F(1,2)*(1-F(2,64)-F(1,16))
        assert risk>F(109,256)
        checks+=1
for n in range(1,129):
    eps=F(1,128);a=64*eps/n
    assert n*a<=1
    assert F(1,3)+F(2,3)*F(4)*eps/(n*a)==F(3,8)
    assert F(1,2)*(1-F(1,8))>F(3,8)
    # Markov upper: expected square bound (3 sqrt(2) n)^2 / m <= eps^2/9
    assert F(18*n*n)/(F(162*n*n)/(eps*eps))==eps*eps/9
    checks+=1
out={'exact_constant_checks':checks,'rank_one_incoherent_upper':'9 ceil(162 n^2/eps^2) complete uses','rank_one_incoherent_lower':'n^2/(262144 eps^2) up to integer endpoint; eps<=1/64','block_lower':'N> D L/(128 t eta^2), eta=3072 eps, t eta<=1, L>=D^2/6; also independent collective converse','scope':'Arithmetic checks, not a substitute for the analytic proofs; no quantum hardware executions.'}
(Path(__file__).resolve().parents[1]/'data/r08_learning_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
