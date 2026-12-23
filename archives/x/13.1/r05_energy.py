"""Exact integer/rational resource estimates for R04 positive quartic lattice.
Spectral encoding bound (existence), not numerical eigenbasis or device synthesis.
"""
from fractions import Fraction as F
from pathlib import Path
from math import comb
import json
from r04_field import sqrt_up
P=Path(__file__).parent

def main():
    n=2;m2=F(1);g=F(1,10);J=F(1,4);dmax=1;E=F(3);eps=F(1,100)
    L=40000;p=E/L;error=sqrt_up(p)+p/2 # exact accepted branch + reset (unnormalized comparison)
    assert error<eps
    rows=[]
    for w in range(1,101):
        C=n*max(F(0),w*w-m2)**2/(16*g)
        K=(F(L)+C)//w-F(n,2) # n even in this example
        K=int(K)
        if K>=0:rows.append({'omega':w,'K':K,'rank_upper':comb(n+K,n)})
    best=min(rows,key=lambda x:x['rank_upper']);best['qubits_upper']=(best['rank_upper']-1).bit_length()
    # Gaussian variational ground-energy upper; exact ground exists by compactness.
    Eg=F(51,40);Llow=17000;p_lower=(E-Eg)/(Llow-Eg)
    assert p_lower>eps*eps and p_lower<1
    lower=[]
    for w in range(1,101):
        def upper(K):
            return w*(K+F(n,2))+4*g*n*F((K+1)*(K+2),w*w)+2*J*dmax*(K+F(n,2))/w
        lo=0;hi=Llow+1
        if upper(0)>Llow:continue
        while hi-lo>1:
            mid=(lo+hi)//2
            if upper(mid)<=Llow:lo=mid
            else:hi=mid
        lower.append({'omega':w,'K':lo,'rank_lower':comb(n+lo,n),'energy_upper':str(upper(lo))})
    bl=max(lower,key=lambda x:x['rank_lower']);bl['isometric_dimension_lower']=bl['rank_lower']-1;bl['qubits_lower']=(bl['isometric_dimension_lower']-1).bit_length()
    data={'energy_budget':str(E),'error_budget':str(eps),'spectral_cutoff':L,'projection_reset_upper':str(error),'projection_reset_decimal':float(error),'upper':best,'lower_cutoff':Llow,'ground_energy_upper':str(Eg),'witness_tail':str(p_lower),'lower':bl,'scope':'isometric spectral encoding, existence bound only; lower bound requires decoder with fixed D-dimensional range; no ancilla or compilation costs'}
    (P/'r05_energy.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
