#!/usr/bin/env python3
"""Exact compression, completeness and post-seed-abort ledger."""
from fractions import Fraction as F
from pathlib import Path
import json
P=Path(__file__).resolve().parent

def design(n,b,g,cap,m,k,L,eps):
    N=n+cap; D=N-1; gross=b*m; net=gross-b*L-D
    p=F(cap,n); assert p>g and m<N
    tail=n*(p-g)**2/(2*p); assert tail>56
    return dict(n=n,blocks=b,gamma=str(g),test_cap=cap,raw_bits=N,common_seed_bits=D,entropy_floor=k,output_bits=m,gross=gross,settings_seed_per_block=L,net=net,min_positive_blocks=D//(m-L)+1,net_per_trial=float(F(net,b*n)),cap_chernoff_exponent=float(tail),cap_chernoff_exact=str(tail))

def main():
    a=design(10**8,32,F(93,2000),4_700_000,49_797_671,49_798_695,36_751_983,42)
    c=design(10**10,8,F(27,2000),135_200_000,6_263_154_593,6_263_155_617,1_303_552_736,40)
    # Prior all-pass bound plus unconditional post-seed abort mass <=2^-37.
    p_fail=F(1,2**37)
    base=32*(2*F(1,2**42)+F(1,2**63))+64*F(1,2**149)
    assert base+p_fail<F(1,2**35)
    assert a['net']==312_762_017 and c['net']==29_541_614_857
    # exact joint false-flag and additional Gaussian phase budget, fixed honest model.
    sqrt2lo=F(1414213562373095,10**15); sqrt2hi=sqrt2lo+F(1,10**15)
    x=F(2,5);z=F(3,50);h=F(99,100);q=(h*x)**2*(z-z**3/6)**4/2
    eta=F(999,1000)**2; v=F(999,1000)*F(998,1000); d=F(1,10**9)
    Sg=2*sqrt2lo*v*eta**2; Sreq=F(804137,290625); SL=F(280312934,10**8)
    def bounds(T):
        false=q*(Sg-T)/((1-q)*(T+2*sqrt2hi)); mu=(T*(q+(1-q)*d)+2*sqrt2hi*(1-q)*d)/(q*Sg)
        assert 0<mu<1 and false>d
        # e^-sigma^2/2 >= 1-sigma^2/2, sufficient bound for extra centered Gaussian phase variance
        return {'target':str(T),'false_flag_upper_exact':str(false),'false_flag_upper':float(false),'extra_phase_variance_sufficient_exact':str(2*(1-mu)),'extra_phase_variance_sufficient_rad2':float(2*(1-mu))}
    phys={'S_good_lower':float(Sg),'q_lower':float(q),'maintain_R07_completeness':bounds(SL),'only_reach_acceptance_threshold':bounds(Sreq)}
    out=dict(R08_small=a,R08_large_theory=c,security_base_exact=str(base),security_with_postseed_abort_exact=str(base+p_fail),postseed_abort_budget='2^-37 unconditional mass, not demonstrated in hardware',physical_margin=phys)
    (P/'design_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
