#!/usr/bin/env python3
"""Exact rational consequence of R02 Gaussian width bound for the R03 pi cluster.
All decimal comparisons are performed with Fraction and the R02 70-term Taylor certificate.
"""
from fractions import Fraction as F
import argparse, json
from pathlib import Path
from certify_disorder_sharp import verify

def main():
    a=argparse.ArgumentParser();a.add_argument('--out',default='');args=a.parse_args()
    th=F(50203,1000000);sig=F(1,200);fail=F(1,100)
    r_zero=verify(12,2,sig,fail,th,F(7,5))
    r_pi=verify(12,2,sig,fail,th,F(107,200))
    collar=F(1,10)
    origin_r03=F(7,5)-4*collar-th
    pi_r03=F(107,200)-4*collar-th
    assert r_zero['lower_gap_strictly_greater_than']==str(F(1349797,1000000))
    assert r_pi['lower_gap_strictly_greater_than']==str(F(484797,1000000))
    assert origin_r03==F(949797,1000000)
    assert pi_r03==F(84797,1000000)
    out={'event_probability_at_least':'99/100','sigma':'1/200','gaussian_width_strictly_below':str(th),
      'origin_gap1_at_twist_origin_strictly_above':str(F(7,5)-th),
      'pi_gap2_at_twist_origin_strictly_above':str(F(107,200)-th),
      'origin_collar_s_le_1_10_gap1_strictly_above':str(origin_r03),
      'pi_collar_s_le_1_10_gap2_strictly_above':str(pi_r03),
      'probability_simultaneous_over_both_entire_collars':True,
      'tail_bound_exactly_rational_verified':True}
    print(json.dumps(out,indent=2))
    if args.out:Path(args.out).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
