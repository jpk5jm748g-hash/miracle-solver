"""Exact integer inequalities for the R09 disjoint allocation and readiness budget."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
P=Path(__file__).resolve().parent
q=F('0.98739365');s=F('0.999');r=1-q*s;N=10000;m=3;k=8115
# A(k)=u^(N-k)*v^k / denominator^(3*N+k), with u=D^3-R^3,v=D^4-R^4.
D=r.denominator;R=r.numerator;u=D**m-R**m;v=D**(m+1)-R**(m+1)
def group_compare(k0):
    num=pow(u,N-k0)*pow(v,k0);den=pow(D,m*N+k0)
    return 200*num-199*den
assert group_compare(k)>=0 and group_compare(k-1)<0
# Exact binomial availability for the pooled case. Certify the displayed h bracket.
a=q*s;D=a.denominator;A=a.numerator;B=D-A
num=sum(comb(108,j)*pow(A,j)*pow(B,108-j) for j in range(100,109));den=D**108
AVnum=pow(num,100);AVden=pow(den,100)
def h_compare(h):
    h=F(h);return 100*AVnum*pow(h.numerator,N)-99*AVden*pow(h.denominator,N)
lo='0.99999917972028';hi='0.99999917972029'
assert h_compare(lo)<0 and h_compare(hi)>0
out={'method':'exact Python integer arithmetic (no float comparison in the certificates)','minimum_candidate_count_at_0.995':38115,'one_fewer_fails':True,'pooled_required_h_strict_bracket':[lo,hi],'independent_readiness_inputs':[str(q),str(s)],'scope':'disjoint integer allocation and pooled scalar loss models only'}
(P/'r09_exact_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
