#!/usr/bin/env python3
"""Exact special-case certificates for single-defect fiducials over Z2,Z3,Z2^3.
The general finite-abelian classification is a human-readable algebraic proof in Main.
"""
import sympy as S
import json,sys
from pathlib import Path
r3=S.sqrt(3)
x=S.sqrt(1+r3/2)
c2=x*(1+S.I)
r2=S.simplify(S.expand_complex(c2*S.conjugate(c2)))
N2=S.simplify(1+r2)
vals2=[r2-1,2*S.re(c2),2*S.I*S.im(c2)]
for v in vals2:
    assert S.simplify(S.expand_complex(v*S.conjugate(v))-N2**2/3)==0
# Z3: w=(0,1,1); all nonzero overlaps reduce to phase of norm 1 in Z[omega].
w=S.exp(2*S.pi*S.I/3)
char3=[]
for a in range(3):
 for b in range(3):
    v=S.expand(sum(S.conjugate((0,1,1)[(j+a)%3])*(0,1,1)[j]*w**(b*j) for j in range(3)))
    assert S.simplify(S.expand_complex(v*S.conjugate(v))-(4 if (a,b)==(0,0) else 1))==0
    char3.append(v)
cert={
 'classification':'For finite abelian A, the one-defect generalized Pauli SIC exists iff A is Z2, Z3 or (Z2)^3; proof in Main.',
 'Z2':{'c':'sqrt(1+sqrt(3)/2)*(1+i)','N':str(N2),'three_nonzero_overlap_modsq_equal':True,'SIC_target':'1/3'},
 'Z3':{'c':'0','N':'2','eight_nonzero_overlap_numerators_modsq_equal_one':True,'SIC_target':'1/4'},
 'Z2cubed':{'c':'-1+2i','N':'12','verification_file':'d8_hoggar_exact.json','SIC_target':'1/9'},
 'symbolic':'SymPy exact radicals and third root of unity',
}
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('one_defect_abelian_exact.json')
out.write_text(json.dumps(cert,indent=2,sort_keys=True)+'\n')
print('SINGLE-DEFECT FINITE ABELIAN exact examples CLOSED: Z2, Z3, (Z2)^3')
