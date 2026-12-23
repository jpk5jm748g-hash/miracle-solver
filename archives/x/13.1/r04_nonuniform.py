"""Exact certification of two nonuniform four-site product formulas.
Fixed rational inputs proposed by a floating-point search; only integer
Taylor and matrix-power enclosures determine acceptance.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from r03_exact_ring import A,B,expcert,combine,diff_upper
P=Path(__file__).parent

def exp_block(H,c):return expcert(H*c.numerator,20*c.denominator)
def angle(x):return f'({x.numerator}.0/{x.denominator}.0)'
def certify(a,b,name):
 assert sum(a)==sum(b)==1 and len(b)==len(a)+1
 U=expcert(A+B,20); V=exp_block(B,b[0]); q=['OPENQASM 3.0;','include "stdgates.inc";','qubit[4] q;']
 # Matrix product is written left-to-right; execution is reversed.
 blocks=[('B',b[0])]
 for x,y in zip(a,b[1:]):
  V=combine(combine(V,exp_block(A,x)),exp_block(B,y));blocks += [('A',x),('B',y)]
 for kind,c in reversed(blocks):
  for j in range(4):
   if kind=='B':q.append(f'rx{angle(F(7,5)*c)} q[{j}];')
   else:
    k=(j+1)%4; q += [f'cx q[{j}], q[{k}];',f'rz{angle(F(9,10)*c*(-1 if j==3 else 1))} q[{k}];',f'cx q[{j}], q[{k}];']
 gates=len(q)-3; assert gates==16*len(a)+4
 err=diff_upper(U,V);total=err+gates*F(1,10**6);assert total<F(1,100),float(total)
 (P/f'twisted_ring_{name}.qasm').write_text('\n'.join(q)+'\n')
 return {'a':list(map(str,a)),'b':list(map(str,b)),'gates':gates,'ideal_error_upper':str(err),'total_error_upper':str(total),'total_decimal':float(total),'negative_pulses':min(a+b)<0,'absolute_a_action':str(sum(map(abs,a))),'absolute_b_action':str(sum(map(abs,b))),'scope':'feasible nonuniform product, no global optimality claim; equal primitive costs, gate noise 1e-6'}
def main():
 rows=[certify([F(-1444049,10**6),F(2),F(444049,10**6)], [F(266248,10**6),F(-18246,10**6),F(570549,10**6),F(181449,10**6)],'r04'),
 certify([F(1,5)]*5,[F(91586,10**6),F(204199,10**6),F(204215,10**6),F(204215,10**6),F(204199,10**6),F(91586,10**6)],'r04_positive')]
 (P/'r04_nonuniform.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
