"""Exact rational witness for the unmodified four-slice doped HS representation.
No external solver; determinant is the 24-term Leibniz formula.
"""
from fractions import Fraction as F
from itertools import permutations
from functools import reduce
import json
E=[[F(x,16) for x in r] for r in [[25,15,9,15],[15,25,15,9],[9,15,25,15],[15,9,15,25]]]
I=[[F(i==j) for j in range(4)] for i in range(4)]
def mul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(4)) for j in range(4)]for i in range(4)]
def det(a):return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*reduce(lambda x,i:x*a[i][p[i]],range(4),F(1)) for p in permutations(range(4)))
sets=[(0,2),(1,2),(1,3),(2,3)]
up=I;dn=I;z=F(2);a=F(1,10)
for l,s in enumerate(sets):
    d=[(F(4) if j in s else F(1,4))*(a if l==0 else 1) for j in range(4)]
    up=mul([[E[i][j]*d[j] for j in range(4)] for i in range(4)],up)
    dn=mul([[E[i][j]/d[j] for j in range(4)] for i in range(4)],dn)
f=lambda B:det([[I[i][j]+z*B[i][j] for j in range(4)]for i in range(4)])
u,v=f(up),f(dn); assert u<0<v
assert det(E)==1
print(json.dumps({'status':'PASS','z':str(z),'a':str(a),'up':str(u),'down':str(v),'weight':str(u*v),'weight_float':float(u*v)},indent=2))
