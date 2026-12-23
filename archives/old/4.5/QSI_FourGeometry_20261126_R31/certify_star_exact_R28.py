"""Exact, integer-only certification of QSI-28 six-leaf star singular spectrum.

For each sector with k spin-up leaves, build the lowering matrix B_k with
integer entries 0 or 1 and compute charpoly(B_k.T B_k) in Z[x] using SymPy.
This is not floating point diagonalization.
"""
from itertools import combinations
import json
from pathlib import Path
from sympy import Matrix, symbols, factor_list

ROOT=Path(__file__).resolve().parent
x=symbols('x')
all_results=[]
max_eigenvalue=0
for k in range(7):
    src=[sum(1<<j for j in z) for z in combinations(range(6),k)]
    dst=[sum(1<<j for j in z) for z in combinations(range(6),k-1)] if k>0 else []
    row={value:i for i,value in enumerate(dst)}
    B=Matrix.zeros(len(dst),len(src))
    for col,mask in enumerate(src):
        for j in range(6):
            if (mask>>j)&1:
                B[row[mask^(1<<j)],col]=1
    G=B.T*B
    cp=G.charpoly(x).as_expr()
    scalar, factors=factor_list(cp)
    roots={}
    for poly,multiplicity in factors:
        r=poly.as_poly(x)
        assert r.degree()==1 and r.LC()==1
        val=int(-r.TC())
        assert val>=0
        roots[str(val)]=int(multiplicity)
        max_eigenvalue=max(max_eigenvalue,val)
    assert scalar==1 and sum(roots.values())==len(src)
    all_results.append({'number_spin_up':k,'dimension':len(src),'gram_eigenvalues':roots})
assert max_eigenvalue==12
result={'status':'EXACT PASS','matrix':'six_leaf_star_lowering','arithmetic':'SymPy exact integers',
    'maximum_gram_eigenvalue':max_eigenvalue,'maximum_singular_norm_squared':max_eigenvalue,
    'sectors':all_results}
out=ROOT/'data/star_R28_exact.json'
out.parent.mkdir(exist_ok=True)
out.write_text(json.dumps(result,indent=2)+'\n')
print('QSI-28 exact star characteristic polynomials: PASS')
for item in all_results:print(item)
