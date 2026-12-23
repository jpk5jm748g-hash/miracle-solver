"""Translation twirl of the bounded smeared interaction. Exact momentum masks."""
from fractions import Fraction as F
from pathlib import Path
import json,copy
import r06_field_compile as c
P=Path(__file__).parent
j=copy.deepcopy(c.DATA); modes=j['modes']
labels=[tuple(sum(modes[k][a] for k in occ) for a in range(3)) for occ in j['basis']]
rows=[0]*c.N; edges=[]; nonzero=0
for b in j['blocks']:
    ix=b['basis_ids']; M=b['matrix_scaled']
    for u,i in enumerate(ix):
        for v,k in enumerate(ix):
            if labels[i]!=labels[k]:M[u][v]=0
            if i!=k:rows[i]+=abs(M[u][v])
            if u<v and M[u][v]:edges.append((i,k,M[u][v]))
assert len(edges)==41 and any(i==0 or k==0 for i,k,a in edges)
assert all(labels[i]==labels[k] for i,k,a in edges)
# exact data are the compressed translation-averaged operator, by unitary twirling.
j['total_momentum']=labels;j['interaction']='translation average of bounded smeared cosine';(P/'r06_translation_matrix.json').write_text(json.dumps(j,separators=(',',':'))+'\n')
c.DATA=j;c.edges=edges;c.rows=rows;c.O=F(max(rows),c.S)
out=c.full('translation');assert out['nonzero_offdiagonal_pairs']==41
(P/'r06_translation.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='grid_edges'},indent=2))
