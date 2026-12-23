"""Independent syntax-subset, gate count and nearest-neighbor export audit.
This is not a complete OpenQASM interpreter or an external hardware run.
"""
from pathlib import Path
from fractions import Fraction as F
import json,re
from collections import Counter
P=Path(__file__).parent
field=json.loads((P/'r06_field_compile.json').read_text()); contact=json.loads((P/'r06_contact.json').read_text()); trans=json.loads((P/'r06_translation.json').read_text())
checks=[('field_eco_r06.qasm',10,5,field['economy']['routed']['gates']),('field_full_r06.qasm',18,0,field['full']['logical']['gates']),('field_full_grid_r06.qasm',18,6,field['full']['routed']['gates']),('translation_full_r06.qasm',18,0,trans['logical']['gates']),('translation_full_grid_r06.qasm',18,6,trans['routed']['gates']),('contact_r06.qasm',13,0,contact['logical_gate_count']),('contact_grid_r06.qasm',14,7,contact['grid_gate_count'])]
result={}
for name,n,w,G in checks:
    lines=(P/name).read_text().splitlines(); assert lines[:3]==['OPENQASM 3.0;','include "stdgates.inc";',f'qubit[{n}] q;']; mult=1;counts=Counter(); depth=0
    for line in lines[3:]:
        line=line.strip()
        if line=='}':depth-=1;assert depth==0;continue
        m=re.fullmatch(r'for int k in \[0:(\d+)\] \{',line)
        if m:assert mult==1 and depth==0;mult=int(m[1])+1;depth+=1;continue
        m=re.fullmatch(r'cx q\[(\d+)\], q\[(\d+)\];',line)
        if m:
            a,b=map(int,m.groups());assert a<n and b<n and a!=b
            if w:assert abs(a%w-b%w)+abs(a//w-b//w)==1
            counts['cx']+=1;continue
        m=re.fullmatch(r'rz\((-?\d+)\.0/(\d+)\.0\) q\[(\d+)\];',line)
        if m:
            a,b,i=map(int,m.groups());assert b>0 and i<n; F(a,b);counts['rz']+=1;continue
        m=re.fullmatch(r'(h|x|t|tdg) q\[(\d+)\];',line)
        assert m and int(m[2])<n,line;counts[m[1]]+=1
    assert depth==0 and sum(counts.values())*mult==G
    result[name]={'qubits':n,'primitive_gate_count':G,'loop_multiplier':mult,'counts':{k:v*mult for k,v in counts.items()},'grid_width':w,'result':'PASS'}
(P/'r06_export_audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
