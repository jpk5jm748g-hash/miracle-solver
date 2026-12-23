#!/usr/bin/env python3
"""Exact line search combining R8 certified trial and new span-10 proposal.
Two backends independently evaluate the norm and cross product of the correction.
"""
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
ROOT=Path(__file__).resolve().parent

def load(name):return json.loads((ROOT/name).read_text())
def run(backend):
    if backend=='bitmask':
        from check_r5 import act,pack,dot
    else:
        from verify_r2 import act
        def pack(s):return s
        def dot(a,b):
            if len(a)>len(b):a,b=b,a
            return sum(v*b.get(k,0) for k,v in a.items())
    v=load('drude_r7.json');w=load('drude_r8.json');n=load('drude_r10.json');S=v['scale'];assert S==w['scale']==n['scale']
    dd={k:n['coefficients'].get(k,0)-v['coefficients'].get(k,0) for k in set(n['coefficients'])|set(v['coefficients'])}
    def expand(x):
        out={}
        for k,c in x.items():
            if c:
                t=tuple(map(int,k));out[pack(t)]=c;out[pack(t[::-1])]=-c
        return out
    Y=expand(dd);D=expand(w['corrections']);AY=act(Y);AD=act(D)
    den=dot(AY,AY);cross=dot(AD,AY);assert den>0
    old,new,base=F(v['exact']),F(n['exact']),F(w['exact'])
    g=(S*S*(old-new)+den)/2-cross
    assert g.denominator==1
    # R8 residual projected on the new exact correction direction.
    q=g/den;val=base-g*g/(den*S*S)
    assert 0<=val<=base
    # In the independent backend, recompute the R7 gradient from the full trial
    # using skew symmetry, without trusting the norm-difference shortcut.
    if backend!='bitmask':
        X=expand(v['coefficients']);J={pack((2,3)):1,pack((3,2)):-1}
        # Direct residual of the old trial, new trial and R8 trial.
        A7=act(X);r={k:-c for k,c in A7.items()}
        for k,c in J.items():r[k]=r.get(k,0)+S*c
        assert F(dot(r,r),S*S)==old
        r8=r.copy()
        for k,c in AD.items():r8[k]=r8.get(k,0)-c
        assert F(dot(r8,r8),S*S)==base and dot(r8,AY)==g
        for k,c in AY.items():r[k]=r.get(k,0)-c
        assert F(dot(r,r),S*S)==new
        a,b=q.numerator,q.denominator
        rj={k:b*c for k,c in r8.items()}
        for k,c in AY.items():rj[k]=rj.get(k,0)-a*c
        assert F(dot(rj,rj),(b*S)**2)==val
    data={'status':'PASS','backend':backend,'correction_terms':len(Y),'action_terms':len(AY),'norm_squared':den,'cross':cross,'gradient':str(g),'line_coefficient':str(q),'previous_exact':str(base),'exact':str(val),'upper':float(val),'improvement':float(base-val),'sources':{fn:hashlib.sha256((ROOT/fn).read_bytes()).hexdigest() for fn in ('drude_r7.json','drude_r8.json','drude_r10.json')}}
    if backend!='bitmask':
        prior=load('joint_drude_r10.json')
        for k in ('norm_squared','cross','gradient','line_coefficient','exact'):assert data[k]==prior[k]
    path='joint_drude_r10.json' if backend=='bitmask' else 'independent_drude_r10.json'
    (ROOT/path).write_text(json.dumps(data,indent=2)+'\n');print(data,flush=True)
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'bitmask')
