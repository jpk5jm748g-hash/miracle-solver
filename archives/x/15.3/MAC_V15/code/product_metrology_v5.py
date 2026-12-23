"""Feed-equivalent product recovery, conversion selectivity and factorial interval intake.
All bounds must be simultaneous, calibrated, include every phase and identify feed origin.
No observations are embedded. Self-test values are synthetic.
"""
from fractions import Fraction as F
from pathlib import Path
import csv,json,sys
ROOT=Path(__file__).resolve().parents[1]
KEYS=['feed','unreacted','recovered_target','unrecovered_target','other_consumed','exergy_input','exergy_useful']
ARMS=['00','10','01','11']

def calculate(row):
    I={k:tuple(F(row[k+'_'+s]) for s in ['lo','hi']) for k in KEYS}
    if any(l<0 or h<l for l,h in I.values()):raise ValueError('invalid interval')
    f,g=I['feed']; a,b=I['unreacted'];p,q=I['recovered_target'];d,e=I['unrecovered_target'];u,v=I['other_consumed'];bi,bj=I['exergy_input'];bo,bp=I['exergy_useful']
    if f<=0 or bi<=0:raise ValueError('nonpositive feed/input lower bound')
    if max(f,a+p+d+u)>min(g,b+q+e+v):raise ValueError('incompatible feed-equivalent ledger')
    if bo>bj:raise ValueError('incompatible exergy ledger')
    # D and U consume feed equivalents; desired coproduct is NOT a second feed-equivalent.
    ylo=max(p/g,1-(b+e+v)/f,F(0));yhi=min(q/f,F(1))
    # recovered selectivity on consumed feed; use complement and direct ratio.
    # If P positive, consumed feed is positive. Otherwise no positive lower bound.
    s_lo=max(p/(g-a),p/(p+e+v)) if p>0 else F(0)
    s_hi=min(F(1),q/max(q+d+u,f-b)) if q+d+u>0 or f-b>0 else F(1)
    # upper formula q/(q+d+u) from monotonicity; if denominator zero use 1
    elo=bo/bj;ehi=min(bp/bi,F(1));
    if ylo>yhi or s_lo>s_hi:raise ValueError('incompatible output intervals')
    return {'Y':(ylo,yhi),'S_recovered':(s_lo,s_hi),'eta_ex':(elo,ehi)}

def evaluate(rows):
    if not rows:return {'status':'NO_MEASUREMENTS'}
    groups={}
    for r in rows:
        arm=r['arm'];block=r['block']
        if arm not in ARMS:raise ValueError('invalid arm')
        if arm in groups.setdefault(block,{}):raise ValueError('duplicate arm in block')
        groups[block][arm]=calculate(r)
    contrasts=[]
    for block,arms in groups.items():
        if set(arms)!=set(ARMS):raise ValueError('incomplete randomized block')
        p=[arms[k]['Y'] for k in ARMS]; contrasts.append((p[3][0]-p[1][1]-p[2][1]+p[0][0],p[3][1]-p[1][0]-p[2][0]+p[0][1]))
    contrast=tuple(sum(c[i] for c in contrasts)/len(contrasts) for i in range(2))
    return {'status':'CONDITIONAL_INTERVALS','blocks':{k:{a:{n:list(map(str,z)) for n,z in v.items()} for a,v in b.items()} for k,b in groups.items()},'mean_factorial_contrast':list(map(str,contrast)),'scope':'valid only for independently calibrated simultaneous feed-equivalent amounts and complete exergy boundary; causal interpretation requires randomized design; no population extrapolation'}

def selftest():
    def row(a,p):
        v={'feed':(1,1),'unreacted':('0.1','0.1'),'recovered_target':(p,p),'unrecovered_target':(0,0),'other_consumed':(F(9,10)-F(p),F(9,10)-F(p)),'exergy_input':(1,1),'exergy_useful':('0.5','0.5')}
        return {'arm':a,'block':'synthetic',**{k+'_'+s:str(v[k][i]) for k in KEYS for i,s in enumerate(['lo','hi'])}}
    rows=[row(a,p) for a,p in zip(ARMS,['0.4','0.5','0.6','0.8'])];r=evaluate(rows);assert r['mean_factorial_contrast']==['1/10','1/10'];assert r['blocks']['synthetic']['11']['S_recovered']==['8/9','8/9'];assert evaluate([])=={'status':'NO_MEASUREMENTS'}
    rows[0]['feed_lo']=rows[0]['feed_hi']='2'
    try:evaluate(rows)
    except ValueError:pass
    else:raise AssertionError('inconsistent ledger accepted')
    print('PASS: exact-rational synthetic tests, no laboratory data')
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:
        path=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'experiment/product_bounds_v5.csv'
        with path.open() as f:print(json.dumps(evaluate(list(csv.DictReader(f))),indent=2))
