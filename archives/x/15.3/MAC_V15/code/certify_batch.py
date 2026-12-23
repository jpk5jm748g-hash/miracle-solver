"""Deterministic interval acceptance of externally supplied calibrated batch amounts.
CSV blank template is not experimental evidence. Exact rational decimal arithmetic.
Bounds must have independently established simultaneous coverage; script cannot certify metrology.
"""
import csv,json,sys
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
NAMES=['feed','target','undesired','escape','unreacted','unknown','exergy_in','exergy_target']

def certify(row,delta=F(1,10**6)):
 I={k:tuple(F(row[k+'_'+s]) for s in ['lo','hi']) for k in NAMES}
 assert all(0<=l<=h for l,h in I.values())
 flo,fhi=I['feed']; assert flo>0 and I['exergy_in'][0]>0
 channels=['target','undesired','escape','unreacted','unknown']; masslo=sum(I[k][0] for k in channels); masshi=sum(I[k][1] for k in channels)
 if max(flo,masslo)>min(fhi,masshi):return {'status':'INCONSISTENT_LEDGER'}
 p=I['target'][0]; bad=sum(I[k][1] for k in channels[1:]); ylo=max(p/fhi,1-bad/flo,F(0)); assert ylo<=1
 slo=p/(p+I['undesired'][1]+I['unknown'][1]) if p>0 else F(0)
 elo=I['exergy_target'][0]/I['exergy_in'][1]
 if elo>1:return {'status':'INCONSISTENT_EXERGY'}
 return dict(status='INTERVAL_TARGET_MET' if min(ylo,slo,elo)>=1-delta else 'TARGET_NOT_CERTIFIED',yield_lower=str(ylo),selectivity_lower=str(slo),exergy_lower=str(elo),tolerance=str(delta),scope='conditional on calibrated simultaneous bounds and complete channel ledger; not proof of universal yield')

def selftest():
 v={'feed':(1,1),'target':('0.9999995',1),'undesired':(0,'0.0000001'),'escape':(0,'0.0000001'),'unreacted':(0,'0.0000001'),'unknown':(0,'0.0000002'),'exergy_in':(1,1),'exergy_target':('0.999999',1)}
 row={k+'_'+s:str(x[i]) for k,x in v.items() for i,s in enumerate(['lo','hi'])}; assert certify(row)['status']=='INTERVAL_TARGET_MET'
 row['unknown_lo']='0.01';row['unknown_hi']='0.02';assert certify(row)['status']=='INCONSISTENT_LEDGER'
 print('PASS: synthetic exact-rational tests, no measured data')
if __name__=='__main__':
 if '--self-test' in sys.argv:selftest()
 else:
  p=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'experiment/calibrated_bounds_template.csv'
  with p.open() as f: rows=list(csv.DictReader(f))
  print(json.dumps([certify(r) for r in rows] if rows else {'status':'NO_MEASUREMENTS'},indent=2))
