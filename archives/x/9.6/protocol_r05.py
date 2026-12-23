"""Offline trial ledger/scorer and mock interface test. NOT a hardware driver.
Live acquisition must enforce one scheduled event-ready attempt per independent
uniform hidden pair, log no clicks, and keep label file sealed from decoder.
"""
from pathlib import Path
import argparse, csv, hashlib, json, random, secrets
ROOT=Path(__file__).resolve().parent
PAIRS=[('X','X',1),('Y','Y',1),('X','I',1),('I','X',1),('P','Q',0),('Q','P',0),('Y','Z',0),('Z','Y',0)]
CHANNELS={'D++':1,'D+-':0,'D-+':0,'D--':0}
N=6000; K=5643

def decode(clicks, coin):
    # All no-click, multi-click or corrupted records count as trials.
    return CHANNELS[clicks[0]] if len(clicks)==1 and clicks[0] in CHANNELS else coin

def create_schedule(path,n=N):
    # Run on isolated oracle controller only. Secret pair choices independent and uniform.
    data=[{'trial':i,'pair':secrets.randbelow(8)} for i in range(n)]
    raw=json.dumps(data,separators=(',',':')).encode();Path(path).write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()

def evaluate(schedule,ledger,commit,allow_mock=False):
    raw=Path(schedule).read_bytes();assert hashlib.sha256(raw).hexdigest()==commit
    s=json.loads(raw);rows=list(csv.DictReader(open(ledger,newline='')))
    assert len(s)==len(rows)==N
    if not allow_mock: assert all(r['kind']=='MEASURED' for r in rows),'Mock data prohibited'
    correct=0;counts={}
    for i,(a,b) in enumerate(zip(s,rows)):
        assert a['trial']==int(b['trial'])==i and 0<=int(a['pair'])<8
        cs=b['clicks'].split(';') if b['clicks'] else []
        coin=int(b['coin']);assert coin in [0,1]
        decision=decode(cs,coin);assert decision==int(b['decision'])
        correct+=int(decision==PAIRS[int(a['pair'])][2]);flag='single' if len(cs)==1 else 'none' if not cs else 'multiple'
        counts[flag]=counts.get(flag,0)+1
    # A statistical threshold is not an experimental certificate until independent calibration passes.
    return {'data_kind':'MOCK' if allow_mock else 'ledger as supplied; provenance must be audited','trials':N,'successes':correct,'fraction':correct/N,'raw_score_threshold_pass':correct>=K,'calibration_required':True,'count_classes':counts}

def dry_run():
    import tempfile
    # deterministic synthetic demonstration, deliberately not an instrument acquisition.
    r=random.Random(501)
    with tempfile.TemporaryDirectory() as tmp:
        sp=Path(tmp)/'labels.json';lp=Path(tmp)/'ledger.csv'
        s=[{'trial':i,'pair':r.randrange(8)} for i in range(N)];raw=json.dumps(s,separators=(',',':')).encode();sp.write_bytes(raw)
        with lp.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['trial','kind','clicks','coin','decision']);w.writeheader()
            for a in s:
                correct=PAIRS[a['pair']][2];coin=r.randrange(2)
                # synthetic demonstration only: 90.4% delivery, 0.99 ideal decision on arrival.
                cs=[] if r.random()>.904 else [ 'D++' if (correct if r.random()<.99 else 1-correct) else 'D-+' ]
                w.writerow({'trial':a['trial'],'kind':'MOCK','clicks':';'.join(cs),'coin':coin,'decision':decode(cs,coin)})
        out=evaluate(sp,lp,hashlib.sha256(raw).hexdigest(),allow_mock=True);assert out['trials']==N
        try:evaluate(sp,lp,hashlib.sha256(raw).hexdigest())
        except AssertionError:out['live_scorer_rejects_mock']=True
        else:raise AssertionError('mock passed live scorer')
        (ROOT/'protocol_mock_log_r05.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='action',required=True);sub.add_parser('mock');s=sub.add_parser('schedule');s.add_argument('file');e=sub.add_parser('score');e.add_argument('schedule');e.add_argument('ledger');e.add_argument('commit');a=p.parse_args()
    if a.action=='mock':dry_run()
    elif a.action=='schedule':print(create_schedule(a.file))
    else:print(json.dumps(evaluate(a.schedule,a.ledger,a.commit),indent=2))
