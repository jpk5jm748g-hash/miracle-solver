"""Offline exact-mode audit of a committed R05-format acquisition. Not a hardware driver.
Uses the same four output detectors. Labels become available only after acquisition.
The confidence bound is for the mean conditional probability during these trials,
not a future pointwise device guarantee or a certificate of label isolation.
"""
from pathlib import Path
import argparse,csv,hashlib,json,math,random,tempfile
from protocol_r05 import PAIRS,decode,evaluate,N
EXPECTED=['D++']*4+['D--']*2+['D-+']*2
CHANNELS={'D++','D+-','D-+','D--'}
def audit(schedule,ledger,commit,allow_mock=False,alpha=.0001,povm_error=0.):
    assert 0<alpha<1 and 0<=povm_error<=1
    basic=evaluate(schedule,ledger,commit,allow_mock=allow_mock)
    s=json.loads(Path(schedule).read_bytes());r=list(csv.DictReader(open(ledger,newline='')))
    exact=other=invalid=coin_correct=0;by_pair=[dict(n=0,exact=0,other_correct=0,invalid=0) for _ in PAIRS]
    for a,b in zip(s,r):
        j=int(a['pair']);cs=b['clicks'].split(';') if b['clicks'] else [];coin=int(b['coin']);right=PAIRS[j][2]
        valid=len(cs)==1 and cs[0] in CHANNELS
        good=int(decode(cs,coin)==right);e=int(valid and cs[0]==EXPECTED[j]);o=int(valid and good and not e)
        exact+=e;other+=o;invalid+=int(not valid);coin_correct+=int(not valid and good)
        by_pair[j]['n']+=1;by_pair[j]['exact']+=e;by_pair[j]['other_correct']+=o;by_pair[j]['invalid']+=int(not valid)
    assert basic['successes']==exact+other+coin_correct
    return dict(basic,exact_mode=exact,other_valid_correct=other,invalid_trials=invalid,invalid_coin_correct=coin_correct,mean_conditional_exact_probability_lower=max(0,exact/N-math.sqrt(math.log(1/alpha)/(2*N))),ideal_mode_fidelity_lower=max(0,exact/N-math.sqrt(math.log(1/alpha)/(2*N))-povm_error),alpha=alpha,assumed_uniform_POVM_operator_error=povm_error,by_pair=by_pair)
def mock():
    rng=random.Random(71326)
    with tempfile.TemporaryDirectory() as folder:
        s=Path(folder)/'labels.json';l=Path(folder)/'ledger.csv';labels=[dict(trial=i,pair=rng.randrange(8)) for i in range(N)];raw=json.dumps(labels,separators=(',',':')).encode();s.write_bytes(raw)
        with l.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['trial','kind','clicks','coin','decision']);w.writeheader()
            for a in labels:
                j=a['pair'];u=rng.random();cs=[EXPECTED[j]] if u<.89 else ['D+-'] if u<.92 else [] if u<.98 else ['D++','D--'];coin=rng.randrange(2)
                w.writerow(dict(trial=a['trial'],kind='MOCK',clicks=';'.join(cs),coin=coin,decision=decode(cs,coin)))
        digest=hashlib.sha256(raw).hexdigest();out=audit(s,l,digest,allow_mock=True)
        try:audit(s,l,digest)
        except AssertionError:out['rejects_mock_in_live_mode']=True
        else:raise AssertionError('Mock accepted')
        (Path(__file__).resolve().parent/'mode_audit_mock_r07.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='action',required=True);sub.add_parser('mock');q=sub.add_parser('score');q.add_argument('schedule');q.add_argument('ledger');q.add_argument('commit');q.add_argument('--povm-error',type=float,required=True,help='independently certified uniform operator error, not inferred from ledger');a=p.parse_args()
    if a.action=='mock':mock()
    else:print(json.dumps(audit(a.schedule,a.ledger,a.commit,povm_error=a.povm_error),indent=2))
