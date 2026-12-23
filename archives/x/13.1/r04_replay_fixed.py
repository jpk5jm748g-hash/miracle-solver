"""Independently check every stored finite-alphabet word, and expose the
fully expanded gate stream. No proposal search needed for replay.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import json
from r04_full_walk import circuit,gates
from r04_sk import exact_word_bound
from r04_field import sqrt_up
P=Path(__file__).parent

def fixed_gate_stream():
 row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1];circuit(row)
 data=json.loads((P/'r04_sk_words.json').read_text());words={(r['axis'],F(r['angle'])):r['word'] for r in data['rows']}
 names=['ystar','ystar_dg','zstar_dg','zstar']
 for g in gates:
  if g[0] not in ('ry','rz'):yield g;continue
  name,q,t=g;w=words[(name,abs(t))]
  if t>=0:
   for a in reversed(w):yield (names[int(a)],q)
  else:
   for a in w:yield (names[int(a)^1],q)

def main():
 data=json.loads((P/'r04_sk_words.json').read_text());row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1];base,_=circuit(row);freq=Counter((g[0],abs(g[2])) for g in gates if g[0] in ('ry','rz'));err=base
 for r in data['rows']:
  key=r['axis'],F(r['angle']);w=list(map(int,r['word']));e=exact_word_bound(w,*key)
  assert len(w)==r['length'] and freq.pop(key)==r['uses'] and e<=F(r['certified_error_upper'])<=F(1,10**6)
  err+=r['uses']*e
 assert not freq and err<=F(data['total_vector_error_upper'])<F(1,1000)
 ct=Counter(g[0] for g in fixed_gate_stream());assert sum(ct.values())==data['total_gates']
 print('PASS exact word replay and full stream count:',sum(ct.values()),dict(ct),'error <=',data['total_vector_error_upper'])
if __name__=='__main__':main()
