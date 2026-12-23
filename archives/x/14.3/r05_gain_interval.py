from mpmath import iv
from pathlib import Path
iv.dps=50
T=iv.mpf([76,100]);a=200/(1+iv.exp(iv.mpf('.035')/(iv.mpf('0.00008617333262145')*T)));ret=iv.sqrt(iv.mpf('.988')*iv.mpf('.997'))
# max(0,a/8-b) bounded by its positive value at T=100.
L=ret*iv.exp((a.b/8-iv.mpf('.02'))*iv.mpf('.005')/2)
assert L.b<iv.mpf('.993491')
result='50 decimal outward interval; T in [76,100] K, exact scalar map contraction upper bound: '+str(L)+'\n'
Path('r05_gain_interval.txt').write_text(result);print(result)
