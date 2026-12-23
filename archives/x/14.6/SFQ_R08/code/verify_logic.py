"""Bit-level reference for the HDL equations, not an HDL simulator."""
import json,random
from pathlib import Path

def add(a,b,w):
 c=0;s=0
 for j in range(w):
  x=(a>>j)&1;y=(b>>j)&1
  s|=(x^y^c)<<j;c=(x&y)|(x&c)|(y&c)
 return s
for a in range(256):
 for b in range(256): assert add(a,b,8)==(a+b)%256
rng=random.Random(20261126)
for _ in range(100000):
 a=rng.getrandbits(32);b=rng.getrandbits(32);assert add(a,b,32)==(a+b)%2**32
for a,b in [(0,0),(2**32-1,1),(2**32-1,2**32-1)]:assert add(a,b,32)==(a+b)%2**32
out={'eight_bit_exhaustive_pairs':65536,'seeded_32_bit_pairs':100000,'boundary_pairs':3,'status':'PASS','scope':'Python reference equations only; Verilog simulator not present; gate mapping not performed.'}
(Path(__file__).resolve().parents[1]/'data'/'logic_tests.json').write_text(json.dumps(out,indent=2)+'\n'); print(out)
