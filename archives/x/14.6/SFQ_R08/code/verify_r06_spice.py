"""Independent nominal SPICE waveform regression (not a stochastic BER proof)."""
from pathlib import Path
import math,json
p=Path(__file__).resolve().parent/'jtl_r06_alternative.dat'
rows=[list(map(float,x.split())) for x in p.read_text().splitlines() if x.strip()]
assert len(rows)>1 and all(len(x)==4 and all(math.isfinite(y) for y in x) for x in rows)
assert all(b[0]>a[0] for a,b in zip(rows,rows[1:])), 'non-increasing output time'
phi0=2.0678338484619295e-15
ratios=[sum((b[0]-a[0])*(a[i]+b[i])/2 for a,b in zip(rows,rows[1:]))/phi0 for i in range(1,4)]
assert max(abs(x-1) for x in ratios)<.02, ratios
print(json.dumps({'status':'PASS','flux_ratios':ratios,'samples':len(rows),'scope':'finite-edge nominal settled voltage integrals only'},indent=2))
