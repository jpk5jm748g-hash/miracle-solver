# Public arithmetic benchmark: Sahoo, Das, Spiesberger PRD 103 L111303 (2021), Table III.
# DOI: 10.1103/PhysRevD.103.L111303. Published inputs only.
from fractions import Fraction as F
import json, sys
def sumrow(row): return sum(map(F,row.split()),F(0))
rows={"DHF":"-0.0017 0.7264 0.0137","RCCSD":"-0.0019 0.8623 0.0357","RCCSDT_DC":"-0.0018 0.8594 0.0391","RCCSDT_corrected":"-0.0018 0.8594 0.0391 -0.0055 -0.0028 0.0026 0.0003 -0.00377"}
r={k:str(float(sumrow(v))) for k,v in rows.items()}
assert sumrow(rows["RCCSDT_corrected"])==F("0.88753")
assert abs(sumrow(rows["RCCSDT_corrected"])-F("0.8893"))>F("0.001")
print(json.dumps({"python":sys.version,"table_sums":r,"published_final":"0.8893","note":"RCCSDT printed component sum differs; inspect scope/footnotes, not an independent atomic calculation"},indent=2))
