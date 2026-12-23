"""Repeat the inherited V13 exact continuous-wave-number certificate only.
No inherited simulation or historical result file is overwritten.
"""
from pathlib import Path
import json
root=Path(__file__).resolve().parent
source=(root/'verify_v13.py').read_text().split('# Synthetic simulation:')[0]
ns={'__file__':str(root/'verify_v13.py')}
exec(compile(source,'verify_v13.py','exec'),ns)
result={'scope':'Exact continuous-wave-number certificate and symbolic identities rerun; no simulation.','hurwitz':ns['cert'],'nu':'41/20'}
(root/'results/v15_v13_dependency_recheck.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
