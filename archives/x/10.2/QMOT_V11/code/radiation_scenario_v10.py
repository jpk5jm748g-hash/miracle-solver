"""Sensitivity to a few-million radiation Q, not a certified bound on the actual chip."""
from device_sim_v10 import run,ROOT,field
import json
row=run(('isolated_ring_screening_Q3M',12000,1e5,3e6,3e6,field['thermal'][-1]['R4_K4_W']))
(ROOT/'data/radiation_scenario_v10.json').write_text(json.dumps(row,indent=2))
