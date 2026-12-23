"""Refinement of R03 m=17000 benchmark; not a continuum certificate."""
import pathlib
P=pathlib.Path(__file__).resolve().parents[1]
exec(compile((P/'code'/'phase_r03.py').read_text().split('rows=[]\nfor m in')[0],str(P/'code'/'phase_r03.py'),'exec'))
rows=[]
for p,step in [(24,.075),(26,.075),(26,.05)]:
    rr=test(17000,p,step); rows.append(rr); print(rr,flush=True)
    (P/'data'/'r04_phase.json').write_text(json.dumps(rows,indent=2))
