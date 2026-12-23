"""Parse retrieved external log excerpts, without simulating or changing the raw data."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
log=Path('github_meep_log_excerpt.txt').read_text()
rows=[json.loads(line.split('FDTD_RESULT ',1)[1]) for line in log.splitlines() if 'FDTD_RESULT {' in line]
assert len(rows)==5
records=[]
for k,r in enumerate(rows):
    record={'run':46546010022 if k<2 else 46546267111,'after_sources':45 if k<2 else 150,**r}
    record['positive_imaginary_fits']=sum(m['decay']>0 for side in ('left_modes','right_modes') for m in r[side])
    records.append(record)
report={'repository':'jpk5jm748g-hash/miracle-solver','branch':'solver-meep-3d-20261201','PR':111,'workflow_id':436355354,'runs':[{'commit':'9a4267a6cdd94e843849e17108004cd361fcf737','id':46545723555,'job':142295804045,'status':'failure','reason':'apt package python3-meep unavailable (exit 100); FDTD skipped'},{'commit':'13940a5abdedac598ae504fdb75728fb834e172d','id':46546010022,'job':142296792172,'status':'success','elapsed_simulation_seconds':8.574},{'commit':'a6bf05badf101188385fadf46f9a99142ba41e83','id':46546267111,'job':142297699240,'status':'success','elapsed_simulation_seconds':126.8701}], 'environment':{'runner':'ubuntu-24.04','runner_version':'2.338.2','image_version':'20261122.23.1','python':'3.12.16','pymeep':'1.35.1','build':'nompi_py312h7a316d3_100','numpy':'2.5.5'}, 'results':records,'scope':'Generic dimensionless 3D two-ring geometry, full-vector FDTD execution; no spectral-convergence or EP certificate, no R1 device calibration. Positive imaginary fits are retained as invalid passive-pole candidates.'}
Path('github_meep_evidence.json').write_text(json.dumps(report,indent=2)+'\n')
fig,ax=plt.subplots(figsize=(7.2,4.1))
for k,r in enumerate(records[2:]):
    for side,mkr,col in [('left_modes','o','tab:blue'),('right_modes','x','tab:orange')]:
        ax.scatter([m['f'] for m in r[side]],[m['decay'] for m in r[side]],s=18+12*k,marker=mkr,facecolors='none' if mkr=='o' else None,color=col,alpha=.65,label=f'{side.split("_")[0]}, res {r["resolution"]}')
ax.axhline(0,color='black',lw=.8);ax.set_xlabel('Real frequency (c / length unit)');ax.set_ylabel('Imaginary frequency (c / length unit)');ax.set_title('Retrieved Harminv fits: not a converged EP spectrum');ax.grid(alpha=.2);ax.legend(fontsize=7,ncol=2);fig.tight_layout();fig.savefig('r3_meep_poles.pdf');plt.close(fig)
for r in records:print(r['run'],r['resolution'],r['samples'],len(r['left_modes']),len(r['right_modes']),r['positive_imaginary_fits'])
