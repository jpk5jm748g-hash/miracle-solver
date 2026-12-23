from v5_jacobi import *
rows=[]
for T in [1600,3200,6400]:
 rows.append(run(15,33,11,48,.10,T));(D/'v5_jacobi_slow.json').write_text(json.dumps(rows,indent=2))
