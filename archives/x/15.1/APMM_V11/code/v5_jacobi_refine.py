from v5_jacobi import *
rows=[]
for nr,ns,nz,nb,dt,T in [(11,25,7,48,.10,400),(11,25,7,48,.10,800),(11,25,7,48,.10,1600),(15,33,11,48,.10,800),(15,33,11,48,.05,800)]:
 rows.append(run(nr,ns,nz,nb,dt,T));(D/'v5_jacobi_refine.json').write_text(json.dumps(rows,indent=2))
