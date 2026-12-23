import numpy as np, json, pathlib
from collections import Counter
from scipy.spatial.distance import cdist
out=pathlib.Path('atomistic_seeds');out.mkdir(exist_ok=True)
def hexcell(a,c):return np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,c]])
def expand(cell,basis,n):
    sc=np.diag(n)@cell
    f=[];s=[]
    for i in np.ndindex(*n):
        for e,x in basis:s.append(e);f.append((np.asarray(x)+i)/n)
    return sc,np.array(f)%1,s

def closest(f,s,cell,center,species=None):
    d=f-np.asarray(center);d-=np.round(d);dist=np.linalg.norm(d@cell,axis=1)
    if species is not None:dist=np.where(np.array(s)==species,dist,np.inf)
    return int(np.argmin(dist))
def remove(f,s,idx):return np.delete(f,idx,axis=0),[e for i,e in enumerate(s) if i!=idx]
rows=[]
def write(name,cell,f,s,note,pbc=(True,True,True)):
    # exact minimum in search of 27 neighbor translations for these cells; floating point geometry check
    x=f@cell;mind=np.inf
    for shift in np.ndindex(3,3,3):
        shift=np.array(shift)-1
        if any(shift[i] and not pbc[i] for i in range(3)):continue
        d=cdist(x,x+shift@cell)
        if not any(shift):np.fill_diagonal(d,np.inf)
        mind=min(mind,float(d.min()))
    assert mind>0.8
    lat=' '.join(f'{v:.10f}' for v in cell.ravel()); pp=' '.join('T' if p else 'F' for p in pbc)
    path=out/(name+'.xyz')
    path.write_text(str(len(s))+'\nLattice="'+lat+'" Properties=species:S:1:pos:R:3 pbc="'+pp+'"\n'+'\n'.join(e+' '+' '.join(f'{v:.10f}' for v in xyz) for e,xyz in zip(s,x))+'\n')
    rows.append({'seed':name,'atoms':len(s),'composition':dict(Counter(s)),'minimum_periodic_distance_A':mind,'cell_A':cell.tolist(),'note':note})
for el,a,c,u in [('Ga',3.189,5.185,.377),('Al',3.112,4.982,.382)]:
    basis=[(el,(0,0,0)),(el,(2/3,1/3,.5)),('N',(0,0,u)),('N',(2/3,1/3,.5+u))]
    cell,f,s=expand(hexcell(a,c),basis,(4,4,3)); i=closest(f,s,cell,[.5]*3,el)
    j=closest(f,s,cell,f[i],'N'); s[i]='N'; f,s=remove(f,s,j)
    write(el+'N_Nantisite_VN',cell,f,s,'Unrelaxed N_cation antisite adjacent to N vacancy, candidate only; GaN inclusion mechanism distinct. Wurtzite nominal lattice.')
cell,f,s=expand(hexcell(2.50,20),[('B',(0,0,.5)),('N',(1/3,2/3,.5))],(8,8,1)); i=closest(f,s,cell,[.5]*3,'B');j=closest(f,s,cell,f[i],'N');s[j]='C';f,s=remove(f,s,i)
write('hBN_VB_CN',cell,f,s,'Unrelaxed carbon substitution next to boron vacancy; negative charge candidate, not computed.',(True,True,False))
cell,f,s=expand(hexcell(3.28,25),[('W',(0,0,.5)),('Se',(1/3,2/3,.5+1.67/25)),('Se',(1/3,2/3,.5-1.67/25))],(7,7,1)); i=closest(f,s,cell,[.5,.5,.55],'Se');f,s=remove(f,s,i)
write('WSe2_VSe',cell,f,s,'Illustrative Se vacancy seed; localized exciton assignment not established. No strain relaxation.',(True,True,False))
basis=[]
for j,(x,y) in enumerate([(0,0),(1/3,2/3),(0,0),(2/3,1/3)]):basis += [('Si',(x,y,j/4)),('C',(x,y,(j/4+3/16)%1))]
for site,center in [('k',[.5,.5,.5]),('h',[.5,.5,.5+1/8])]:
    cell,f,s=expand(hexcell(3.073,10.053),basis,(4,4,2)); allowed=np.array([e=='Si' and abs(z-center[2])<1e-9 for e,z in zip(s,f[:,2])]); assert allowed.any(); d=f-np.asarray(center); d-=np.round(d); i=int(np.argmin(np.where(allowed,np.linalg.norm(d@cell,axis=1),np.inf))); f,s=remove(f,s,i)
    write('4H_SiC_VSi_'+site,cell,f,s,'Ideal ABAC stacking; vacant cation at '+site+'-type stacking position; charge/spin not calculated.')
fcc=np.array([(0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)])
cell,f,s=expand(np.eye(3)*3.567,[('C',x) for x in list(fcc)+list(fcc+.25)],(3,3,3));i=closest(f,s,cell,[.5]*3,'C');d=f-f[i];d-=np.round(d);dr=np.linalg.norm(d@cell,axis=1);dr[i]=np.inf;j=int(np.argmin(dr));mid=(f[i]+d[j]/2)%1
for q in sorted([i,j],reverse=True):f,s=remove(f,s,q)
f=np.vstack([f,mid]);s.append('Si');write('Diamond_split_SiV',cell,f,s,'Split vacancy geometry seed; negative charge and D3d relaxation not calculated.')
cell,f,s=expand(np.eye(3)*5.8687,[('In',x) for x in fcc]+[('P',x) for x in fcc+.25],(5,5,4));d=(f-.5)@cell
for i,e in enumerate(s):
    if e=='P' and (d[i,0]/8)**2+(d[i,1]/8)**2+(d[i,2]/4)**2<=1:s[i]='As'
assert 'As' in s
write('InAs_InP_dot',cell,f,s,'Small coherent ellipsoidal alloy seed on InP lattice; unrelaxed, not representative of measured 1550 nm dot size or spectrum.')
pathlib.Path('material_seed_geometry.json').write_text(json.dumps(rows,indent=2)+'\n')
print(json.dumps({'stage':'atomistic_seed_geometry','families':7,'structures':len(rows),'rows':[{'seed':r['seed'],'atoms':r['atoms'],'min_A':r['minimum_periodic_distance_A']} for r in rows],'scope':'candidate construction only; no DFT, pseudopotentials or relaxation'},indent=2))
