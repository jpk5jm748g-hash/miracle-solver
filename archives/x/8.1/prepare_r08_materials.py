"""Reconcile historical material labels with explicit unrelaxed geometries.
Existing seed files are not overwritten. No electronic/force calculation is performed.
"""
from pathlib import Path
from collections import Counter
import numpy as np,json,itertools
ROOT=Path(__file__).resolve().parent
out=ROOT/'atomistic_seeds';out.mkdir(exist_ok=True)
shifts=np.array(list(itertools.product([-1,0,1],repeat=3)),float)
def hexcell(a,c):return np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,c]])
def expand(cell,basis,n):
    a=np.diag(n)@cell
    f=[];s=[]
    for i in np.ndindex(*n):
        for e,x in basis:s.append(e);f.append((np.array(x)+i)/n)
    return a,np.array(f)%1,s
def distances(f,target,A):return np.min(np.linalg.norm((f[:,None,:]-target[None,None,:]+shifts[None,:,:])@A,axis=2),axis=1)
def closest(f,s,target,A,element,exclude=()):
    d=distances(f,target,A)
    d[np.array(s)!=element]=np.inf
    for j in exclude:d[j]=np.inf
    return int(np.argmin(d))
def write(name,A,f,s,removed,change,record,pbc=(True,True,True)):
    keep=[i for i in range(len(s)) if i not in removed]
    sy=[change.get(i,s[i]) for i in keep];xyz=f[keep]@A
    delta=xyz[:,None,:]-xyz[None,:,:];mind=np.inf
    for sh in shifts:
        if any(sh[i] and not pbc[i] for i in range(3)):continue
        d=np.linalg.norm(delta+sh@A,axis=-1)
        if not sh.any():np.fill_diagonal(d,np.inf)
        mind=min(mind,float(d.min()))
    assert mind>.8
    p=out/(name+'.xyz')
    p.write_text(str(len(sy))+'\nLattice="'+' '.join(f'{v:.10f}' for v in A.ravel())+'" Properties=species:S:1:pos:R:3 pbc="'+' '.join('T' if v else 'F' for v in pbc)+'"\n'+'\n'.join(e+' '+' '.join(f'{v:.10f}' for v in pos) for e,pos in zip(sy,xyz))+'\n')
    return dict(file=p.name,composition=dict(Counter(sy)),atoms=len(sy),minimum_periodic_distance_A=mind,removed_fractional=[f[i].tolist() for i in removed],substitution_fractional=[dict(site=f[i].tolist(),from_element=s[i],to_element=change[i]) for i in change],**record)
rows=[]
for el,a,c,u in [('Ga',3.189,5.185,.377),('Al',3.112,4.982,.382)]:
    basis=[(el,(0,0,0)),(el,(2/3,1/3,.5)),('N',(0,0,u)),('N',(2/3,1/3,.5+u))]
    A,f,s=expand(hexcell(a,c),basis,(4,4,3))
    i=closest(f,s,np.array([.5]*3),A,el);j=closest(f,s,f[i],A,'N')
    if el=='Ga':
        l=closest(f,s,f[i],A,'N',(j,))
        row=write('GaN_NGa_VN_CN_r08',A,f,s,[j],{i:'N',l:'C'},dict(scope='unrelaxed explicit carbon-containing candidate, not established as an emitting complex',charge_spin='unspecified; compare candidate charge/spin sectors'))
        assert row['composition']=={'Ga':95,'N':95,'C':1}
    else:
        row=write('AlN_VAl_VN_r08',A,f,s,[i,j],{},dict(scope='unrelaxed nearest-neighbor divacancy candidate; distinct from antisite-vacancy seed',charge_spin='unspecified; compare candidate charge/spin sectors'))
        assert row['composition']=={'Al':95,'N':95}
    rows.append(row)
A,f,s=expand(hexcell(2.50,20),[('B',(0,0,.5)),('N',(1/3,2/3,.5))],(8,8,1))
i=closest(f,s,np.array([.5]*3),A,'B')
row=write('hBN_VB_only_r08',A,f,s,[i],{},dict(scope='unrelaxed larger bare vacancy distinct from VB-CN candidate and 7-atom solver reference',charge_spin='negative charge, spin imbalance 2 is a hypothesis, not calculated'),(True,True,False))
assert row['composition']=={'B':63,'N':64};rows.append(row)
(ROOT/'material_seed_reconciliation_r08.json').write_text(json.dumps({'new_seeds':rows,'historical_fixes':['GaN historical file lacks C; keep as a separate binary-complex candidate.','AlN historical file has antisite/vacancy, not a divacancy.','The public charged bare boron vacancy has no carbon and cannot certify VB-CN.','WSe2 vacancy seed does not contain an imposed strain or excitonic eigenstate.','The III-V dot seed does not define the actual grown dot shape.'],'scope':'Geometry identity reconciliation only; no relaxation, excited-state or pseudopotential certification.'},indent=2)+'\n')
print(json.dumps(rows,indent=2))
