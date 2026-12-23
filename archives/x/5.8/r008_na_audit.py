"""Exact arithmetic audit of printed QE XML, and separate numerical resolution diagnostics.
All energies are electronic smeared free energies F, plus external pressure work.
Finite printed candidate ranking, not a physical error enclosure or global phase search.
"""
from pathlib import Path
import json,zipfile,hashlib,xml.etree.ElementTree as ET,re
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent
EV=F('27.211386245988'); A0=F('0.529177210544'); GPa=F('160.2176634')
RELAX=[('bcc',16591230470,'31a4e20ef3aae6f1f999077f90056d0650c24c1d9ad7876461a7859b84820bf1'),('fcc',16589493932,'7ae97b118198800a7c6bb908ff1ced7be23acccae40f11c87b77d3f75f0c18d6'),('cI16',16592041014,'1ff690f70a5b1fdde3f8f9ba361038e38b94ba1635920dfd42a9112ef3479602'),('hP4',16591032208,'0f915f0ed1cce1674ce4bbe3ba59df35f6b5e577f269e0c54f09af8f720593c1')]

def det(a):return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
def load(aid,dig):
    p=ROOT/f'github-actions-artifact-{aid}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==dig
    z=zipfile.ZipFile(p);assert z.testzip() is None;return z

def read_xml(z,name):
    x=ET.fromstring(z.read(name)).find('output');a=x.find('atomic_structure');n=int(a.attrib['nat']);cell=[[F(y) for y in a.find('cell/'+k).text.split()] for k in ['a1','a2','a3']];v=abs(det(cell))*A0**3/n;e=F(x.find('total_energy/etot').text)*EV/n
    # A sampled nominal gap only for even valence count. No charge-gap certificate.
    gap=None
    if n%2==0:
        es=[[F(y) for y in a.text.split()] for a in x.iter('eigenvalues')];assert es and all(len(y)>9*n//2 for y in es)
        gap=(min(y[9*n//2] for y in es)-max(y[9*n//2-1] for y in es))*EV
    return n,v,e,gap,cell

def audit():
    rows=[];ref={}
    for phase,aid,dig in RELAX:
        with load(aid,dig) as z:
            t=z.read('relax.out').decode();assert 'JOB DONE.' in t and 'bfgs converged' in t.lower()
            n,v,e,gap,cell=read_xml(z,'final.xml');p=F(re.findall(r'P=\s*([-+\d.Ee]+)',t)[-1])/10
            h=e+200*v/GPa;ref[phase]=(v,e,h)
            r=dict(phase=phase,artifact=aid,sha256=dig,nat=n,volume_A3_atom=float(v),final_pressure_GPa=float(p),electronic_F_eV_atom=float(e),H200_eV_atom=float(h),exact_H200=str(h),exact_V=str(v),last_force_Ry_bohr=float(F(re.findall(r'Total force\s*=\s*([-+\d.Ee]+)',t)[-1])),nominal_sample_gap_eV=float(gap) if gap is not None else None,optimizer_converged=True)
            rows.append(r)
    best=min(ref,key=lambda k:ref[k][2]);assert best=='hP4';v0,e0,h0=ref[best];cross=[]
    for r in rows:
        phase=r['phase'];v,e,h=ref[phase];r['relative_H_eV_atom']=float(h-h0)
        if phase!=best:
            assert v>v0 and h>h0
            pstar=GPa*(e0-e)/(v-v0);cross.append(dict(other=phase,fixed_cell_crossing_GPa=float(pstar),exact_crossing=str(pstar),margin_at_200_meV=float(1000*(h-h0))))
    # Affine ranking on frozen printed cells: all competitors larger volume than hP4.
    threshold=max(F(r['exact_crossing']) for r in cross);assert threshold<200
    res=[]
    for phase,aid,dig in json.loads((ROOT/'r008_resolution_artifacts.json').read_text()):
        with load(aid,dig) as z:
            for row in json.loads(z.read('results.json')):
                k=row['k'];name=f'na_100_{k}';t=z.read(name+'.out').decode();assert 'JOB DONE.' in t and 'convergence has been achieved' in t
                n,v,e,gap,cell=read_xml(z,name+'.xml');h=e+200*v/GPa
                res.append(dict(phase=phase,k=k,cut_Ry=100,artifact=aid,sha256=dig,nat=n,H200_eV_atom=float(h),exact_H200=str(h),delta_vs_80Ry_relaxed_meV_atom=float(1000*(h-ref[phase][2])),pressure_GPa=row['pressure_GPa'],nominal_sample_gap_eV=float(gap) if gap is not None else None,volume_A3_atom=float(v)))
    # compare the finest completed fixed-cell results; not an error bound
    fine={r['phase']:r for r in res};bestfine=min(fine,key=lambda k:F(fine[k]['exact_H200'])) if fine else None
    for r in res:
        r['relative_to_finest_hP4_meV_atom']=float(1000*(F(r['exact_H200'])-F(fine['hP4']['exact_H200']))) if 'hP4' in fine else None
    out=dict(scope='Exact arithmetic of literal printed electronic-model outputs; numerical discretization and physical errors not bounded.',relaxation=rows,affine_fixed_cell_comparisons=cross,affine_fixed_cell_hP4_wins_above_GPa=float(threshold),resolution=res,finest_completed_phase=bestfine)
    (ROOT/'r008_na_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':audit()
