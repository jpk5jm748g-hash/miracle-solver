"""Audit completed QE variable-cell calculations; output energy is smeared free energy.
No global phase claim; fixed external pressure 200 GPa, no XC or k-point error bound.
"""
from pathlib import Path
import json,zipfile,hashlib,xml.etree.ElementTree as ET,re,numpy as np
ROOT=Path(__file__).resolve().parent
ART=[('bcc',16591230470,'31a4e20ef3aae6f1f999077f90056d0650c24c1d9ad7876461a7859b84820bf1'),('fcc',16589493932,'7ae97b118198800a7c6bb908ff1ced7be23acccae40f11c87b77d3f75f0c18d6')]
if __name__=='__main__':
    rows=[]
    for phase,aid,dig in ART:
        p=ROOT/f'github-actions-artifact-{aid}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==dig
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None;t=z.read('relax.out').decode();assert 'JOB DONE.' in t
            x=ET.fromstring(z.read('final.xml')).find('output');a=x.find('atomic_structure');n=int(a.attrib['nat']);cell=np.array([[float(y) for y in a.find('cell/'+k).text.split()] for k in ['a1','a2','a3']]);V=abs(np.linalg.det(cell))*.529177210544**3/n
            E=float(x.find('total_energy/etot').text)*27.211386245988/n;P=float(re.findall(r'P=\s*([-+\d.Ee]+)',t)[-1])/10
            H=E+200*V/160.2176634
            rr=dict(phase=phase,artifact=aid,sha256=dig,nat=n,volume_A3_atom=V,final_pressure_GPa=P,energy_eV_atom=E,H200_eV_atom=H,bfgs_converged='bfgs converged' in t.lower(),last_force_Ry_bohr=float(re.findall(r'Total force\s*=\s*([-+\d.Ee]+)',t)[-1]),cell_bohr=cell.tolist())
            rows.append(rr)
    mn=min(r['H200_eV_atom'] for r in rows)
    for r in rows:r['relative_H_eV_atom']=r['H200_eV_atom']-mn
    print(json.dumps(rows,indent=2));(ROOT/'r007_relax.json').write_text(json.dumps(rows,indent=2)+'\n')
