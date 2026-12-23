from ase import Atoms
from ase.build import surface
from ase.io import write
import numpy as np
# Public conventional anatase: a=3.785 A, c=9.514 A, u=.208.
a,c,u=3.785,9.514,.208
Ti=[(0,0,0),(.5,.5,.5),(0,.5,.25),(.5,0,.75)]
O=[(0,0,u),(.5,.5,.5+u),(0,0,1-u),(.5,.5,.5-u),
   (0,.5,.25+u),(.5,0,.75+u),(0,.5,.25-u),(.5,0,.75-u)]
bulk=Atoms('Ti4O8',scaled_positions=Ti+O,cell=[a,a,c],pbc=True)
slab=surface(bulk,(1,0,1),2,vacuum=15.,periodic=True)
z=slab.positions[:,2]; top=slab.positions[np.argmax(z)]
bottom=slab.positions[np.argmin(z)]
for name,height in [('clean',None),('au24',2.4),('au28',2.8)]:
    s=slab.copy()
    if height:
        s+=Atoms('Au2',positions=[top+[0,0,height],bottom-[0,0,height]])
    s.wrap()
    write(name+'.xyz',s,format='extxyz')
    pos=s.positions; assert np.min(s.get_all_distances(mic=True)+np.eye(len(s))*1e6)>1.5
    species=sorted(set(s.get_chemical_symbols()))
    pp={el:f'{el}.pbe-'+('spn' if el=='Ti' else 'n')+'-rrkjus_psl.1.0.0.UPF' for el in species}
    masses={'Au':196.96657,'Ti':47.867,'O':15.999}
    inp=f"""&CONTROL
  calculation='scf', prefix='{name}', pseudo_dir='./pseudo', outdir='./tmp-{name}', tprnfor=.true.
/
&SYSTEM
  ibrav=0, nat={len(s)}, ntyp={len(species)}, ecutwfc=55, ecutrho=550,
  occupations='smearing', smearing='mv', degauss=0.02, nosym=.true.
/
&ELECTRONS
  conv_thr=1.0d-8, mixing_beta=0.3, electron_maxstep=160
/
ATOMIC_SPECIES
"""
    inp+=''.join(f'{el} {masses[el]} {pp[el]}\n' for el in species)
    inp+='CELL_PARAMETERS angstrom\n'+''.join(' '.join(f'{v:.10f}' for v in row)+'\n' for row in s.cell.array)
    inp+='ATOMIC_POSITIONS angstrom\n'+''.join(el+' '+' '.join(f'{v:.10f}' for v in xyz)+'\n' for el,xyz in zip(s.get_chemical_symbols(),pos))
    inp+='K_POINTS automatic\n2 2 1 0 0 0\n'
    open(name+'.in','w').write(inp)
    print(name,'nat',len(s),'cell',s.cell.array.tolist())
