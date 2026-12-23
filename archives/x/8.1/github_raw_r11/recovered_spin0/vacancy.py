import numpy as np,os,json,pyscf,time
from pyscf.pbc import gto,dft,scf
from pyscf.pbc.dft import multigrid
spin=int(os.environ['SPIN'])
rows=[]
# Same rounded public idealized hBN vacancy geometry as R09.
for n,mesh in [(2,[61,61,131]),(3,[81,81,131])]:
    t=time.monotonic()
    a=2.5;A=np.array([[n*a,0,0],[-n*a/2,n*a*np.sqrt(3)/2,0],[0,0,15.]])
    sy=[];f=[]
    for i in range(n):
        for j in range(n):
            if (i,j)!=(0,0):sy.append('B');f.append([i/n,j/n,.5])
            sy.append('N');f.append([(i+2/3)/n,(j+1/3)/n,.5])
    f=np.array(f);xyz=f@A
    for i,(s,fr) in enumerate(zip(sy,f)):
        if s!='N':continue
        v=min([(fr-np.array([j,k,.5]))@A for j in [-1,0,1] for k in [-1,0,1]],key=np.linalg.norm)
        if np.linalg.norm(v)<1.5:xyz[i]+=.03*v/np.linalg.norm(v)
    cell=gto.M(atom=list(zip(sy,xyz)),a=A,unit='Angstrom',pseudo='gth-pbe',basis='gth-szv',mesh=mesh,charge=-1,spin=spin,verbose=0)
    mf=dft.KUKS(cell,kpts=cell.make_kpts([1,1,1]));mf.xc='pbe';mf.conv_tol=1e-8;mf.max_cycle=80
    from pyscf.pbc.dft.multigrid import multigrid as mg
    if hasattr(mf,'multigrid_numint'): mf=mf.multigrid_numint()
    elif callable(getattr(mg,'multigrid',None)): mf=mg.multigrid(mf)
    else: mf.with_df=mg.MultiGridFFTDF(cell)
    print('INTEGRATOR '+str(type(mf.with_df)),flush=True)
    mf=scf.addons.smearing_(mf,sigma=.01,method='fermi',fix_spin=True)
    from pyscf.scf import hf
    # Explicit low-level SCF: retain uncorrected periodic-cell energies.
    # Do not invoke 3D cubic Makov-Payne postprocessing for this slab.
    mf.converged,mf.e_tot,mf.mo_energy,mf.mo_coeff,mf.mo_occ=hf.kernel(mf,conv_tol=mf.conv_tol)
    E=float(mf.e_tot);dm=mf.make_rdm1();S=mf.get_ovlp()
    counts=[float(np.einsum('kij,kji->',d,S).real/len(mf.kpts)) for d in dm]
    row=dict(n=n,atoms=len(sy),mesh=mesh,spin=spin,energy_Ha=E,free_Ha=float(mf.e_free),converged=bool(mf.converged),counts=counts,expected=list(cell.nelec),energy_convention='uncorrected periodic cell; no Makov-Payne correction',seconds=time.monotonic()-t)
    rows.append(row);print('ROW '+json.dumps(row),flush=True)
    with open('evidence/vacancy.json','w') as out:json.dump(dict(solver=pyscf.__version__,commit=os.environ['GITHUB_SHA'],rows=rows),out,indent=2)
    assert mf.converged and np.max(abs(np.array(counts)-np.array(cell.nelec)))<1e-5
print('RESULT_JSON '+json.dumps(dict(solver=pyscf.__version__,commit=os.environ['GITHUB_SHA'],rows=rows)),flush=True)
