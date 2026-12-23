#!/usr/bin/env python3
"""Reconstruct public QE reference inputs and PySCF diagnostic from the R005 record.
External specialist computation is intentionally not run by default. Generate inputs,
then use the recorded GitHub workflows or the same solver builds in a verified runner.
"""
import argparse, hashlib, json, math, pathlib, urllib.request
ROOT=pathlib.Path(__file__).resolve().parent
DATA=json.loads((ROOT/'r005_external_results.json').read_text())

def write_case(root,name,element,pp,ibrav,a,nat,positions,ecut,k,occ,rho,ph=None):
    dest=root/name; dest.mkdir(parents=True,exist_ok=True)
    mass={'Na':22.989769,'C':12.011,'Al':26.9815385}[element]
    inp=f"""&control
 calculation='scf', prefix='ref', pseudo_dir='./', outdir='./scratch', tstress=.true.,
/
&system
 ibrav={ibrav}, A={a:.12f}, nat={nat}, ntyp=1, ecutwfc={ecut}, ecutrho={rho}, {occ}
/
&electrons
 conv_thr=1.0d-10, mixing_beta=0.3,
/
ATOMIC_SPECIES
{element} {mass} {pp}
ATOMIC_POSITIONS crystal
{positions}
K_POINTS automatic
{k} {k} {k} 0 0 0
"""
    (dest/'scf.in').write_text(inp)
    if ph: (dest/'ph.in').write_text(ph)
    if element=='C':
        (dest/'q2r.in').write_text("&input fildyn='ref.dyn', flfrc='ref.fc', zasr='crystal' /\n")
        (dest/'matdyn.in').write_text("&input flfrc='ref.fc',asr='crystal',flfrq='ref.freq',q_in_cryst_coord=.true. /\n4\n0 0 0\n0.25 0 0\n0.5 0 0\n0.5 0.5 0.5\n")
    return dest,pp

def generate(root):
    cases=[]
    for phase,V,cut,k,_,_ in DATA['na_qe']['rows']:
        a=(V*(2 if phase=='bcc' else 4))**(1/3)
        cases.append(write_case(root,f'Na_{phase}_{V}_{cut}','Na','Na.pbe-spn-kjpaw_psl.1.0.0.UPF',3 if phase=='bcc' else 2,a,1,'Na 0 0 0',cut,k,"occupations='smearing', smearing='fd', degauss=0.02,",cut*8))
    for scale,a,*_ in DATA['diamond']['rows']:
        cases.append(write_case(root,f'C_{scale}','C','C.pbe-n-kjpaw_psl.1.0.0.UPF',2,a,2,'C 0 0 0\nC 0.25 0.25 0.25',50,4,"occupations='fixed',",400,"Diamond coarse q-mesh\n&inputph\n prefix='ref',outdir='./scratch',tr2_ph=1.0d-12,ldisp=.true.,nq1=2,nq2=2,nq3=2,fildyn='ref.dyn',\n/\n"))
    for scale,a,*_ in DATA['al']['rows']:
        cases.append(write_case(root,f'Al_{scale}','Al','Al.pz-vbc.UPF',2,a,1,'Al 0 0 0',25,8,"occupations='smearing', smearing='gaussian', degauss=0.02,",100,"Al L point\n&inputph\n prefix='ref',outdir='./scratch',tr2_ph=1.0d-12,fildyn='ref.dyn',fildvscf='dv',electron_phonon='simple',el_ph_sigma=0.02,el_ph_nsigma=3,nk1=8,nk2=8,nk3=8,k1=0,k2=0,k3=0,\n/\n0.5 0.5 0.5\n"))
    return cases

def pyscf_diagnostic(phase, regularized=False):
    import numpy as np
    import pyscf
    from pyscf.pbc import gto,dft,scf
    from pyscf import scf as mol_scf
    assert pyscf.__version__=='2.8.0', 'Use recorded PySCF version'
    base=np.array([[-1,1,1],[1,-1,1],[1,1,-1]])/2 if phase=='bcc' else np.array([[0,1,1],[1,0,1],[1,1,0]])/2
    for v in ([12.,20.] if regularized else [38.,20.,12.]):
        a=base*(v/abs(np.linalg.det(base)))**(1/3)
        cell=gto.M(atom='Na 0 0 0',a=a,unit='A',pseudo='gth-pbe',basis='gth-dzvp',mesh=[35]*3,verbose=3)
        kpts=cell.make_kpts([3]*3)
        if regularized:
            mf=dft.KRKS(cell,kpts=kpts);mf.xc='pbe'
            mf=mol_scf.addons.remove_linear_dep_(mf,threshold=1e-6,lindep=1e-7)
            mf=scf.addons.smearing_(mf,sigma=.01,method='fermi');mf.conv_tol=1e-8;mf.max_cycle=100
            e=float(mf.kernel());print(json.dumps(dict(phase=phase,volume_A3=v,energy_Ha=e,free_energy_Ha=float(mf.e_free),converged=bool(mf.converged),retained_dimensions=[len(x) for x in mf.mo_energy],threshold=1e-6)),flush=True)
            assert mf.converged
        else:
            S=cell.pbc_intor('int1e_ovlp',hermi=1,kpts=kpts);ev=np.linalg.eigvalsh(S);ik=int(np.argmin(ev[:,0]));vals,vecs=np.linalg.eigh(S[ik]);keep=vals>1e-10;U=vecs[:,keep]/np.sqrt(vals[keep])
            for mesh in [35,55,75]:
                coords=cell.get_uniform_grids([mesh]*3);ao=cell.pbc_eval_gto('GTOval_sph',coords,kpt=kpts[ik]);Q=ao.conj().T@ao*cell.vol/len(coords)
                defect=np.linalg.norm(U.conj().T@(Q-S[ik])@U,ord=2)
                print(json.dumps(dict(phase=phase,v_A3=v,mesh=mesh,worst_k_index=ik,nao=cell.nao_nr(),min_overlap=float(ev.min()),max_overlap=float(ev.max()),retained_rank=int(keep.sum()),relative_metric_defect=float(defect))),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('qe_inputs_r005'));p.add_argument('--download-pseudos',action='store_true');p.add_argument('--pyscf',choices=['bcc','fcc']);p.add_argument('--regularized',action='store_true');a=p.parse_args()
    if a.pyscf: pyscf_diagnostic(a.pyscf,a.regularized)
    else:
        for dest,pp in generate(a.out):
            if a.download_pseudos:
                payload=urllib.request.urlopen(DATA['pseudopotentials']['base_url']+pp,timeout=60).read()
                assert hashlib.sha256(payload).hexdigest()==DATA['pseudopotentials'][pp],f'Pseudopotential hash mismatch: {pp}'
                (dest/pp).write_bytes(payload)
        print('Generated 12 fixed-cell reference input sets. No solver executed.')
