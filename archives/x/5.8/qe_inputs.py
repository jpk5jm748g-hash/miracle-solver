"""Generate (do not execute) QE inputs for bcc/fcc sodium volume scans.
Usage: python qe_inputs.py /path/to/validated_Na.UPF output_dir
External execution only in Deepnote, after a verified UPF and pw.x are available.
No transferability, converged DFT, or pressure calibration is claimed.
"""
import argparse, hashlib, json, pathlib, math, shutil

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('upf',type=pathlib.Path); p.add_argument('out',type=pathlib.Path)
    p.add_argument('--ecut',type=float,default=80); p.add_argument('--rho-cut-ratio',type=float,default=8)
    p.add_argument('--k',type=int,default=12); p.add_argument('--degauss',type=float,default=.01)
    a=p.parse_args(); assert a.upf.is_file() and a.ecut>0 and a.k>0 and a.degauss>0 and a.rho_cut_ratio>0
    a.out.mkdir(parents=True,exist_ok=True); u=a.out/a.upf.name
    if a.upf.resolve()!=u.resolve(): shutil.copyfile(a.upf,u)
    sha=hashlib.sha256(u.read_bytes()).hexdigest(); manifest=[]
    for phase,vectors,multiplicity in [('bcc', [(-1,1,1),(1,-1,1),(1,1,-1)],2),('fcc',[(0,1,1),(1,0,1),(1,1,0)],4)]:
        for V in [8,10,12,15,18,22,26,32,40]:
            L=(multiplicity*V)**(1/3); vec='\n'.join(' '.join(f'{L*x/2:.12f}' for x in v) for v in vectors)
            # Both primitive-cell determinants are positive; V is A^3/atom.
            tag=f'{phase}_{V:02d}'; k=a.k
            inp=f"""&control
 calculation='scf', prefix='{tag}', pseudo_dir='./', outdir='./scratch_{tag}', tstress=.true., tprnfor=.true.
/
&system
 ibrav=0, nat=1, ntyp=1, ecutwfc={a.ecut}, ecutrho={a.ecut*a.rho_cut_ratio}, occupations='smearing', smearing='mv', degauss={a.degauss}
/
&electrons
 conv_thr=1.0d-10, electron_maxstep=300, mixing_beta=0.3
/
ATOMIC_SPECIES
Na 22.98976928 {u.name}
CELL_PARAMETERS angstrom
{vec}
ATOMIC_POSITIONS crystal
Na 0.0 0.0 0.0
K_POINTS automatic
{k} {k} {k} 0 0 0
"""
            path=a.out/(tag+'.in');path.write_text(inp)
            manifest.append(dict(phase=phase,volume_A3=V,input=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    (a.out/'input_manifest.json').write_text(json.dumps(dict(pseudopotential=u.name,sha256=sha,ecut_Ry=a.ecut,ecutrho_Ry=a.ecut*a.rho_cut_ratio,k_mesh=a.k,degauss_Ry=a.degauss,status='UNEXECUTED; not validated',cases=manifest),indent=2))
if __name__=='__main__': main()
