"""Public, standard molecular FCI benchmark and public dataset metadata probe."""
import json, urllib.request, sys, numpy as np, pyscf
from pyscf import gto, scf, fci, ao2mo
print("ENV", sys.version, "pyscf",pyscf.__version__,"numpy",np.__version__)
for basis in ["sto-3g","6-31g","cc-pvdz"]:
    mol=gto.M(atom="H 0 0 -0.7; H 0 0 0.7",unit="Bohr",basis=basis,verbose=0)
    mf=scf.RHF(mol).run(conv_tol=1e-12)
    solver=fci.FCI(mf)
    e,ci=solver.kernel()
    assert mf.converged and solver.converged
    print("FCI",json.dumps({"basis":basis,"R_bohr":1.4,"RHF_Eh":mf.e_tot,"FCI_Eh":e,"Enuc_Eh":mol.energy_nuc(),"nao":mol.nao_nr()}))
    if basis=="sto-3g":
        print("AO",json.dumps({"S":mol.intor("int1e_ovlp").tolist(),"h":mf.get_hcore().tolist(),"eri":mol.intor("int2e").tolist(),"z":mol.intor("int1e_r",comp=3)[2].tolist()}))
try:
    req=urllib.request.Request("https://api.figshare.com/v2/articles/33183731",headers={"User-Agent":"Public academic metadata benchmark"})
    with urllib.request.urlopen(req,timeout=20) as r: a=json.load(r)
    print("PUBLIC_METADATA",json.dumps({"doi":a.get("doi"),"title":a.get("title"),"files":[{k:f.get(k) for k in ["id","name","size","downloadUrl","computed_md5"]} for f in a.get("files",[])]}))
except Exception as ex:
    print("PUBLIC_METADATA_ERROR",repr(ex))

# Public archive integrity and schema only; no unpublished data.
import hashlib, tempfile, pathlib, shutil, subprocess, csv, re
try:
    with tempfile.TemporaryDirectory() as tmp:
        root=pathlib.Path(tmp)
        with urllib.request.urlopen("https://api.figshare.com/v2/file/download/67884720",timeout=30) as r:
            data=r.read(2_000_000)
        md5=hashlib.md5(data).hexdigest()
        print("RAW_MD5",md5,"size",len(data))
        assert md5=="f93a35a88b592035382f00338251b92f"
        p=root/"data.rar"; p.write_bytes(data)
        tool=shutil.which("7z") or shutil.which("7zz")
        if tool is None: raise RuntimeError("7z unavailable")
        out=root/"out";out.mkdir()
        subprocess.run([tool,"x","-y","-o"+str(out),str(p)],check=True,capture_output=True)
        for f in sorted(out.rglob("*")):
            if not f.is_file(): continue
            info={"path":str(f.relative_to(out)),"bytes":f.stat().st_size}
            if f.suffix.lower() in [".txt",".csv",".dat",".tsv"]:
                s=f.read_text(errors="replace")
                lines=[line for line in s.splitlines() if line.strip()]
                info.update(lines=len(lines),first_lines=lines[:3],last_line=lines[-1] if lines else "")
            elif f.suffix.lower()==".xlsx":
                import zipfile,xml.etree.ElementTree as ET
                with zipfile.ZipFile(f) as zz:
                    info["sheets"]=[{"path":n,"xml_head":zz.read(n).decode(errors="replace")[:1400]} for n in zz.namelist() if re.fullmatch(r"xl/worksheets/sheet[0-9]+.xml",n)]
                    if "xl/sharedStrings.xml" in zz.namelist():info["strings_head"]=zz.read("xl/sharedStrings.xml").decode(errors="replace")[:1000]
            print("RAW_SCHEMA",json.dumps(info,ensure_ascii=False))

        def numeric_rows(p):
            ans=[]
            for line in p.read_text(errors="replace").splitlines():
                a=[]
                for x in line.split("\t"):
                    try:a.append(float(x.strip()))
                    except ValueError:a.append(float("nan"))
                if len(a)>=2 and np.isfinite(a[0]):ans.append(a)
            return ans
        def curve(rows,tcol,rcol):
            z=np.array([(r[tcol],r[rcol]) for r in rows if len(r)>max(tcol,rcol) and np.isfinite(r[tcol]) and np.isfinite(r[rcol])])
            return z[np.argsort(z[:,0])]
        def crossing(z,y):
            out=[]
            for (t1,r1),(t2,r2) in zip(z,z[1:]):
                if r1<y<=r2 and t2>t1:
                    out.append([float(t1+(y-r1)*(t2-t1)/(r2-r1)),float(t1),float(t2)])
            return out
        for p in sorted(out.rglob("*R-T.dat")):
            rows=numeric_rows(p); separate=max(map(len,rows))>=4
            z1=curve(rows,0,1);z2=curve(rows,2 if separate else 0,3 if separate else 2)
            result={"file":p.name,"n":[len(z1),len(z2)],"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"crossings":{}}
            for y in [.1,.5,.9]:
                c1,c2=crossing(z1,y),crossing(z2,y)
                entry={"off":c1,"on":c2}
                if len(c1)==len(c2)==1:
                    entry["delta_K"]=c2[0][0]-c1[0][0]
                    entry["sampling_bracket_K"]=[c2[0][1]-c1[0][2],c2[0][2]-c1[0][1]]
                result["crossings"][str(y)]=entry
            print("RT_ANALYSIS",json.dumps(result))
        for p in out.rglob("*deltaT-fcav.dat"):
            rows=[r for r in numeric_rows(p) if len(r)>=5 and all(np.isfinite(r[:5]))]
            print("FREQ_ANALYSIS",json.dumps({"rows":len(rows),"frequency_THz":[r[0] for r in rows],"delta_K":[r[2]-r[1] for r in rows],"delta_column_max_abs_error":max(abs(r[2]-r[1]-r[3]) for r in rows),"percent_column_max_abs_error":max(abs(100*(r[2]-r[1])/r[1]-r[4]) for r in rows)}))
        for p in out.rglob("*Ic-T.dat"):
            if "enhancement" in p.name:continue
            rows=[r for r in numeric_rows(p) if len(r)>=3 and all(np.isfinite(r[:3])) and r[1]>0]
            print("IC_ANALYSIS",json.dumps({"rows":len(rows),"max_relative_enhancement":max((r[2]-r[1])/r[1] for r in rows),"last_T_K":rows[-1][0],"last_relative_enhancement":(rows[-1][2]-rows[-1][1])/rows[-1][1]}))
except Exception as ex: print("RAW_ARCHIVE_ERROR",repr(ex))

# Standard bulk silicon primitive-cell electronic structure reference.
# Not a cavity or superconductivity calculation; report sampled KS gaps only.
try:
    from pyscf.pbc import gto as pgto, dft
    for mesh,kmesh in [(24,[1,1,1]),(32,[1,1,1]),(24,[2,2,2])]:
        a=5.431
        cell=pgto.Cell()
        cell.a=np.array([[0,a/2,a/2],[a/2,0,a/2],[a/2,a/2,0]])
        cell.atom=[("Si",(0,0,0)),("Si",(a/4,a/4,a/4))]
        cell.unit="Angstrom";cell.basis="gth-szv";cell.pseudo="gth-pade"
        cell.mesh=[mesh]*3;cell.verbose=0;cell.build()
        kpts=cell.make_kpts(kmesh)
        mf=dft.KRKS(cell,kpts=kpts);mf.xc="lda,vwn";mf.conv_tol=1e-8;mf.max_cycle=50
        E=mf.kernel()
        occ=np.array(mf.mo_occ);bands=np.array(mf.mo_energy)
        v=bands[occ>0.5].max(); cb=bands[occ<0.5].min()
        print("SI_KS",json.dumps({"mesh":mesh,"kmesh":kmesh,"a_A":a,"basis":"gth-szv","pseudo":"gth-pade","xc":"lda,vwn","converged":bool(mf.converged),"energy_Eh_per_primitive_cell":float(E),"sampled_KS_gap_eV":float((cb-v)*27.211386245988),"gamma_direct_gap_eV":float((bands[0][occ[0]<.5].min()-bands[0][occ[0]>.5].max())*27.211386245988)}))
except Exception as ex: print("SI_BENCHMARK_ERROR",repr(ex))
