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
except Exception as ex: print("RAW_ARCHIVE_ERROR",repr(ex))
