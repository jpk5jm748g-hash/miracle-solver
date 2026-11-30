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
