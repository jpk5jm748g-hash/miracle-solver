"""Run from the cumulative package root to regenerate the combined manuscript."""
from pathlib import Path
import fitz
root=Path(__file__).resolve().parent.parent
audit=root/'Proof_Audit'
s=fitz.open(audit/'Proofs.pdf')
old=fitz.open(next((root/'Original_R34'/'Current_A4').glob('Preserved*pdf')))
assert len(s)==8 and len(old)==187
s.insert_pdf(old)
titles=['Results and scope','Projected variational model','Exact interval sums','Existence and uniform gap','Relaxation and uniqueness','Rigidity in three directions','Untruncated R26 cluster','Remaining bulk question']
toc=[[1,'Proof audit and extension',1]]+[[2,t,i+1] for i,t in enumerate(titles)]
toc+=[[1,'R34 technical record (original numbering)',9]]
for n,title in [(3,'Target at ambient pressure'),(35,'Nonlinear all-frequency pairing'),(62,'Local BCS stiffness'),(89,'Pair-density bound'),(117,'R21 projected pairing'),(123,'Projection error'),(128,'Microscopic electron and phonon model'),(139,'Thermal cutoff estimates'),(145,'One-sided Gibbs curvature bound'),(147,'Bulk response target'),(149,'Coherence and dephasing'),(152,'Apparatus and diagrams'),(160,'Material requirements'),(163,'Flux sectors')]:
    toc.append([2,'p. '+str(n)+'   '+title,8+n])
s.set_toc(toc)
s.set_page_labels([{'startpage':0,'prefix':'A','style':'D','firstpagenum':1},{'startpage':8,'prefix':'','style':'D','firstpagenum':1}])
s.set_metadata({'title':'Pairing and phase rigidity at 300 K | R34 proof audit and full technical record','subject':'Theoretical scope and exact bounds | 15 December 2026 KST'})
out=root/'RTSC_R34_Proof_Audit_20261215.pdf'
s.save(out,deflate=True,garbage=3)
s.close()
p=fitz.open(out)
assert len(p)==195
assert all(p[i+8].get_text()==o.get_text() for i,o in enumerate(old))
assert p[154].get_label()=='147' and p[7].get_label()=='A8'
print('Verified original page texts 187/187. Total pages',len(p),'bookmarks',len(p.get_toc()))
