"""Re-run new checks, compile new proof, reconstruct cumulative supplied PDFs."""
from pathlib import Path
import subprocess, sys, fitz
p=Path(__file__).resolve().parent
root=p.parent
subprocess.run([sys.executable,'verify_collective.py'],cwd=p,check=True)
for _ in range(2):
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','collective_audit.tex'],cwd=p,check=True,stdout=subprocess.DEVNULL)
base=['QPCP_GTSM_R62_CUMULATIVE_20261124.pdf','QPCP_JOINT_CLOSURE_20261125.pdf','QPCP_EXACT_TRANSFER_20261126.pdf','QPCP_REGISTER_CONSISTENCY_20261127.pdf','QPCP_ACTIVE_WIDTH_20261128.pdf','QPCP_OVERLAP_AUDIT_20261201.pdf','SYNDROME_20261202/local.pdf','COLLECTIVE_20261213/collective_audit.pdf']
with fitz.open() as d:
    for f in base:
        with fitz.open(root/f) as s:d.insert_pdf(s)
    assert len(d)==319
    d.save(root/'QPCP_R62_PLUS_COLLECTIVE_AUDIT_20261213.pdf',garbage=4,deflate=True)
print('Reconstructed 319 pages from preserved PDF components.')
