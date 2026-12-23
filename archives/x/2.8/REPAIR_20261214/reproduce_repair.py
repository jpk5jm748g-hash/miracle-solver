"""Reproduce the new rational checks, note, and cumulative PDF from the archive."""
from pathlib import Path
import sys, subprocess, fitz
p=Path(__file__).resolve().parent; root=p.parent
subprocess.run([sys.executable,'verify_repair.py'],cwd=p,check=True)
for _ in range(2):
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','repair.tex'],cwd=p,check=True,stdout=subprocess.DEVNULL)
files=['QPCP_GTSM_R62_CUMULATIVE_20261124.pdf','QPCP_JOINT_CLOSURE_20261125.pdf','QPCP_EXACT_TRANSFER_20261126.pdf','QPCP_REGISTER_CONSISTENCY_20261127.pdf','QPCP_ACTIVE_WIDTH_20261128.pdf','QPCP_OVERLAP_AUDIT_20261201.pdf','SYNDROME_20261202/local.pdf','COLLECTIVE_20261213/collective_audit.pdf','REPAIR_20261214/repair.pdf']
with fitz.open() as doc:
    for f in files:
        with fitz.open(root/f) as s: doc.insert_pdf(s)
    assert len(doc)==325
    doc.save(root/'QPCP_R62_PLUS_ENCODED_REPAIR_20261214.pdf',garbage=4,deflate=True)
print('Rebuilt 325-page cumulative PDF.')
