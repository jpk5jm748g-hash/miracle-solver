"""Reproduce the new article and append it to the unchanged supplied PDF inputs."""
from pathlib import Path
import subprocess,sys,fitz
p=Path(__file__).resolve().parent
stem='QPCP_OVERLAP_AUDIT_20261201'
subprocess.run([sys.executable,'verify_overlap.py'],cwd=p,check=True)
for _ in range(2):subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',stem+'.tex'],cwd=p,check=True,stdout=subprocess.DEVNULL)
base=['QPCP_GTSM_R62_CUMULATIVE_20261124.pdf','QPCP_JOINT_CLOSURE_20261125.pdf','QPCP_EXACT_TRANSFER_20261126.pdf','QPCP_REGISTER_CONSISTENCY_20261127.pdf','QPCP_ACTIVE_WIDTH_20261128.pdf',stem+'.pdf']
with fitz.open() as d:
    for f in base:
        with fitz.open(p/f) as s:d.insert_pdf(s)
    d.save(p/'QPCP_R62_PLUS_OVERLAP_CUMULATIVE_20261201.pdf',garbage=4,deflate=True)
