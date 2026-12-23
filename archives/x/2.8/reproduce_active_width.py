#!/usr/bin/env python3
from pathlib import Path
import subprocess,sys
import fitz
here=Path(__file__).resolve().parent
subprocess.run([sys.executable,'verify_active_width.py'],cwd=here,check=True)
subprocess.run(['latexmk','-pdf','-interaction=nonstopmode','-halt-on-error','-quiet','QPCP_ACTIVE_WIDTH_20261128.tex'],cwd=here,check=True)
files=['QPCP_GTSM_R62_CUMULATIVE_20261124.pdf','QPCP_JOINT_CLOSURE_20261125.pdf','QPCP_EXACT_TRANSFER_20261126.pdf','QPCP_REGISTER_CONSISTENCY_20261127.pdf','QPCP_ACTIVE_WIDTH_20261128.pdf']
out=fitz.open()
for name in files:
    with fitz.open(here/name) as p: out.insert_pdf(p)
out.save(here/'QPCP_R62_PLUS_ACTIVE_WIDTH_CUMULATIVE_20261128.pdf',garbage=4,deflate=True)
print('Cumulative pages:',len(out))
