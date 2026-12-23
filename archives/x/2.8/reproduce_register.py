from pathlib import Path
import fitz
root=Path(__file__).resolve().parent
names=['QPCP_GTSM_R62_CUMULATIVE_20261124.pdf','QPCP_JOINT_CLOSURE_20261125.pdf','QPCP_EXACT_TRANSFER_20261126.pdf','QPCP_REGISTER_CONSISTENCY_20261127.pdf']
out=fitz.open()
for name in names:
    with fitz.open(root/name) as p: out.insert_pdf(p)
assert len(out)==299
out.set_metadata({'title':'Quantum PCP: R62 plus joint, exact-transfer, and register-consistency addenda','author':'Han Jae Jun','subject':'General Quantum PCP NOT CLOSED'})
out.save(root/'QPCP_R62_PLUS_REGISTER_CUMULATIVE_20261127.pdf',garbage=3,deflate=True)
