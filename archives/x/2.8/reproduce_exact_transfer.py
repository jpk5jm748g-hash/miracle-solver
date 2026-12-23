from pathlib import Path
import fitz
p=Path(__file__).resolve().parent
out=fitz.open()
for name,count in [('QPCP_GTSM_R62_CUMULATIVE_20261124.pdf',281),('QPCP_JOINT_CLOSURE_20261125.pdf',6),('QPCP_EXACT_TRANSFER_20261126.pdf',5)]:
    with fitz.open(p/name) as src:
        assert len(src)==count, (name,len(src),count)
        out.insert_pdf(src)
out.save(p/'QPCP_R62_PLUS_EXACT_TRANSFER_CUMULATIVE_20261126.pdf', garbage=3, deflate=True)
assert len(out)==292
print('292 pages')
