"""Reassemble the reading PDF from canonical release PDFs (requires PyMuPDF)."""
from pathlib import Path
import fitz
root=Path(__file__).resolve().parent
paths=['R7/Uranium_Four_Geometry_R7.pdf','R8/R8_Closure_Audit.pdf','R9/R9_Evidence_Audit.pdf','R10/R10_Public_Health_Audit.pdf','R11/R11_Physical_Interpretation.pdf']
with fitz.open() as result:
    for name in paths:
        with fitz.open(root/name) as part:
            result.insert_pdf(part)
    assert result.page_count==34
    result.save(root.parent/'URANIUM_R11_CUMULATIVE.pdf',garbage=4,deflate=True)
