"""Assemble a reading PDF from the canonical component PDFs; PyMuPDF required."""
from pathlib import Path
import fitz
root=Path(__file__).resolve().parent
parts=['R7/Uranium_Four_Geometry_R7.pdf','R8/R8_Closure_Audit.pdf','R9/R9_Evidence_Audit.pdf','R10/R10_Public_Health_Audit.pdf','R11/R11_Physical_Interpretation.pdf','R12/R12_Evidence_and_Preservation.pdf']
with fitz.open() as doc:
    for part in parts:
        with fitz.open(root/part) as source:
            doc.insert_pdf(source)
    assert len(doc)==35
    doc.save(root.parent/'URANIUM_R12_CUMULATIVE.pdf',garbage=4,deflate=True)
