from pathlib import Path
import csv, qrcode
root=Path(__file__).resolve().parent.parent
with open(root/'docs'/'GENUINE_COMPONENT_PHOTO_LINKS.csv') as f:
 rows=list(csv.DictReader(f))
for j,row in enumerate(rows,1):
 im=qrcode.make(row['official_manufacturer_page_with_actual_photograph'],border=2)
 im.save(root/'figures'/f'r29_manufacturer_product_{j}_QR.png')
