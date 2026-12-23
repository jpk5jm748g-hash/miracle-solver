import json,csv
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from fractions import Fraction as F
from pathlib import Path
j=json.load(open('verification_r3.json'));rows=list(csv.DictReader(open('local_r3.csv')))
def rnd(v,d,mode):
 f=F(v)
 with localcontext() as c:
  c.prec=100
  return str((Decimal(f.numerator)/Decimal(f.denominator)).quantize(Decimal(10)**(-d),rounding=mode))
lines=[r'\begin{table}[htbp]\centering\small\caption{Exact local-operator certificates, outward-rounded for display. $K$ is the reduced infinite-temperature coefficient.}\label{r3table}\begin{tabular}{rrr}\toprule $\eta$&Lower&Upper\\\midrule']
for r in j['best_local_abel']:
 d=10 if r['eta']=='4' else 9
 lines.append(f"${r['eta']}$ & {rnd(r['lower']['exact'],d,ROUND_FLOOR)} & {rnd(r['upper']['exact'],d,ROUND_CEILING)} "+r'\\')
lines.extend([r'\bottomrule\end{tabular}\end{table}',r'\begin{table}[htbp]\centering\small\caption{Drude upper bounds from exact local residuals, rounded upward.}\begin{tabular}{rrr}\toprule Span&Trial basis dimension&Upper bound\\\midrule'])
for r in rows:
 if r['kind']=='drude':lines.append(f"{r['support']} & {r['basis']} & {rnd(r['exact'],9,ROUND_CEILING)} "+r'\\')
lines.append(r'\bottomrule\end{tabular}\end{table}')
lines.append(r'\begin{figure}[htbp]\centering\includegraphics[width=.78\linewidth]{r3certificates.pdf}\caption{Local residual bounds for the Drude mass, with the previous order-five moment bound and new order-nine moment bound for comparison. A positive finite upper bound does not imply a nonzero mass or its absence.}\end{figure}')
Path('r3tables.tex').write_text('\n'.join(lines)+'\n')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as p
rs=[r for r in rows if r['kind']=='drude'];fig,ax=p.subplots(figsize=(6.6,3.4));ax.plot([int(r['support']) for r in rs],[float(r['value']) for r in rs],'o-',label='Local residual bound');ax.axhline(1.158452709,linestyle='--',label='R2 moment bound');ax.axhline(j['last_drude_moment']['upper'],linestyle=':',label='R3 moment bound');ax.set(xlabel='Maximum local span',ylabel='Drude mass upper bound',ylim=(0,1.75));ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig('r3certificates.pdf');p.close(fig)
