"""R11 exact fabrication margin and pulse scheduling, based on the R10 stack.
The layout variant is a review mask; optical characteristics must be recomputed.
All thermal bounds require the declared conduction domain and source bounds.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv,json,struct
from r10_fabrication import gds
ROOT=Path(__file__).resolve().parents[1];F=ROOT/'fabrication';D=ROOT/'data'
q=lambda x:Q(str(x))
UM=q(1e-6);J=q(5e7);crowd=q(1.25)
# Simultaneous independent planar overlay and edge-position error budgets (engineering allocations).
overlay=q(.5); edge=q(.1); sep=overlay+2*edge; inset=q(1); mid_open=q(2); axial=q(1); mid_axial=q(5)
rows=list(csv.DictReader((F/'mask_rectangles.csv').open())); cells={}; geo=[]
for r in rows:
    cell=r['cell'];layer=int(r['layer']);x0,y0,x1,y1=[q(r[k]) for k in ['x0_um','y0_um','x1_um','y1_um']]
    w,l=map(q,cell.split('_')[1].split('x'));mid=cell.startswith('MIDIR');
    if layer==2: x0,x1=-w/2+inset,w/2-inset;y0,y1=-l/2+axial,l/2-axial
    if layer==6: x0,x1=-w/2+mid_open,w/2-mid_open
    if mid and layer==3:x0=w/2-q(2.5) # purposeful top-metal overlap on qualified dielectric
    assert x1>x0 and y1>y0
    cells.setdefault('R11_'+cell,[]).append((layer,*map(float,(x0,y0,x1,y1))))
for name,rr in cells.items():
    w,l=map(q,name.split('_')[-1].split('x'));mid='MIDIR' in name
    # worst case contact polygon stays inside ridge; metal covers the mid-IR aperture.
    area=((w-2*(mid_open if mid else inset)-2*edge)*(l-2*(mid_axial if mid else axial)-2*edge))
    assert area>0 and inset-sep>0 and mid_open-inset-sep>0
    geo.append(dict(cell=name,width_um=float(w),length_um=float(l),min_edge_clearance_um=float(inset-sep),min_midIR_metal_aperture_overlap_um=float(mid_open-inset-sep) if mid else None,min_contact_area_um2=float(area),min_contact_area_exact=str(area),current_guard_A=float(J*area*UM**2/crowd),current_guard_exact=str(J*area*UM**2/crowd)))
# Use same binary writer; update date/library header only (same DBU, six new cell names).
b=bytearray(gds(cells).replace(b'QCL_R10_REVIEW',b'QCL_R11_REVIEW')); pos=0
while pos<len(b):
    size,typ,dt=struct.unpack('>HBB',b[pos:pos+4])
    if typ in (1,5): b[pos+4:pos+size]=struct.pack('>12h',*([2026,12,12,0,0,0]*2))
    pos+=size
(F/'QCL_R11_review.gds').write_bytes(b)
with (F/'r11_mask_rectangles.csv').open('w',newline='') as f:
    cw=csv.writer(f);cw.writerow(['cell','layer','x0_um','y0_um','x1_um','y1_um']);cw.writerows((name,*r) for name,rs in cells.items() for r in rs)
# Weight phi=1 in active, (H-y)/(H+ks*rb) in receiving slab.
# Exact stationary supersolution maximum U, improved over R10 full-domain rate comparison.
thermal=[]
for tag,t0,ka,ks,Ca,Cs,rb,V,Ts,Tlim in [('THz',7.12467,3,20,400000,400000,5e-8,20,77,150),('midIR',3.588,20,30,1200000,1200000,5e-8,35,275,400)]:
    t=q(t0)*UM;H=150*UM;ka,ks,Ca,Cs,rb,V=map(q,(ka,ks,Ca,Cs,rb,V));Delta=q(Tlim-Ts);P=q(.001);tau=q(1e-7)
    for d in [q(0),q(.10),q(.20)]:
        # robust enclosure on independent relative material-property boxes; fixed dimensions/bias.
        # mixed corners deliberately overbound the positive terms, not a claim of exact worst property combination.
        kl,sl,cal,csh,rl,rh=ka*(1-d),ks*(1-d),Ca*(1-d),Cs*(1+d),rb*(1-d),rb*(1+d)
        M=J*V/(t*cal)
        U=J*V*(t/(2*kl)+rh+H/sl+csh/cal*H**3/(3*t*sl*(H+sl*rl)))
        peak=q(Ts)+M*tau+U*tau/P;limit=Delta/(M+U/P)
        dmax=max(q(0),min(q(1),(Delta-M*tau)/U)); pmin=tau/dmax if dmax>0 else None
        thermal.append(dict(tag=tag,relative_material_box=float(d),M_K_s=float(M),U_K=float(U),U_exact=str(U),peak_K=float(peak),peak_exact=str(peak),tau_max_ns=float(limit/q(1e-9)),tau_max_exact_s=str(limit),max_duty_percent=float(100*dmax),max_duty_exact=str(dmax),min_period_us=float(pmin/q(1e-6)) if pmin else None,max_repetition_Hz=float(1/pmin) if pmin else 0,feasible_100ns_1ms=peak<=Tlim))
    # compare nominal R10 exact formula from the same inputs
    rr=next(r for r in thermal if r['tag']==tag and r['relative_material_box']==0)
    old=q(Ts)+J*V/(t*Ca)*tau+J*V*(t/(2*ka)+rb+H/ks+Cs/Ca*H**2/(2*t*ks))*tau/P
    assert Q(rr['peak_exact'])<old
out=dict(geometry=geo,thermal=thermal,budgets=dict(overlay_um=.5,edge_um=.1,metal_inset_um=1,midIR_aperture_side_um=2,axial_inset_um=1,crowding_factor=1.25),scope='planar mask/declared linear thermal comparison only; no foundry signoff or optical prediction')
(D/'r11_design.json').write_text(json.dumps(out,indent=2));
for x in geo:print(x['cell'],x['min_contact_area_um2'],x['current_guard_A'])
for x in thermal:print(x['tag'],x['relative_material_box'],x['peak_K'],x['tau_max_ns'],x['max_repetition_Hz'],x['max_duty_percent'])
# exact lot-level reliability gate, independent representative lots; not device iid claim.
alpha=q(.05);p=q(.99);n=0
while 6*p**n>alpha:n+=1
assert n==477 and 6*p**(n-1)>alpha
print('independent lot gate',n)
