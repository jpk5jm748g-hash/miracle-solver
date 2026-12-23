"""Finite search for a brighter phase-matched mode. No continuous or experimental certificate."""
import pathlib
P=pathlib.Path(__file__).resolve().parents[1]
exec(compile((P/'code'/'dielectric_r03.py').read_text().split('# Use a fixed elastic p=18 basis')[0],str(P/'code'/'dielectric_r03.py'),'exec'))
def test(m,p,step):
    global ms,mp,q
    ms=m; mp=-(m-1); q=ms-mp
    g=grid(1.5,step); ss=fem(g,ms); pp=fem(g,abs(mp)); beat=ss['freq'][0]-pp['freq'][0]; aa=assembly(p,p+9); vals,U=eigh(aa['K'],aa['M']); f=afac*np.sqrt(vals)
    PE,MBc,MBa,trerr=drive_optical(g,ss,pp,p); L=PE-(MBc+MBa)/2; zp=np.sqrt(hb/(2*2*math.pi*f*rho*volume_factor)); gg=abs(math.sqrt(ss['freq'][0]*pp['freq'][0])/2*1e6*zp*(L@U)); gam=1e12/rho*np.real(np.einsum('ij,ij->j',U.conj(),aa['Kv']@U))/(2*math.pi)
    # A diagonal modal proxy used only for searching; forced response with full viscosity below.
    proxy=gg**2*gam/((f-beat)**2+(gam/2)**2); idx=int(np.argmax(proxy)); w=2*math.pi*beat; rat=w*rho/1e21; fvec=L.conj(); Di=w/1e9*aa['Kv']; H0=aa['K']-w*rat*aa['M']; De=rat*2*math.pi*1e8*aa['M']; Z=H0-1j*(Di+De); x=solve(Z,fvec,check_finite=False); extracted=float((x.conj()@De@x).real); total=float((fvec.conj()@x).imag); internal=float((x.conj()@Di@x).real)
    return dict(m=m,q=q,p=p,step_um=step,beat_Hz=float(beat),carrier_Hz=float(ss['freq'][0]),selected_acoustic_Hz=float(f[idx]),detuning_Hz=float(f[idx]-beat),g0_Hz=float(gg[idx]),gamma_i_modal_Hz=float(gam[idx]),detuning_over_linewidth=float(abs(f[idx]-beat)/gam[idx]),diagonal_proxy_Hz_per_pump=float(proxy[idx]),full_force_100MHz=extracted,full_force_fraction=extracted/total,full_force_ledger_error=abs(total-extracted-internal)/abs(total),trace_relative=trerr)
rows=[]
for m in (16550,16700,16850,17000,17150,17455):
    rr=test(m,14,.15);rows.append(rr);print(rr,flush=True)
    (P/'data'/'r03_phase.json').write_text(json.dumps({'scope':'Discrete mode search; diagonal modal proxy not certified; full second-order fixed-force load comparison at 100 MHz.', 'coarse':rows},indent=2))
# Compare two best full-response candidates on same refined discretizations; include baseline.
ref=[]
for m in sorted(set([17455]+[x['m'] for x in sorted(rows,key=lambda d:-d['full_force_100MHz'])[:2]])):
    for p,step in ((18,.1),(22,.075)):
        rr=test(m,p,step);ref.append(rr);print(rr,flush=True)
        (P/'data'/'r03_phase.json').write_text(json.dumps({'scope':'Discrete mode search; diagonal modal proxy not certified; full second-order fixed-force load comparison at 100 MHz.', 'coarse':rows,'refined':ref},indent=2))
