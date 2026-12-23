#!/usr/bin/env python3
"""Exact rational certificates for R10, plus independent audit of raw Meep artifacts.
No external solver is invoked by this script. Decimal displays are directed.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
import hashlib,json,zipfile
P=Path(__file__).resolve().parent

def out(q,up=False,places=24):
    with localcontext() as c:
        c.prec=100
        c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return str((Decimal(q.numerator)/Decimal(q.denominator)).quantize(Decimal(1).scaleb(-places),rounding=c.rounding))

# Normalized time T=1, K*T=100, lambda/K=10^-6. Use pi^2<10.
T=F(1); K=F(100); lam=F(1,10000); X=K*T; z=lam*T
Dtail=F(80,3)/X**3
p=(1-z)/(1+Dtail)  # exact matched capture and matched release, not merely overlap
assert 0<p<1 and p/(1-z)*(1+Dtail)==1
# y(t)=exp[-integral_t^T(kappa+lambda)], y(0) lower bound
ystart=(1-z)*Dtail/(1+Dtail)
assert ystart>0
# beta^2 V_max^2=K, drive v(0)=v(T)=0, bound W/(R C^2 Vmax^2)
# pi <22/7. Time T is normalized; result scales as inverse physical time.
w_coeff=p/(K*ystart)*(F(22,7)/T+(K+lam)/2)**2
# two windows per encounter, one single-photon rail occupied; loss flag counted unconditionally
sorterr=1-p**6
# Read inherited exact upward decimal bound, do not replace with rounded display.
r9=F(json.loads((P/'verification_r9.json').read_text())['finite_pulse']['three_encounter_error_upper'])
combined=r9+sorterr
assert combined<F(1,100)
remaining=F(1,100)-combined
# Norm-error calibration allocation for six windows: each half-diamond <=2*d.
# 0.1% allocation implies per-window amplitude-kernel tolerance 1/12000.
d=F(1,12000); assert 6*2*d==F(1,1000)
residual_budget=remaining-12*d
assert residual_budget>0
# For loss only on an encoded single-photon memory, total additional exposure <=6T.
# 1-exp(-6 gamma T) <=6 gamma T. Allocate 0.2% to additional storage losses.
gammaT=F(1,3000); assert 6*gammaT==F(1,500)
# Explicit maximum allowed Q relationship using previous dimensional screen a/(2pi)=100 MHz.
c=299792458; wl=F(91,100000000)
f=F(c)/wl
Q=f/F(10000) # sorter lambda/(2pi)=10 kHz
assert 10**10 < Q < 10**11
# Independent digest and CSV/JSON audit for actual downloaded artifacts.
refs={
'49061182567':('16654057797','94dd48d38d0e82dd267c37da1ed13bc95b99a66ae2a7a2698561ac7334a94e5b','failure'),
'49197719795':('16711122589','2b8dce8fc5ccaa290107e32b138479e88821136af69dd20fd4b476357a8453fd','failure'),
'49197898576':('16710528369','6e6b45688b944febed891c3fd949b16b3b60a6baf349547b25b64f71ebb8ffb4','success')}
raw=[]
for run,(artifact,h,state) in refs.items():
    base=P/'github_meep'/('run_'+run)
    az=base/'original_artifact.zip'
    assert hashlib.sha256(az.read_bytes()).hexdigest()==h
    with zipfile.ZipFile(az) as zf:
        assert zf.testzip() is None
        for name in zf.namelist():
            assert (base/name).read_bytes()==zf.read(name)
    row=dict(run_id=run,artifact_id=artifact,sha256=h,status=state,original_files_verified=True)
    if (base/'SHA256SUMS').exists():
        for line in (base/'SHA256SUMS').read_text().splitlines():
            digest,name=line.split(maxsplit=1)
            assert hashlib.sha256((base/name).read_bytes()).hexdigest()==digest
    if (base/'results.json').exists():
        data=json.loads((base/'results.json').read_text(),parse_float=F)
        last=data['rows'][-1]
        row.update(resolution=last['resolution'],transmission=str(out(last['T'])),abs_error_reported=out(last['abs_error'],True),balance_residual_upper=out(abs(last['balance']-1),True))
        assert (abs(last['balance']-1)<F(3,100) and last['abs_error']<F(3,100))==(state=='success')
    raw.append(row)
result={'scope':'R10 exact reduced-model inequalities and byte-level external artifact audit; no interval FDTD or fabricated chip claim',
'normalized_sorter':{'K_T':str(X),'lambda_over_K':str(lam/K),'lambda_T':str(z),'matched_capture_probability_exact_fraction':str(p),'p_lower_display':out(p),'release_probability_lower_display':out(p),'six_window_sorter_error_upper':out(sorterr,True),'three_encounter_r9_plus_sorter_error_upper':out(combined,True),'remaining_below_0p01':out(remaining),'y0_lower':out(ystart),'single_window_RC_work_bound_coefficient_per_normalized_time':out(w_coeff,True),'per_window_kernel_norm_calibration_target':str(d),'six_window_calibration_error_budget':str(12*d),'additional_single_photon_storage_gammaT_target':str(gammaT),'additional_storage_error_budget':'1/500','remaining_after_calibration_and_storage_allocations':out(residual_budget-F(1,500)),'sorter_intrinsic_Q_dimensional_screen':out(Q,places=3)},'external_artifacts':raw}
print(json.dumps(result,indent=2))
