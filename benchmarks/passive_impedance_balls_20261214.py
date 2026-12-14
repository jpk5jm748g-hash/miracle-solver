"""Generic synthetic impedance and Lorentz material interval bounds."""
from flint import arb, acb, ctx
from pathlib import Path
import csv, json, sys, hashlib, flint
ctx.prec=160
j=acb(0,1); c=arb(299792458); mu=4*arb.pi()/10**7
ep=1/(mu*c*c); f0=arb(10**8); k0=2*arb.pi()*f0/c
a=arb(".2")/k0; b=arb("2.3")*a; Z0=mu*c*arb("2.3").log()/(2*arb.pi())
U=(k0*arb("1.05")*arb(".01")*arb("1.101")).exp()*(1+arb(".000003").sqrt())
H2=100*(1/a+1/b)*U**2/(2*arb.pi()*Z0)
v=arb(1,arb(".001")); g=arb(".02",arb(".001")); F=arb("1.1",arb(".001"))
tau=arb("3e-14",arb("2e-14"))
def cell(lo,hi,n,i):
    return lo+(hi-lo)*(2*i+1)/(2*n)+arb(0,(hi-lo)/(2*n))
out=Path("certificate");out.mkdir(exist_ok=True)
N=1024; M=32
worst_wall=arb(0); worst_vol=arb(0)
with (out/"cells.csv").open("w") as fp:
    wr=csv.writer(fp);wr.writerow(["frequency_cell","conductivity_cell","wall_weight_ball_ohm","volume_weight_ball_dimensionless"])
    for i in range(N):
        x=cell(arb(".95"),arb("1.05"),N,i); w=2*arb.pi()*f0*x; z=x/100
        D0=1-z*z+j*z/50
        D=1-(z/v)**2+j*z*g/v
        chi0=arb("1.1")/D0; chi=F/D
        # Algebraically correlated difference avoids subtracting two large intervals.
        Ddiff=z*z*(1-1/v**2)+j*z*(g/v-arb(".02"))
        delta=(F-arb("1.1"))/D-arb("1.1")*Ddiff/(D0*D)
        assert abs(chi0)<arb("1.101") and -chi.imag>0
        Wv=k0*x*arb(".01")*U**2*abs(delta)**2/(-chi.imag)
        assert Wv<arb(".00025"),(i,Wv)
        if Wv.upper()>worst_vol: worst_vol=Wv.upper()
        for h in range(M):
            sigma=cell(arb(40000000),arb(60000000),M,h)
            Z=(j*w*mu/(j*w*ep+sigma/(1+j*w*tau))).sqrt()
            assert Z.real>0
            wall=abs(Z)**2/Z.real
            assert wall<arb(".00655"),(i,h,wall)
            if wall.upper()>worst_wall: worst_wall=wall.upper()
            wr.writerow([i,h,wall,Wv])
Wbound=H2*arb(".00655")+arb(".00025")
assert H2<arb("5.05") and Wbound<arb(".034")
summary={"cells":N*M,"frequency_cells":N,"conductivity_cells":M,"precision_bits":ctx.prec,
"python":sys.version,"python_flint":flint.__version__,"H2_ball":str(H2),
"wall_weight_max_upper":str(worst_wall),"volume_weight_max_upper":str(worst_vol),
"combined_weight_bound_ball":str(Wbound),"cells_sha256":hashlib.sha256((out/"cells.csv").read_bytes()).hexdigest()}
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("PASS closed material-frequency boxes",json.dumps(summary))
