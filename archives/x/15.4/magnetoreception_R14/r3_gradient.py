"""Point-dipole spatial variation: explicit geometry, not a native receptor."""
from r3_spin import *
R=25e-9;M=480e3;T=310.;m=M*4*np.pi*R**3/3
r=(mu_0/(4*np.pi)*2*m/.005)**(1/3)
axis=np.array([0.,0.,1.]);u=np.array([1.,0.,0.]);s=1.8e-9

def dip(x):
    rr=np.linalg.norm(x);n=x/rr
    return 1e3*mu_0/(4*np.pi)*m/rr**3*(3*np.dot(axis,n)*n-axis)
a,b=dip(r*axis-s/2*u),dip(r*axis+s/2*u)
ra,rb=radical(A),radical(B);rows=[]
for th in range(0,181,30):
    v=.05*direction(th);w=1/(1+np.exp(-2*m*v[2]*1e-3/(kB*T)))
    qp=factor(ra,rb,v+a,b2=v+b);qm=factor(ra,rb,v-a,b2=v-b)
    rows.append([th,qp,qm,w*qp+(1-w)*qm])
arr=np.array(rows);np.savetxt(ROOT/'r3_gradient.csv',arr,delimiter=',',header='theta_deg,y_fixed_plus,y_fixed_minus,y_thermal',comments='')
info={'local_field_FAD_mT':a.tolist(),'local_field_Trp_mT':b.tolist(),'differential_field_mT':float(np.linalg.norm(a-b)), 'sampled_fixed_contrast':float(np.ptp(arr[:,1])),'sampled_thermal_contrast':float(np.ptp(arr[:,3]))}
(ROOT/'r3_gradient_results.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info,indent=2))
