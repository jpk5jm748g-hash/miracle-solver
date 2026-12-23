import numpy as np,qutip as q,json,os
# Generic number-conditioned Ramsey interaction, not a physical JC pulse.
a=q.tensor(q.destroy(2),q.qeye(2));s=q.tensor(q.qeye(2),q.destroy(2))
n=a.dag()*a;e=s.dag()*s;H=np.pi*n*e
plus=(q.basis(2,0)+q.basis(2,1)).unit();minus=(q.basis(2,0)-q.basis(2,1)).unit()
flag=q.tensor(q.qeye(2),minus.proj());good=n*flag
rows=[]
for kappa in [0,1e-6,1e-4,1e-2]:
    for gamma in [0,1e-4]:
        for initial in [0,1]:
            cs=[np.sqrt(kappa)*a,np.sqrt(gamma)*s]
            sol=q.mesolve(H,q.tensor(q.basis(2,initial),plus),[0,1],cs,e_ops=[flag,good,n],options={'rtol':1e-11,'atol':1e-12})
            v=[float(x[-1]) for x in sol.expect]
            row=dict(kappa=kappa,gamma=gamma,initial=initial,flag=v[0],joint_flag_number_one=v[1],final_number_one=v[2],ledger_error=abs(v[2]-initial*np.exp(-kappa)))
            rows.append(row);print('ROW '+json.dumps(row),flush=True)
            assert row['ledger_error']<1e-9 and -1e-10<=v[1]<=v[0]+1e-10
out=dict(solver=q.__version__,commit=os.environ['GITHUB_SHA'],rows=rows)
with open('evidence/instrument.json','w') as outfp:json.dump(out,outfp,indent=2)
print('RESULT_JSON '+json.dumps(out),flush=True)
