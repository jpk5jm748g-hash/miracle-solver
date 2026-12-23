"""Fixed-N independent paired holdout. No overwrite of R6 outputs."""
import r6_trajectories as r6
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import time
if __name__=='__main__':
    start=time.time(); seeds=range(7261000,7261128)
    with ProcessPoolExecutor(4,initializer=r6.init,initargs=(True,)) as ex:
        rows=[]
        for row in ex.map(r6.worker,[(s,1) for s in seeds]):
            rows.append(row)
            if len(rows)%16==0:print(len(rows),time.time()-start,flush=True)
    np.savetxt('r7_fresh.csv',np.asarray(rows),delimiter=',',header='seed,T_us,candidates,parallel_S,parallel_T,parallel_survival,parallel_group_error,transverse_S,transverse_T,transverse_survival,transverse_group_error',comments='')
