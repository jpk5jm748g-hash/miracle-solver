"""Exact R8 moment enclosure and source-robust animal sign audit; MC descriptive.
Run after r8_moments.py 0 and 90 and paired benchmarks. No network needed.
"""
import csv,json,math,collections,sys,platform
from fractions import Fraction as F
import numpy as np,scipy
from pathlib import Path
x,y=[json.load(open(f'r8_moments_{t}.json')) for t in (0,90)]
d=[F(*b)-F(*a) for a,b in zip(x['derivatives'],y['derivatives'])];err=sum(F(*v['fourth_error']) for v in (x,y));assert d[:4]==[0]*4 and d[4]-err>0
M=max(F(*v['Lnorm']) for v in (x,y));T=F(1,10**10);c=d[4]*T**5/math.factorial(5);r=F(12,5)*M**5*T**6/math.factorial(6);assert c>r
frac=lambda x:[x.numerator,x.denominator]
out={'moment':{'difference_exact':[frac(v) for v in d],'d4_quantized':float(d[4]),'d4_target_error_exact':frac(err),'d4_target_error':float(err),'d4_target_interval':[float(d[4]-err),float(d[4]+err)],'d4_target_interval_exact':[frac(d[4]-err),frac(d[4]+err)],'L_bound':float(M),'dyadic_short_time_us':float(T),'dyadic_integrated_contrast_interval':[float(c-r),float(c+r)],'dyadic_integrated_contrast_exact':[frac(c-r),frac(c+r)],'not_infinite_time_sign':True}}
rows=collections.defaultdict(list)
for a in csv.DictReader(open('r6_percent_crosscheck.csv')):rows[a['id']].append((F(a['difference']),F(a['source_percent'])))
sign=lambda x:(x>0)-(x<0)
res={}
for label in ['duration','percent','worst']:
    n=len(rows);ids=[key for key,arr in rows.items() if sum((min(sign(x),sign(y)) if label=='worst' else sign(x if label=='duration' else y)) for x,y in arr)>0];cnt=len(ids)
    p=F(sum(math.comb(n,j) for j in range(cnt,n+1)),2**n);res[label]={'positive_animals':cnt,'n':n,'one_sided_p':float(p),'p_exact':frac(p),'positive_ids':ids}
out['behavior']=res;assert res['worst']['positive_animals']==47
out['behavior_scope']='Exploratory source-robust sign statistic; independent animals and joint sign symmetry within animal under the null; neither source is authenticated as correct by this test.'
b=np.array([2.335472,-3.829226]);a0=np.loadtxt('r7_fresh.csv',delimiter=',',skiprows=1);aj=np.loadtxt('r8_joint_full.csv',delimiter=',',skiprows=1);am=np.loadtxt('r8_maximal.csv',delimiter=',',skiprows=1);assert np.array_equal(a0[:,0],aj[:,0]) and np.array_equal(a0[:,0],am[:,0]);assert np.array_equal(aj[:,11],am[:,11]);stats={}
for key,a in [('R7',a0),('joint',aj),('maximal',am)]:
    delta=a[:,7]-a[:,3];s=aj[:,11].astype(int);flux=(a[:,7]+a[:,8])-(a[:,3]+a[:,4]);m=(a[:,9]-a[:,5])/.7;C=np.array([np.where(s==0,flux+.8*m,-.3*m),np.where(s==1,flux+.3*m,-.8*m)]).T;v=delta-C@b;stats[key]={'n':len(delta),'raw_mean':float(delta.mean()),'raw_sd':float(delta.std(ddof=1)),'control_mean':float(v.mean()),'control_sd':float(v.std(ddof=1)),'control_se':float(v.std(ddof=1)/np.sqrt(len(v))),'max_group_error':float(a[:,[6,10]].max())}
red=np.loadtxt('r8_joint_reduced.csv',delimiter=',',skiprows=1);rd=red[:,7]-red[:,3];stats['joint_reduced']={'n':len(rd),'mean':float(rd.mean()),'sd':float(rd.std(ddof=1)),'se':float(rd.std(ddof=1)/np.sqrt(len(rd)))}
metrics=am[:,12:].sum(0);stats['maximal_jump_diagnostics']={'jump_events':int(metrics[0]),'actual_mismatches':int(metrics[1]),'sum_conditional_minimum':float(metrics[2]),'sum_inverse_cdf_same_states':float(metrics[3]),'local_reduction':float(1-metrics[2]/metrics[3])}
out['mc']=stats;out['environment']={'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'external_solver_executed':False,'full_paired_seeds':'7261000--7261127, reused R7 benchmark, not independent new confirmation','reduced_seeds':'8310000--8311023','arithmetic':'checked int64 sparse Gaussian integer matrices; exact Python integer inner products and fractions; binary64 only input assembly and MC'}
Path('r8_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
