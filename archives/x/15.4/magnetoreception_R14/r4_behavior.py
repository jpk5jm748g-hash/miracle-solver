"""Independent descriptive reanalysis of public numerical observations.
Source: Goforth et al. Nature 638, 1015-1022 (2025), doi:10.1038/s41586-024-08554-y.
Numeric observations transcribed from raw GitHub text by field labels; six R4 pairs corrected in R6. See r6_behavior_audit.py.
The map data have repeat IDs 185-200 in 2019/2020_spr.
The compass file has no subject IDs; exchangeability test is conditional on independent assignment.
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata,binomtest
import json
ROOT=Path(__file__).resolve().parent
BASE='https://raw.githubusercontent.com/kaylago/Goforthetal_LearnedMagneticMapCuesandTwoMechanismsofMagnetoreceptioninTurtles/main/'
# ID order and pair order: rewarded then unrewarded. Original observations rounded by authors.
map_data={
'2017':(range(153,169),[(58.71,10.27),(35.28,9.01),(72.63,38.89),(151.76,29.82),(22.53,20.41),(58.91,12.11),(41.24,2.4),(55.48,16.67),(52.49,16.11),(24.65,1.4),(63.06,91),(41.99,3.76),(20.02,.13),(64.61,6.21),(186.59,66.25),(49.25,25.58)]),
'2018':(range(169,185),[(51.79,.4),(17.85,4.9),(34.28,18.81),(56.91,6.91),(493.93,9.86),(42.54,26.38),(34.83,30.03),(22.52,26.66),(138.49,11.06),(127.03,48.2),(18.17,12.22),(366.61,12.01),(16.36,7.91),(44.71,7.41),(72.82,43.44),(54.9,12.06)]),
'2019':(range(185,201),[(39.01,1.51),(33.78,22.83),(46.41,30.07),(26.65,10.92),(10.75,14.19),(18.49,8.27),(45.33,6.12),(61.13,16.83),(77.91,31.12),(14.56,11.12),(71.97,6.64),(23.68,8.63),(19.82,11.52),(118.4,50.35),(36.11,33.9),(36.15,44.21)]),
'2020_spr':(range(185,201),[(27.12,14.07),(20,6),(28.68,18.74),(15.37,16.71),(35.99,22.11),(44.27,59.49),(35.04,6),(68.62,51.04),(34.9,19.36),(77.14,63.04),(39.46,17.73),(47.64,8.14),(25.79,31.14),(92.1,33.71),(46.39,31.33),(29.83,8.88)]),
'2020_fall':([201,202,203,204,205,206,207,208,209,211,212,213,214,216],[(137.54,102.74),(326.31,181.95),(266.5,164.62),(93.43,21.47),(29.17,19.99),(168.53,38.57),(24.8,92.19),(338.42,104.2),(98.86,78.25),(96.96,42.85),(55.27,38.9),(116.8,44.75),(28.26,17.75),(49.12,24.86)])}
rfmap=[(36.21,39.8),(33.78,36.89),(156.8,50.01),(28.74,18.25),(15.4,16.75),(51.52,19.03),(15,27.75),(43.85,53.35),(54.85,90.01),(59.5,25.62),(44.91,12.64),(45.4,27.2),(25.75,23.89),(45.35,46.53),(31.75,131.28),(15.87,47.06)]
no=[9.21,281.37,251.9,274.96,275.52,299.67,110.68,259.4,250.31,323.76,344.83,4.41,138.76,274.53,283.96,58.62,229.72,260.11,348.08,19.11,292.54,318.97,250.92,206.32,265.26,345.52]
yes=[125.8,321.11,315.97,84.4,175.84,58.79,63.57,102.62,197.79,30.05,54.16,191.15,9.99,17.93,185.89,47.26,62.22,203.43,332.98,37.7,258.73,9.31,220,265.02]
# exact conditional sign randomization on twice ranks; removes zeros, supports ties.
def signed(d):
    d=np.round(np.asarray(d),8);d=d[d!=0];r=np.rint(2*rankdata(abs(d))).astype(int);obs=int(r[d>0].sum());T=int(r.sum());dist=[0]*(T+1);dist[0]=1
    for q in r:
        for j in range(T,int(q)-1,-1):dist[j]+=dist[j-int(q)]
    p=sum(v for j,v in enumerate(dist) if abs(2*j-T)>=abs(2*obs-T))/2**len(d)
    return dict(n=len(d),Wplus=obs/2,p_two_sided=p,median_difference=float(np.median(d)),mean_difference=float(np.mean(d)),positive=int((d>0).sum()))
def circ(a):
    z=np.exp(1j*np.deg2rad(a));m=z.mean();n=len(a);r=abs(m);Z=n*r*r
    # standard large-n Rayleigh approximation with finite-n correction
    p=np.exp(-Z)*(1+(2*Z-Z*Z)/(4*n)-(24*Z-132*Z**2+76*Z**3-9*Z**4)/(288*n*n))
    return dict(n=n,resultant=float(r),mean_deg=float(np.rad2deg(np.angle(m))%360),Rayleigh_Z=float(Z),Rayleigh_p_approx=float(p))
def main():
    rows=[(str(y),f'L{i}',a,b) for y,(ids,pairs) in map_data.items() for i,(a,b) in zip(ids,pairs)]
    df=pd.DataFrame(rows,columns=['cohort','id','rewarded','unrewarded']);df['difference']=np.round(df.rewarded-df.unrewarded,2)
    assert len(df)==78 and df.id.nunique()==62
    df.to_csv(ROOT/'r4_map_pairs.csv',index=False)
    rf=pd.DataFrame(rfmap,columns=['with_RF','without_RF']);rf.insert(0,'id',[f'L{i}' for i in range(185,201)]);rf.to_csv(ROOT/'r4_RF_map_pairs.csv',index=False)
    pd.DataFrame([('without_RF',a) for a in no]+[('with_RF',a) for a in yes],columns=['group','angle_deg']).to_csv(ROOT/'r4_RF_compass_angles.csv',index=False)
    res={'source_urls':[BASE+x for x in ('Goforthetal_MapAssay_2017-2020.csv','Goforthetal_RF_MapAssay_Fall2019.csv','Goforthetal_RF_CompassandMapAssay_Summer2022.csv')], 'cohort':{y:signed(x.difference) for y,x in df.groupby('cohort')},'pooled_naive':signed(df.difference),'cluster_equal_weight':signed(df.groupby('id').difference.mean()),'RF_map':signed(rf.with_RF-rf.without_RF),'compass_without_RF':circ(no),'compass_with_RF':circ(yes)}
    # independent-groups label permutation: Euclidean distance between two sample mean phasors.
    z=np.exp(1j*np.deg2rad(no+yes));n=len(no);m=len(yes);obs=abs(z[:n].mean()-z[n:].mean());total=z.sum();rng=np.random.default_rng(20261126);M=200000;hit=0
    for _ in range(M//1000):
        idx=np.argpartition(rng.random((1000,len(z))),n-1,axis=1)[:,:n];s=z[idx].sum(axis=1);hit+=int(np.sum(abs(s/n-(total-s)/m)>=obs-1e-14))
    ci=binomtest(hit,M).proportion_ci(.95,method='exact');res['compass_permutation']={'distance':float(obs),'draws':M,'exceedances':hit,'plus_one_p':(hit+1)/(M+1),'mc_95_interval':[ci.low,ci.high]}
    # one-group Rayleigh Monte Carlo under iid uniform directions, separate conditional test.
    for key in ('compass_without_RF','compass_with_RF'):
        a=res[key];hit=0;rr=np.random.default_rng(20261126+a['n']);M=200000
        for _ in range(M//1000):hit+=int(np.sum(abs(np.exp(2j*np.pi*rr.random((1000,a['n']))).mean(axis=1))>=a['resultant']))
        a['uniform_MC_p']=(hit+1)/(M+1)
    (ROOT/'r4_behavior.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
if __name__=='__main__':main()
