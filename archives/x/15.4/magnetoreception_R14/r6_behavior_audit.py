"""Source-labelled pair corrections and cross-file percentage audit.
Data are numeric transcriptions from author GitHub raw text, accessed 2026-11-28.
Not authenticated byte downloads. No attempt to force agreement with paper.
"""
import json, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import beta
from r4_behavior import signed, BASE
ROOT=Path(__file__).resolve().parent
# Exact labels from percent-change CSV, sorted by cohort and subject in source order.
percent={
'2017':(range(153,169),[471.6650438,-21.55883088,86.75752121,408.9201878,10.38706516,386.4574732,1425.416667,91.11264209,-24.13488441,1660.714286,-30.7032967,1016.755319,953.6842105,555.3376906,198.0670927,92.53322909]),
'2018':(range(169,185),[-11.89979123,-34.18181818,82.24348751,258.4227468,302.354187,-77.08591435,12.79145078,-9.120258273,75.23725168,125.8298755,48.69067103,1324.834823,24.31610942,51.34480252,67.6335175,279.4056669]),
'2019':(range(185,201),[124.7374562,6.662456584,54.33987363,172.5274725,-15.4209284,29.10262766,322.8779305,84.29633181,76.57198014,-35.26292532,181.1953353,86.87392055,84.07142857,108.4140116,-7.168141593,-20.96810676]),
'2020_fall':([201,202,203,204,205,206,207,208,209,211,212,213,214,216],[33.87190967,78.25776312,32.09429236,335.165347,92.69634817,204.7705471,-73.0990346,178.7619962,26.33865815,125.7409568,42.08226221,161.0055866,55.49295775,97.58648431]),
'2020_spr':(range(185,201),[92.75053305,60.12810248,53.0416222,-23.30339321,-39.85720286,-10.10452962,448.6666667,34.44357367,47.10679612,-4.482417038,122.5606317,485.2579853,-20.719336,166.6473654,43.93422277,235.9234234])}
old=pd.read_csv(ROOT/'r4_map_pairs_R5_historical.csv');new=pd.read_csv(ROOT/'r4_map_pairs.csv');merged=old.merge(new,on=['id','cohort'],suffixes=('_old','_new'),validate='one_to_one');changed=merged[(merged.rewarded_old!=merged.rewarded_new)|(merged.unrewarded_old!=merged.unrewarded_new)]
changed.to_csv(ROOT/'r6_transcription_corrections.csv',index=False)
p=pd.DataFrame([(y,f'L{i}',v) for y,(ids,vals) in percent.items() for i,v in zip(ids,vals)],columns=['cohort','id','source_percent']);d=new.merge(p,on=['cohort','id'],validate='one_to_one');d['computed_percent']=100*d.difference/d.unrewarded;d['sign_mismatch']=np.sign(d.source_percent)!=np.sign(d.computed_percent);d['absolute_difference_pp']=abs(d.source_percent-d.computed_percent)
d.to_csv(ROOT/'r6_percent_crosscheck.csv',index=False)
# Source values may have been derived before rounding. Report >1 percentage point separately, not a proof of which file is authoritative.
per={y:dict(n=len(g),sign_mismatches=int(g.sign_mismatch.sum()),over_1pp=int((g.absolute_difference_pp>1).sum()),reported_percent_rank=signed(g.source_percent),computed_percent_rank=signed(g.computed_percent)) for y,g in d.groupby('cohort')}
x=json.loads((ROOT/'r4_behavior.json').read_text());n=x['cluster_equal_weight']['n'];k=x['cluster_equal_weight']['positive'];ci=[float(beta.ppf(.025,k,n-k+1)),float(beta.ppf(.975,k+1,n-k))]
out=dict(source_url=BASE+'Goforthetal_MapAssay_PercentChange_allyears.csv',n_pairs=len(d),corrected_pairs=len(changed),corrected_subject_cohorts=changed[['cohort','id']].to_dict('records'),sign_mismatches=int(d.sign_mismatch.sum()),over_1pp=int((d.absolute_difference_pp>1).sum()),per_cohort=per,corrected_learning=x['cluster_equal_weight'],corrected_binomial_CI=ci,original_byte_download=False)
(ROOT/'r6_behavior_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
