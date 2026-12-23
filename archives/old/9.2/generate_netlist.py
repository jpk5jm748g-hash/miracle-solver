import csv
from verify_qec import ST
from refine_gate import waveform,dt
edges=[]
for k,s in enumerate(ST):
 cats=[f'C{k+1}_{j+1}' for j in range(4)];v=f'V{k+1}'
 edges.extend((cats[0],c,'cat preparation') for c in cats[1:]);edges.extend((c,v,'cat verification') for c in cats);edges.extend((c,f'D{i+1}','controlled '+p) for c,(i,p) in zip(cats,[(i,p) for i,p in enumerate(s) if p!='I']))
with open('coupler_graph.csv','w') as f:w=csv.writer(f);w.writerow(['site_1','site_2','purpose']);w.writerows(edges)
assert len(edges)==44
parts,final=waveform(.05501,41)
with open('awg_samples.csv','w') as f:w=csv.writer(f);w.writerow(['start_ns','end_ns','electrode_start_V','command_V']);w.writerows([(i*dt,(i+1)*dt,v,c) for i,(v,c) in enumerate(parts)])
with open('RC_REFERENCE.cir','w') as f:
 f.write('* Reference RC only. No external SPICE execution; analytic RC computed internally.\nVDRIVE in 0 PWL(\n')
 for i,(v,c) in enumerate(parts):f.write(f'+ {i*dt:.9f}n {c:.12g} {(i+1)*dt-1e-6:.9f}n {c:.12g}\n')
 f.write('+ )\nR1 in out 50\nC1 out 0 2p IC=0.025\n.tran 1p 7.9n UIC\n.end\n')
