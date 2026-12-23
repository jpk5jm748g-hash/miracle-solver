from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
fig=plt.figure(figsize=(7.2,3.35));ax=fig.add_subplot(121,projection='polar');a=pd.read_csv(ROOT/'r4_RF_compass_angles.csv')
for group,marker,lab in [('without_RF','o','No RF'),('with_RF','^','RF')]:
    t=np.deg2rad(a[a.group==group].angle_deg);z=np.exp(1j*t).mean();ax.scatter(t,np.full(len(t),.95 if group=='without_RF' else .80),marker=marker,s=18,alpha=.8,label=lab);ax.plot([np.angle(z)]*2,[0,abs(z)],lw=2)
ax.set_ylim(0,1);ax.set_rticks([.5,1]);ax.legend(loc='lower center',bbox_to_anchor=(.5,-.26),ncol=2,fontsize=8);ax.set_title('Compass orientation',fontsize=10)
ax=fig.add_subplot(122);d=pd.read_csv(ROOT/'r4_map_pairs.csv').groupby('id').difference.mean().sort_values();ax.scatter(np.arange(1,len(d)+1),d,s=12);ax.axhline(0,lw=.9,color='gray');ax.set(xlabel='Subject (sorted)',ylabel='Rewarded minus unrewarded (s)',title='Map learning (62 subjects)');ax.title.set_fontsize(10);fig.tight_layout();fig.savefig(ROOT/'r4_behavior.pdf');plt.close(fig)
