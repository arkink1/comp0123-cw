import sys,json,os; sys.path.append('/tmp/hz/work')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *
from scipy.stats import spearmanr
B1,B2,B3,GR,TX='#257de0','#f47230','#00b894','#9c9c9c','#191919'
plt.rcParams.update({'font.size':9,'axes.edgecolor':'#c2c2c2','axes.linewidth':0.8,'axes.grid':True,'grid.color':'#e7e7e7','grid.linewidth':0.6,
  'axes.spines.top':False,'axes.spines.right':False,'xtick.color':'#666666','ytick.color':'#666666','axes.labelcolor':TX,'legend.frameon':False,'savefig.dpi':200,'font.family':'DejaVu Sans'})
FD=f'{W}/fig'; P=ports()
# ---- Fig 5 (new): nulls
rr=pd.read_csv(f'{W}/out/null_random_regions.csv'); NI=json.load(open(f'{W}/out/nulls_i.json'))
fig,ax=plt.subplots(1,2,figsize=(7.2,2.6))
ax[0].hist(rr.b1_exposed,bins=30,color=GR,alpha=.8,edgecolor='white'); ax[0].axvline(NI['hormuz']['b1']['exposed'],color=B2,lw=2)
for k,ls in (('Black Sea',':'),('Baltic','--'),('Red Sea','-.')): ax[0].axvline(NI[k]['b1']['exposed'],color=TX,lw=1,ls=ls,label=k)
ax[0].text(NI['hormuz']['b1']['exposed'],ax[0].get_ylim()[1]*.92,' Hormuz',color=TX,fontsize=8); ax[0].legend(fontsize=7,loc='upper left')
ax[0].set_xlabel('Spearman ρ, substitution model, exposed ports'); ax[0].set_ylabel('number of random closures')
r2=pd.concat([pd.read_csv(f'{W}/out/null_rewired2.csv')]+([pd.read_csv(f'{W}/out/null_rewired2_rc_more.csv')] if os.path.exists(f'{W}/out/null_rewired2_rc_more.csv') else []))
ln=pd.read_csv(f'{W}/out/null_rewired_len3.csv') if os.path.exists(f'{W}/out/null_rewired_len3.csv') else pd.read_csv(f'{W}/out/null_rewired.csv')
base=json.load(open(f'{W}/out/nulls.json'))['rewire_base']['b1']['exposed']
rows=[('degrees',r2[r2['mode']=='deg'].b1_exposed.values),('degrees +\nrich club',r2[r2['mode']=='rc'].b1_exposed.values),('degrees +\nlink lengths',ln.b1_exposed.values)]
rng=np.random.default_rng(0)
for i,(lab,v) in enumerate(rows):
    ax[1].scatter(v,i+rng.uniform(-.16,.16,len(v)),s=14,color=GR,edgecolor='white',lw=.4,zorder=3)
    ax[1].plot([v.mean()]*2,[i-.3,i+.3],color=TX,lw=1.5,zorder=4)
ax[1].axvline(base,color=B2,lw=2); ax[1].text(base,2.55,' real network',color=TX,fontsize=8,va='center')
ax[1].set_yticks(range(3),[r[0] for r in rows]); ax[1].set_ylim(-.6,2.8); ax[1].set_xlabel('Spearman ρ, substitution model, exposed ports'); ax[1].set_ylabel('rewiring preserves')
ax[1].grid(axis='y',visible=False)
for a,t in zip(ax,'ab'): a.set_title(f'({t})',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(f'{FD}/fig5_nulls.pdf'); fig.savefig(f'{FD}/fig5_nulls.png')
summ={lab.replace('\n',' '):dict(n=len(v),mean=float(v.mean()),sd=float(v.std(ddof=1)),n_ge_real=int((v>=base).sum())) for lab,v in rows}; summ['real']=base
json.dump(summ,open(f'{W}/out/rewire_summary.json','w'),indent=1); print(summ)
# ---- Fig 8: Ukraine replication
X=pd.read_csv(f'{W}/out/ukraine_predictions.csv',index_col=0); m=pd.read_csv(f'{W}/pw_monthly_2021_2022.csv')
G=backbone(); k=m[m.month.isin(range(3,8))]; t=k.pivot_table(index='pid',columns='year',values='s_portcalls',aggfunc='sum').fillna(0)
s=t.index[t[2021]>=50].intersection(pd.Index(list(G))); y=np.log((t.loc[s,2022]+1)/(t.loc[s,2021]+1))
drop=set(P.index[P.iso3.isin(['UKR','RUS'])]); out=y.index.difference(list(drop)); ex=out[X.loc[out,'b0']<=-0.01]
fig,ax=plt.subplots(1,2,figsize=(7.2,2.7),sharey=True)
for a,c,lab in ((ax[0],'b0','predicted change, cut-off model (%)'),(ax[1],'b1','predicted change, substitution model (%)')):
    strong=ex[X.loc[ex,'b0']<=-0.03]; weak=ex.difference(strong)
    a.scatter(X.loc[weak,c]*100,y[weak],s=12,color=GR,alpha=.7,edgecolor='white',lw=.3,label='exposure 1–3%')
    a.scatter(X.loc[strong,c]*100,y[strong],s=16,color=B1,edgecolor='white',lw=.3,label='exposure ≥ 3%')
    a.axhline(0,color='#c2c2c2',lw=.8); a.set_xlabel(lab)
    r3=spearmanr(X.loc[strong,c],y[strong]).statistic; r1=spearmanr(X.loc[ex,c],y[ex]).statistic
    a.set_title(f'ρ = {r3:.2f} (≥3%, n={len(strong)});  ρ = {r1:.2f} (≥1%, n={len(ex)})',fontsize=8)
for n,(dx,dy) in {1139:(5,3),260:(5,-9),1355:(5,2),127:(6,-10)}.items():
    if n in ex: ax[0].annotate(P.loc[n,'short'],(X.loc[n,'b0']*100,y[n]),xytext=(dx,dy),textcoords='offset points',fontsize=7.5)
ax[0].set_ylabel('observed ln change in port calls'); ax[0].legend(fontsize=7,loc='lower left'); ax[0].set_ylim(-1.3,1.0)
fig.tight_layout(); fig.savefig(f'{FD}/fig8_ukraine.pdf'); fig.savefig(f'{FD}/fig8_ukraine.png'); print('ukr ok', len(ex))
