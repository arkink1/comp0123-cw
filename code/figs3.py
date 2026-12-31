"""Report figures, final versions: drawn at print size (6.3 in wide = text width) with 10 pt labels and no internal code names."""
import sys,json,os,glob; sys.path.append('/tmp/hz/work')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from score import *
import networkx as nx
B1,B2,B3,GR,TX='#257de0','#f47230','#00b894','#9c9c9c','#191919'
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':9,'axes.titlesize':10,
  'axes.edgecolor':'#c2c2c2','axes.linewidth':0.8,'axes.grid':True,'grid.color':'#e7e7e7','grid.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,
  'xtick.color':'#555555','ytick.color':'#555555','axes.labelcolor':TX,'legend.frameon':False,'savefig.dpi':220,'font.family':'DejaVu Sans'})
FD=f'{W}/fig'; S=set(P.index[P.gulf]); y=outcome(); out=y.index.difference(list(S)); exposed=out[X.loc[out,'b0_S0']<=-0.03]
bas=json.load(open(f'{W}/out/basic.json')); WD=6.3
def save(fig,name): fig.savefig(f'{FD}/{name}.pdf'); fig.savefig(f'{FD}/{name}.png'); plt.close(fig)
# basic properties
deg=pd.read_csv(f'{W}/out/degree.csv').deg.values; knn=pd.read_csv(f'{W}/out/knn.csv'); rc=pd.read_csv(f'{W}/out/richclub.csv')
E=nx.gnm_random_graph(bas['N'],bas['L'],seed=1); de=np.array([d for _,d in E.degree()])
fig,ax=plt.subplots(1,3,figsize=(WD,2.4))
for d,c,l in ((deg,B1,'port network'),(de,GR,'ER graph')):
    k=np.sort(d); cc=1-np.arange(len(k))/len(k); ax[0].loglog(k,cc,color=c,lw=2,label=l)
ax[0].set_xlabel('degree $k$'); ax[0].set_ylabel('$P(K \\geq k)$'); ax[0].legend(loc='lower left',handlelength=1.2)
ax[1].loglog(knn.k,knn.knn,'o',ms=3,color=B1,alpha=.7); ax[1].set_xlabel('degree $k$'); ax[1].set_ylabel('$k_{nn}(k)$')
ax[2].semilogx(rc.k,rc.rho,color=B1,lw=2); ax[2].axhline(1,color=GR,lw=1,ls='--'); ax[2].set_xlabel('degree $k$'); ax[2].set_ylabel('$\\phi(k)\\,/\\,\\phi_{\\mathrm{rewired}}(k)$'); ax[2].set_ylim(0.9,1.1)
for a,t in zip(ax,'abc'): a.set_title(f'({t})',loc='left')
fig.tight_layout(w_pad=.6); save(fig,'fig1_basic')
# spatial
sp=pd.read_csv(f'{W}/out/spatial.csv'); m=sp.pairs>0
fig,ax=plt.subplots(1,2,figsize=(WD,2.7))
ax[0].plot((sp.bin+250)/1000,sp.links/sp.links.sum(),color=B1,lw=2,label='linked pairs'); ax[0].plot((sp.bin+250)/1000,sp.pairs/sp.pairs.sum(),color=GR,lw=2,label='all pairs')
ax[0].set_xlabel('great-circle distance (1,000 km)'); ax[0].set_ylabel('share of pairs'); ax[0].legend()
ax[1].semilogy(((sp.bin+250)/1000)[m],(sp.links/sp.pairs)[m],color=B1,lw=2); ax[1].set_xlabel('great-circle distance (1,000 km)'); ax[1].set_ylabel('P(link | distance)')
for a,t in zip(ax,'ab'): a.set_title(f'({t})',loc='left')
fig.tight_layout(); save(fig,'fig2_spatial')
# map of observed change: world + Indian Ocean close-up
cm=LinearSegmentedColormap.from_list('div',['#d92f30','#e4e4e4','#1667c9'])
fig=plt.figure(figsize=(WD,4.7)); gs=fig.add_gridspec(2,1,height_ratios=[1,1.02],hspace=.24,top=.955,bottom=.09,left=.11,right=.9); ax=[fig.add_subplot(gs[0]),fig.add_subplot(gs[1])]
yy=y.clip(-1.5,1.5); order=yy.abs().sort_values().index
for a,(x0,x1,y0,y1),k in ((ax[0],(-180,180,-58,75),0.8),(ax[1],(25,105,-5,36),2.0)):
    a.scatter(P.lon,P.lat,s=2 if k<1 else 5,color='#d0d0d0',lw=0,zorder=1)
    sz=np.clip(np.sqrt(O.loc[order,'t25'])*k,5 if k<1 else 14,70 if k<1 else 220)
    sc_=a.scatter(P.loc[order,'lon'],P.loc[order,'lat'],c=yy[order],cmap=cm,norm=TwoSlopeNorm(0,-1.5,1.5),s=sz,edgecolor='#7a7a7a',linewidth=0.25,zorder=2)
    a.plot(HORMUZ[1],HORMUZ[0],marker='x',color=TX,ms=7,mew=1.8,zorder=3); a.set_xlim(x0,x1); a.set_ylim(y0,y1); a.grid(False); a.set_ylabel('latitude')
    cb=fig.colorbar(sc_,ax=a,fraction=.025,pad=.015); cb.set_label('ln(calls 2026 / calls 2025)',fontsize=9); cb.ax.tick_params(labelsize=8)
ax[0].annotate('Hormuz',(HORMUZ[1],HORMUZ[0]),xytext=(5,7),textcoords='offset points',fontsize=9)
ax[0].plot([25,105,105,25,25],[-5,-5,36,36,-5],color='#555555',lw=.8,ls='--'); ax[1].set_xlabel('longitude')
for n,(lab,dx,dy) in {540:('Kandla',-8,9),776:('Mumbai',9,-4),1201:('Singapore',-64,-14),570:('Yanbu',-44,-4),362:('Fujairah',-12,-17)}.items():
    if n in P.index: ax[1].annotate(lab,(P.loc[n,'lon'],P.loc[n,'lat']),xytext=(dx,dy),textcoords='offset points',fontsize=8.5,color=TX)
ax[1].annotate('Hormuz',(HORMUZ[1],HORMUZ[0]),xytext=(6,8),textcoords='offset points',fontsize=9)
for a,t in zip(ax,'ab'): a.set_title(f'({t})',loc='left')
save(fig,'fig3_map')
# predicted vs observed, exposed ports
fig,ax=plt.subplots(1,3,figsize=(WD,2.6),sharey=True)
for a,c,t in zip(ax,['b0_S0','b1_S1','bet_S1'],['cut-off model','substitution model','change in betweenness']):
    d=pd.concat([X[c],y],axis=1,keys=['x','y']).loc[exposed].dropna()
    a.scatter(d.x.rank(pct=True)*100,d.y,s=13,color=B1,alpha=.65,edgecolor='white',lw=.3); a.axhline(0,color='#b0b0b0',lw=.8)
    r=spearmanr(d.x,d.y).statistic; a.set_title(f'{t}\n$r_s$ = {r:.2f}',fontsize=10); a.set_xlabel('predicted change\n(percentile rank)'); a.set_xticks([0,50,100])
ax[0].set_ylabel('observed ln change\nin tanker calls')
fig.tight_layout(w_pad=.8); save(fig,'fig4_scatter')
# nulls
rr=pd.read_csv(f'{W}/out/null_random_regions.csv'); NI=json.load(open(f'{W}/out/nulls_i.json'))
fig,ax=plt.subplots(1,2,figsize=(WD,2.8))
ax[0].hist(rr.b1_exposed,bins=np.arange(-.26,.32,.04),color=GR,alpha=.85,edgecolor='white'); hz=NI['hormuz']['b1']['exposed']; ax[0].axvline(hz,color=B2,lw=2.2)
top=ax[0].get_ylim()[1]
for (k,yf,ha) in (('Baltic',.97,'right'),('Black Sea',.86,'right'),('Red Sea',.75,'right')):
    v=NI[k]['b1']['exposed']; ax[0].axvline(v,color=TX,lw=1,ymax=yf-.04); ax[0].text(v-.006,top*yf,k,fontsize=8.5,ha=ha,va='top',color=TX)
ax[0].text(hz+.008,top*.97,'Hormuz',fontsize=9,va='top',color=TX); ax[0].set_xlim(-.3,.42)
ax[0].set_xlabel('$r_s$ on exposed ports'); ax[0].set_ylabel('number of random closures')
fs=sorted(glob.glob(f'{W}/out/null_rewired100_*.csv')); R=pd.concat([pd.read_csv(f) for f in fs]).drop_duplicates(['mode','seed']); base=float(R.real_b1.iloc[0]); rng=np.random.default_rng(0); summ={'real_b1':base,'real_b0':float(R.real_b0.iloc[0])}
rows=[('degrees','deg'),('degrees +\nrich club','rc'),('degrees +\nlink lengths','len')]
for i,(lab,mo) in enumerate(rows):
    d=R[R['mode']==mo]; v=d.b1_exposed.values
    ax[1].scatter(v,i+rng.uniform(-.2,.2,len(v)),s=9,color=GR,alpha=.8,edgecolor='white',lw=.3,zorder=3); ax[1].plot([v.mean()]*2,[i-.32,i+.32],color=TX,lw=1.8,zorder=4)
    summ[mo]=dict(n=len(v),b1_mean=float(v.mean()),b1_sd=float(v.std(ddof=1)),b1_n_ge_real=int((v>=base).sum()),b1_p=float(((v>=base).sum()+1)/(len(v)+1)),b1_q025=float(np.quantile(v,.025)),b1_q975=float(np.quantile(v,.975)),
       b0_mean=float(d.b0_exposed.mean()),b0_sd=float(d.b0_exposed.std(ddof=1)),b0_n_le_real=int((d.b0_exposed<=summ['real_b0']).sum()),overlap=float(d.overlap.mean()),gulf_cross_links=float(d.gulf_cross_links.mean()),deg_same=bool(d.deg_same.all()))
ax[1].axvline(base,color=B2,lw=2.2); ax[1].text(base+.01,2.62,'real\nnetwork',fontsize=9,va='center',color=TX)
ax[1].set_yticks(range(3),[r[0] for r in rows]); ax[1].set_ylim(-.6,2.95); ax[1].set_xlabel('$r_s$ on exposed ports'); ax[1].set_title('rewiring preserves',loc='center',fontsize=9,color='#555555'); ax[1].grid(axis='y',visible=False)
for a,t in zip(ax,'ab'): a.set_title(f'({t})',loc='left')
fig.tight_layout(); save(fig,'fig5_nulls'); json.dump(summ,open(f'{W}/out/rewire100_summary.json','w'),indent=1); print(json.dumps(summ,indent=1))
# monthly
Rb=pd.read_csv(f'{W}/out/robustness.csv'); mm=Rb[Rb.window.str.startswith('month')].copy(); mm['mo']=mm.window.str.split().str[1].astype(int)
fig,ax=plt.subplots(figsize=(5.4,2.9))
for c,col,l in (('b1_S1',B1,'substitution'),('b0_S0',B2,'cut-off'),('bet_S1',B3,'betweenness')):
    d=mm[mm.pred==c].sort_values('mo'); ax.plot(d.mo,d.exposed,color=col,lw=2,marker='o',ms=4.5); ax.text(11.2,d.exposed.iloc[-1],l,color=TX,fontsize=9,va='center')
ax.axhline(0,color='#b0b0b0',lw=.8); ax.axvline(6.5,color=GR,lw=.9,ls=':'); ax.text(6.6,ax.get_ylim()[1]*.82,'deal 17 Jun,\nblockade 14 Jul',fontsize=8.5,color='#555555')
ax.set_xticks(range(3,12),['Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov']); ax.set_xlim(2.7,13.3); ax.set_ylabel('$r_s$ on exposed ports')
fig.tight_layout(); save(fig,'fig6_monthly')
# chokepoints
v=pd.read_csv(f'{W}/out/vulnerability_transfer.csv',index_col=0).drop('Strait of Hormuz')
fig,ax=plt.subplots(figsize=(5.8,2.9)); xs=np.arange(len(v))
ax.bar(xs-.2,v.change*100,.37,color=B1,label='predicted (routed freight)'); ax.bar(xs+.2,v.obs_capacity*100,.37,color=GR,label='observed (transiting capacity)')
ax.set_xticks(xs,[s.replace(' Strait','').replace(' Canal','').replace('Cape of Good Hope','Cape').replace('Bab el-Mandeb','Bab el-\nMandeb') for s in v.index],fontsize=9); ax.axhline(0,color='#b0b0b0',lw=.8)
ax.set_ylabel('change, Mar–Nov 2026\nagainst 2025 (%)'); ax.legend(fontsize=8.5)
fig.tight_layout(); save(fig,'fig7_chokepoints')
# Ukraine
XU=pd.read_csv(f'{W}/out/ukraine_predictions.csv',index_col=0); mo=pd.read_csv(f'{W}/pw_monthly_2021_2022.csv')
k=mo[mo.month.isin(range(3,8))]; t=k.pivot_table(index='pid',columns='year',values='s_portcalls',aggfunc='sum').fillna(0)
s=t.index[t[2021]>=50].intersection(pd.Index(list(G))); yu=np.log((t.loc[s,2022]+1)/(t.loc[s,2021]+1))
drop=set(P.index[P.iso3.isin(['UKR','RUS'])]); ou=yu.index.difference(list(drop)); ex=ou[XU.loc[ou,'b0']<=-0.01]
f2=lambda r: f'{(0.0 if abs(r)<0.005 else r):.2f}'
fig,ax=plt.subplots(1,2,figsize=(WD,2.8),sharey=True)
for a,c,lab,tt in ((ax[0],'b0','predicted change (%)','cut-off model'),(ax[1],'b1','predicted change (%)','substitution model')):
    strong=ex[XU.loc[ex,'b0']<=-0.03]; weak=ex.difference(strong)
    a.scatter(XU.loc[weak,c]*100,yu[weak],s=13,color=GR,alpha=.7,edgecolor='white',lw=.3,label='cut 1–3%')
    a.scatter(XU.loc[strong,c]*100,yu[strong],s=20,color=B1,edgecolor='white',lw=.3,label='cut 3% or more')
    a.axhline(0,color='#b0b0b0',lw=.8); a.set_xlabel(lab)
    r3=spearmanr(XU.loc[strong,c],yu[strong]).statistic; r1=spearmanr(XU.loc[ex,c],yu[ex]).statistic
    a.set_title(f'{tt}\n$r_s$ = {f2(r3)} (n={len(strong)}), {f2(r1)} (n={len(ex)})',fontsize=9.5)
for n,(lab,dx,dy) in {1139:('Samsun',6,4),260:('Constanța',6,-11),1355:('Varna',6,2),127:('Batumi',6,-11)}.items():
    if n in ex: ax[0].annotate(lab,(XU.loc[n,'b0']*100,yu[n]),xytext=(dx,dy),textcoords='offset points',fontsize=8.5)
ax[0].set_ylabel('observed ln change\nin port calls'); ax[0].legend(fontsize=8.5,loc='lower left'); ax[0].set_ylim(-1.3,1.0)
fig.tight_layout(); save(fig,'fig8_ukraine'); print('figures ok')
