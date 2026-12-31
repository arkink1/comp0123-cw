import sys,json; sys.path.append('/tmp/hz/work')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from score import *
B1,B2,B3,GR,TX='#257de0','#f47230','#00b894','#9c9c9c','#191919'
plt.rcParams.update({'font.size':9,'axes.edgecolor':'#c2c2c2','axes.linewidth':0.8,'axes.grid':True,'grid.color':'#e7e7e7','grid.linewidth':0.6,
  'axes.spines.top':False,'axes.spines.right':False,'xtick.color':'#666666','ytick.color':'#666666','axes.labelcolor':TX,'legend.frameon':False,'savefig.dpi':200,'font.family':'DejaVu Sans'})
FD=f'{W}/fig'; S=set(P.index[P.gulf]); y=outcome(); out=y.index.difference(list(S)); exposed=out[X.loc[out,'b0_S0']<-0.03]
bas=json.load(open(f'{W}/out/basic.json'))
# Fig 1: degree CCDF, knn(k), rich club
deg=pd.read_csv(f'{W}/out/degree.csv').deg.values; knn=pd.read_csv(f'{W}/out/knn.csv'); rc=pd.read_csv(f'{W}/out/richclub.csv')
import networkx as nx
E=nx.gnm_random_graph(bas['N'],bas['L'],seed=1); de=np.array([d for _,d in E.degree()])
fig,ax=plt.subplots(1,3,figsize=(7.2,2.4))
for d,c,l in ((deg,B1,'Port network'),(de,GR,'ER G(n,m)')):
    k=np.sort(d); cc=1-np.arange(len(k))/len(k); ax[0].loglog(k,cc,color=c,lw=2,label=l)
ax[0].set_xlabel('degree k'); ax[0].set_ylabel('P(K ≥ k)'); ax[0].legend(fontsize=8)
ax[1].loglog(knn.k,knn.knn,'o',ms=3,color=B1,alpha=.7); ax[1].set_xlabel('degree k'); ax[1].set_ylabel('$k_{nn}(k)$')
ax[1].text(.95,.92,f"r = {bas['r']:.2f}",transform=ax[1].transAxes,ha='right',fontsize=8)
ax[2].semilogx(rc.k,rc.rho,color=B1,lw=2); ax[2].axhline(1,color=GR,lw=1,ls='--'); ax[2].set_xlabel('degree k'); ax[2].set_ylabel('ρ(k) = φ(k)/φ_rewired(k)')
for a,t in zip(ax,'abc'): a.set_title(f'({t})',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(f'{FD}/fig1_basic.pdf'); fig.savefig(f'{FD}/fig1_basic.png')
# Fig 2: spatial
sp=pd.read_csv(f'{W}/out/spatial.csv'); m=sp.pairs>0
fig,ax=plt.subplots(1,2,figsize=(7.2,2.5))
ax[0].plot(sp.bin+250,sp.links/sp.links.sum(),color=B1,lw=2,label='linked pairs'); ax[0].plot(sp.bin+250,sp.pairs/sp.pairs.sum(),color=GR,lw=2,label='all pairs')
ax[0].set_xlabel('great-circle distance (km)'); ax[0].set_ylabel('share of pairs'); ax[0].legend(fontsize=8)
ax[1].semilogy((sp.bin+250)[m],(sp.links/sp.pairs)[m],color=B1,lw=2); ax[1].set_xlabel('great-circle distance (km)'); ax[1].set_ylabel('P(link | distance)')
for a,t in zip(ax,'ab'): a.set_title(f'({t})',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(f'{FD}/fig2_spatial.pdf'); fig.savefig(f'{FD}/fig2_spatial.png')
# Fig 3: map of observed change
cm=LinearSegmentedColormap.from_list('div',['#ec4647','#efefef','#257de0'])
fig,ax=plt.subplots(figsize=(7.2,3.4))
ax.scatter(P.lon,P.lat,s=2,color='#d9d9d9',lw=0,zorder=1)
yy=y.clip(-1.5,1.5); sz=np.clip(np.sqrt(O.loc[y.index,'t25'])*0.8,4,60)
sc_=ax.scatter(P.loc[y.index,'lon'],P.loc[y.index,'lat'],c=yy,cmap=cm,norm=TwoSlopeNorm(0,-1.5,1.5),s=sz,edgecolor='white',linewidth=0.3,zorder=2)
ax.plot(HORMUZ[1],HORMUZ[0],marker='x',color=TX,ms=6,mew=1.5,zorder=3); ax.annotate('Hormuz',(HORMUZ[1],HORMUZ[0]),xytext=(4,6),textcoords='offset points',fontsize=8)
cb=fig.colorbar(sc_,ax=ax,fraction=.025,pad=.01); cb.set_label('ln(calls 2026 / calls 2025)',fontsize=8)
ax.set_xlim(-180,180); ax.set_ylim(-58,75); ax.set_xlabel('longitude'); ax.set_ylabel('latitude'); ax.grid(False)
fig.tight_layout(); fig.savefig(f'{FD}/fig3_map.pdf'); fig.savefig(f'{FD}/fig3_map.png')
# Fig 4: predicted vs observed, exposed outside ports
fig,ax=plt.subplots(1,3,figsize=(7.2,2.5),sharey=True)
for a,c,t in zip(ax,['b0_S0','b1_S1','bet_S1'],['cut-off model (b0)','substitution model (b1)','Δ betweenness (a)']):
    d=pd.concat([X[c],y],axis=1,keys=['x','y']).loc[exposed].dropna()
    a.scatter(d.x.rank(pct=True),d.y,s=10,color=B1,alpha=.6,edgecolor='white',lw=.3); a.axhline(0,color='#c2c2c2',lw=.8)
    r=spearmanr(d.x,d.y).statistic; a.set_title(f'{t}\nSpearman ρ = {r:.2f}',fontsize=8.5); a.set_xlabel('predicted rank (percentile)')
ax[0].set_ylabel('observed ln change, tanker calls')
fig.tight_layout(); fig.savefig(f'{FD}/fig4_scatter.pdf'); fig.savefig(f'{FD}/fig4_scatter.png')
# Fig 5: nulls
rr=pd.read_csv(f'{W}/out/null_random_regions.csv'); NI=json.load(open(f'{W}/out/nulls_i.json'))
fig,ax=plt.subplots(1,2,figsize=(7.2,2.4))
ax[0].hist(rr.b1_exposed,bins=30,color=GR,alpha=.8,edgecolor='white'); ax[0].axvline(NI['hormuz']['b1']['exposed'],color=B2,lw=2)
for k,ls in (('Black Sea',':'),('Baltic','--'),('Red Sea','-.')): ax[0].axvline(NI[k]['b1']['exposed'],color=TX,lw=1,ls=ls,label=k)
ax[0].text(NI['hormuz']['b1']['exposed'],ax[0].get_ylim()[1]*.9,' Hormuz',color=B2,fontsize=8); ax[0].legend(fontsize=7,loc='upper left')
ax[0].set_xlabel('Spearman ρ, substitution model, exposed ports'); ax[0].set_ylabel('random closures')
import os
if os.path.exists(f'{W}/out/null_rewired.csv'):
    rw=pd.read_csv(f'{W}/out/null_rewired.csv'); base=json.load(open(f'{W}/out/nulls.json'))['rewire_base']
    xs=np.arange(3); lab=['b0','b1','bet']
    ax[1].bar(xs-.18,[base[l]['exposed'] for l in lab],.34,color=B1,label='real network')
    ax[1].bar(xs+.18,[rw[f'{l}_exposed'].mean() for l in lab],.34,yerr=[rw[f'{l}_exposed'].std() for l in lab],color=GR,label='rewired (mean ± sd)')
    ax[1].set_xticks(xs,['cut-off\n(b0)','substitution\n(b1)','Δ betweenness\n(a)']); ax[1].axhline(0,color='#c2c2c2',lw=.8); ax[1].set_ylabel('Spearman ρ, exposed ports'); ax[1].legend(fontsize=7)
for a,t in zip(ax,'ab'): a.set_title(f'({t})',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(f'{FD}/fig5_nulls.pdf'); fig.savefig(f'{FD}/fig5_nulls.png')
# Fig 6: monthly rho
R=pd.read_csv(f'{W}/out/robustness.csv'); mm=R[R.window.str.startswith('month')].copy(); mm['mo']=mm.window.str.split().str[1].astype(int)
fig,ax=plt.subplots(figsize=(5.0,2.6))
for c,col,l in (('b1_S1',B1,'substitution (b1)'),('b0_S0',B2,'cut-off (b0)'),('bet_S1',B3,'Δ betweenness (a)')):
    d=mm[mm.pred==c].sort_values('mo'); ax.plot(d.mo,d.exposed,color=col,lw=2,marker='o',ms=4); ax.text(11.15,d.exposed.iloc[-1],l,color=TX,fontsize=7.5,va='center')
ax.axhline(0,color='#c2c2c2',lw=.8); ax.axvline(6.5,color=GR,lw=.8,ls=':'); ax.text(6.55,ax.get_ylim()[1]*.85,'deal (17 Jun) /\nblockade (14 Jul)',fontsize=7,color='#666666')
ax.set_xticks(range(3,12),['Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov']); ax.set_xlim(2.7,12.8); ax.set_ylabel('Spearman ρ, exposed ports')
fig.tight_layout(); fig.savefig(f'{FD}/fig6_monthly.pdf'); fig.savefig(f'{FD}/fig6_monthly.png')
# Fig 7: chokepoints predicted vs observed
v=pd.read_csv(f'{W}/out/vulnerability_transfer.csv',index_col=0).drop('Strait of Hormuz')
fig,ax=plt.subplots(figsize=(5.6,2.6)); xs=np.arange(len(v))
ax.bar(xs-.2,v.change*100,.38,color=B1,label='predicted (routed freight)'); ax.bar(xs+.2,v.obs_capacity*100,.38,color=GR,label='observed (transiting capacity)')
ax.set_xticks(xs,[s.replace(' Strait','').replace(' Canal','').replace('Cape of Good Hope','Cape') for s in v.index],fontsize=8); ax.axhline(0,color='#c2c2c2',lw=.8)
ax.set_ylabel('change, Mar–Nov 2026 vs 2025 (%)'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(f'{FD}/fig7_chokepoints.pdf'); fig.savefig(f'{FD}/fig7_chokepoints.png')
print('ok')
