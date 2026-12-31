"""Credibility checks for the reconstructed network: (1) modelled port throughput vs observed 2025 PortWatch activity,
(2) basic properties and centrality scores at other backbone thresholds."""
import sys,json; sys.path.append('/tmp/hz/work')
from score import *
from predict import dbetw, dclose, gulf_set
F=flows(); S=gulf_set()
st=(F.groupby('a').q.sum().add(F.groupby('b').q.sum(),fill_value=0)).rename('model_t')
ste=(F.groupby('a').qe.sum().add(F.groupby('b').qe.sum(),fill_value=0)).rename('model_energy_t')
m=pd.read_csv(f'{W}/pw_monthly.csv'); m['pid']=m.portid.str.extract(r'^port(\d+)$')[0]; m=m.dropna(subset=['pid']); m['pid']=m.pid.astype(int)
v=pd.read_csv(f'{W}/pw_vol_monthly.csv'); v['pid']=v.portid.str.extract(r'^port(\d+)$')[0]; v=v.dropna(subset=['pid']); v['pid']=v.pid.astype(int)
c25=m[m.year==2025].groupby('pid')[['s_portcalls','s_portcalls_tanker']].sum()
v25=v[v.year==2025].groupby('pid')[['s_import','s_export','s_import_tanker','s_export_tanker']].sum()
d=pd.concat([st,ste,P.throughput.rename('verschuur_throughput'),c25,v25],axis=1).dropna()
d['obs_t']=d.s_import+d.s_export; d['obs_tanker_t']=d.s_import_tanker+d.s_export_tanker
res={'n_ports':len(d)}
for a,b in [('model_t','s_portcalls'),('model_t','obs_t'),('model_energy_t','s_portcalls_tanker'),('model_energy_t','obs_tanker_t'),('verschuur_throughput','obs_t')]:
    k=d[(d[a]>0)&(d[b]>0)]
    res[f'{a}~{b}']={'n':len(k),'spearman':spearmanr(k[a],k[b]).statistic,'pearson_log':np.corrcoef(np.log(k[a]),np.log(k[b]))[0,1]}
d.to_csv(f'{W}/out/validation_ports.csv')
# threshold sensitivity of topology + centrality predictors
y=outcome(); rows=[]
for thr in (3e4,1e5,3e5):
    G=backbone(thr); N=G.number_of_nodes(); L=G.number_of_edges(); GC=G.subgraph(max(nx.connected_components(G),key=len))
    r=dict(thr=thr,N=N,L=L,density=2*L/(N*(N-1)),r=nx.degree_assortativity_coefficient(G),C=nx.average_clustering(G),aspl=nx.average_shortest_path_length(GC),flow_share=sum(w for _,_,w in G.edges(data='weight'))/pd.read_parquet(f'{W}/p2p_undirected.parquet').q.sum())
    out=y.index.difference(list(S)); ex=out[X.loc[out,'b0_S0']<-0.03]
    db=dbetw(G,S,True); dc=dclose(G,S,True)
    r.update(bet_out=score(db,y[out])['rho'],bet_exp=score(db,y[ex])['rho'],clo_out=score(dc,y[out])['rho'],clo_exp=score(dc,y[ex])['rho'])
    rows.append(r); print(r,flush=True)
pd.DataFrame(rows).to_csv(f'{W}/out/threshold_backbone.csv',index=False)
json.dump(res,open(f'{W}/out/validation.json','w'),indent=1,default=float); print(json.dumps(res,indent=1,default=float))
