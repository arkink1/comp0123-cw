"""Vulnerability transfer: route port-to-port flows on the physical maritime network (Verschuur et al. 2022) and
measure flow through chokepoints before and after the Hormuz closure (S1 with pipelines, substitution alpha=1)."""
import sys,json; sys.path.append('/tmp/hz/work')
from common import *
from predict import gulf_set
import geopandas as gpd
P=ports(); S=gulf_set(); F=flows()
n=gpd.read_file(f"{D}/Network/nodes_maritime.gpkg"); e=gpd.read_file(f"{D}/Network/edges_maritime_corrected.gpkg")
M=nx.Graph(); M.add_weighted_edges_from(zip(e['from_id'],e['to_id'],e['distance']))
n['lat']=n.geometry.y; n['lon']=n.geometry.x
ck=pd.read_csv(f'{W}/pw_chokepoints.csv')
CH=['Strait of Hormuz','Bab el-Mandeb Strait','Suez Canal','Malacca Strait','Cape of Good Hope','Gibraltar Strait','Panama Canal','Bosporus Strait']
mar=n[(n.infra=='maritime')&n['id'].isin(list(M))]
chk={}
for _,r in ck[ck.portname.isin(CH)].iterrows():
    d=hav(r.lat,r.lon,mar.lat.values,mar.lon.values); chk[r.portname]=set(mar['id'].values[d<(300 if r.portname in ('Cape of Good Hope','Malacca Strait') else (70 if 'Hormuz' in r.portname else 150))])
print({k:len(v) for k,v in chk.items()})
nodes=list(M); ix={v:i for i,v in enumerate(nodes)}
inX=np.zeros((len(CH),len(nodes)),bool)
for j,c in enumerate(CH):
    for v in chk[c]: inX[j,ix[v]]=True
# edge-level flow model (S1, alpha=1)
a=F.a.values; b=F.b.values; w=F.q.values; we=F.qe.values
cut=np.isin(a,list(S))^np.isin(b,list(S)); keep=w*(~cut)
ids=np.union1d(a,b); idx={p:i for i,p in enumerate(ids)}; ai=np.array([idx[x] for x in a]); bi=np.array([idx[x] for x in b]); nn=len(ids)
lost_in=np.bincount(bi,w*cut,nn); lost_out=np.bincount(ai,w*cut,nn)
for x in S:
    if x in idx: lost_in[idx[x]]=0; lost_out[idx[x]]=0
sin=np.bincount(bi,keep,nn); sout=np.bincount(ai,keep,nn)
with np.errstate(divide='ignore',invalid='ignore'):
    extra=np.where(sin[bi]>0,lost_in[bi]*keep/sin[bi],0)+np.where(sout[ai]>0,lost_out[ai]*keep/sout[ai],0)
after=keep+extra
pipe_rows=[]
for iso,tgt,cap in (('SAU',570,CAP_SA),('ARE',362,CAP_AE)):
    src=set(P.index[P.gulf&(P.iso3==iso)]); sel=cut&np.isin(a,list(src)); tot=we[sel].sum(); f=min(1,cap/tot)
    pipe_rows.append(pd.DataFrame({'a':tgt,'b':b[sel],'q':we[sel]*f}))
PR=pd.concat(pipe_rows)
def route_flags(pairs):
    """pairs: DataFrame a,b,q -> flow through each chokepoint"""
    tot=np.zeros(len(CH)); groups=pairs.groupby('a')
    for s,g in groups:
        src=f'port{s}'
        if src not in M: continue
        pred,dist=nx.dijkstra_predecessor_and_distance(M,src,weight='weight')
        order=sorted(dist,key=dist.get); flag={}
        flag[src]=inX[:,ix[src]].copy()
        for v in order[1:]:
            flag[v]=flag[pred[v][0]]|inX[:,ix[v]]
        for t,q in zip(g.b.values,g.q.values):
            ft=flag.get(f'port{t}')
            if ft is not None: tot+=ft*q
    return pd.Series(tot,index=CH)
before=route_flags(F[['a','b','q']])
aft=route_flags(pd.concat([pd.DataFrame({'a':a,'b':b,'q':after}),PR]))
res=pd.DataFrame({'before_Mt':before/1e6,'after_Mt':aft/1e6}); res['change']=res.after_Mt/res.before_Mt-1
res['share_before']=res.before_Mt/res.before_Mt.sum(); res['share_after']=res.after_Mt/res.after_Mt.sum()
obs=pd.read_csv(f'{W}/pw_choke_monthly.csv'); obs=obs[obs.month.between(3,11)].groupby(['portid','year'])[['s_n_total','s_n_tanker','s_capacity','s_capacity_tanker']].sum().unstack('year')
nm=ck.set_index('portid').portname
for c in ['s_n_total','s_n_tanker','s_capacity']:
    o=(obs[c][2026]/obs[c][2025]-1); o.index=o.index.map(nm); res['obs_'+c[2:]]=o.reindex(res.index)
res.to_csv(f'{W}/out/vulnerability_transfer.csv'); print(res.round(3).to_string())
