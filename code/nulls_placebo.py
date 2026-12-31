import sys,time,json; sys.path.append('/tmp/hz/work')
from score import *
from predict import flow_model, dbetw, gulf_set
rng=np.random.default_rng(42)
F=flows(); S=gulf_set(); y=outcome(); out=y.index.difference(list(S))
exposed=out[X.loc[out,'b0_S0']<-0.03]
def sc(pred): return dict(all=score(pred,y)['rho'], out=score(pred,y[out])['rho'], exposed=score(pred,y[exposed])['rho'])
R={'hormuz':{'b0':sc(X.b0_S0),'b1':sc(X.b1_S0)}}
# (i) named placebo closures (cut-off seas) and random regional closures of equal size
lat,lon=P.lat,P.lon
regions={'Black Sea':P.index[(lon>27.9)&(lon<42)&(lat>40.9)&(lat<47.5)],
         'Baltic':P.index[(lon>12.7)&(lon<31)&(lat>53.3)&(lat<66.5)&~((lon<13.2)&(lat<56.2)&(lat>55.4))],
         'Red Sea':P.index[(lon>32.2)&(lon<43.4)&(lat>12.7)&(lat<30.2)]}
for k,v in regions.items():
    s=set(v); R[k]={'n_ports':len(s),'b0':sc(flow_model(F,s,False,0)),'b1':sc(flow_model(F,s,False,1))}
strength=pd.Series(dict(G.degree(weight='weight'))); target=strength.reindex(list(S)).sum()
nodes=np.array(list(G)); la=P.loc[nodes,'lat'].values; lo=P.loc[nodes,'lon'].values
rand=pd.read_csv(f'{W}/out/null_random_regions.csv')
R['random_regions']={'n':len(rand),**{c:[float(rand[c].mean()),float(rand[c].quantile(.025)),float(rand[c].quantile(.975)),float((rand[c]>=R['hormuz'][c[:2]][c[3:]]).mean())] for c in rand.columns if c.startswith('b')}}
print(json.dumps(R,indent=1,default=float),flush=True)
json.dump(R,open(f'{W}/out/nulls_i.json','w'),indent=1,default=float)
