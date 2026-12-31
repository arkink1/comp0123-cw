"""Earlier-trend control for the tonnes outcome (needs pw_v/2024_*.csv from pw_pull_vol24.py)."""
import sys,glob; sys.path.append('/tmp/hz/work')
from score import *
from scipy.stats import rankdata
rng=np.random.default_rng(5); S=set(P.index[P.gulf])
def load(fs):
    d=pd.concat([pd.read_csv(f) for f in fs]); d['pid']=d.portid.str.extract(r'^port(\d+)$')[0]; d=d.dropna(subset=['pid']); d['pid']=d.pid.astype(int); return d
v=load([f'{W}/pw_vol_monthly.csv']); v=v[v.month.isin(range(3,12))]; v24=load(glob.glob(f'{W}/pw_v/2024_*.csv'))
tt=(v.s_import_tanker+v.s_export_tanker).groupby([v.pid,v.year]).sum().unstack().fillna(0); tt[2024]=(v24.s_import_tanker+v24.s_export_tanker).groupby(v24.pid).sum().reindex(tt.index).fillna(0)
s=tt.index[tt[2025]>=1e5].intersection(pd.Index(list(G))); yt=np.log((tt.loc[s,2026]+1e3)/(tt.loc[s,2025]+1e3)); yprev=np.log((tt.loc[s,2025]+1e3)/(tt.loc[s,2024]+1e3)); yb2=np.log((tt.loc[s,2026]+1e3)/((tt.loc[s,2025]+tt.loc[s,2024])/2+1e3))
out=yt.index.difference(list(S)); ex=out[X.loc[out,'b0_S0']<=-0.03]
def perm(x,y,n=5000):
    d=pd.concat([x,y],axis=1,keys=['x','y']).dropna(); r=spearmanr(d.x,d.y).statistic; rx=rankdata(d.x); ry=rankdata(d.y); rx=(rx-rx.mean())/rx.std(); ry=(ry-ry.mean())/ry.std()
    sims=np.array([np.mean(rx*rng.permutation(ry)) for _ in range(n)]); return r,(np.sum(np.abs(sims)>=abs(r))+1)/(n+1)
def partial(x,y,ctrl):
    d=pd.concat([x,y]+ctrl,axis=1).dropna(); R=d.rank().values; R=R-R.mean(0); Z=np.c_[np.ones(len(R)),R[:,2:]]
    ex_=R[:,0]-Z@np.linalg.lstsq(Z,R[:,0],rcond=None)[0]; ey=R[:,1]-Z@np.linalg.lstsq(Z,R[:,1],rcond=None)[0]; r=np.corrcoef(ex_,ey)[0,1]
    sims=np.array([np.corrcoef(ex_,rng.permutation(ey))[0,1] for _ in range(5000)]); return r,(np.sum(np.abs(sims)>=abs(r))+1)/5001
rows=[]
for p in ('b0_S0','b1_S1'):
    a=perm(X[p],yt[ex]); b=perm(X[p],yprev[ex]); c=partial(X[p],yt[ex],[yprev]); d=perm(X[p],(yt-yprev)[ex]); e=perm(X[p],yb2[ex]); f=partial(X[p],yt[ex],[yprev,X['size'],X['dist']])
    rows.append(dict(pred=p,n=len(ex),rho=a[0],p=a[1],placebo_2425=b[0],p_placebo=b[1],partial_prev=c[0],p_partial=c[1],did=d[0],p_did=d[1],base2=e[0],p_base2=e[1],partial_prev_size_dist=f[0],p_ppsd=f[1]))
T=pd.DataFrame(rows); T.to_csv(f'{W}/out/pretrend_tonnes.csv',index=False); print(T.round(3).T.to_string())
