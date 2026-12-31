"""Co-primary tonnes outcome, partial correlations, multiple-testing correction, Russia exclusion."""
import sys,json; sys.path.append('/tmp/hz/work')
from score import *
from scipy.stats import rankdata
S=set(P.index[P.gulf]); rng=np.random.default_rng(7)
v=pd.read_csv(f'{W}/pw_vol_monthly.csv'); v['pid']=v.portid.str.extract(r'^port(\d+)$')[0]; v=v.dropna(subset=['pid']); v['pid']=v.pid.astype(int)
def tonnes(y0,y1,months=range(3,12),col=('s_import_tanker','s_export_tanker'),mn=1e5):
    k=v[v.month.isin(months)]; t=(k[col[0]]+k[col[1]]).groupby([k.pid,k.year]).sum().unstack().fillna(0)
    s=t.index[t[y0]>=mn].intersection(pd.Index(list(G)))
    return np.log((t.loc[s,y1]+1e3)/(t.loc[s,y0]+1e3))
yc=outcome(); yt=tonnes(2025,2026)
preds={'bet_S1':'d betweenness','beteff_S1':'d betweenness (eff. dist.)','clo_S1':'d closeness','b0_S0':'cut-off flow','b1_S1':'substitution flow','dist':'distance','country_exposure':'country share','size':'port size'}
def perm_p(x,y,n=10000):
    d=pd.concat([x,y],axis=1,keys=['x','y']).dropna(); r=spearmanr(d.x,d.y).statistic
    rx=rankdata(d.x); ry=rankdata(d.y); rx=(rx-rx.mean())/rx.std(); ry=(ry-ry.mean())/ry.std()
    sims=np.array([np.mean(rx*rng.permutation(ry)) for _ in range(n)])
    return len(d),r,(np.sum(np.abs(sims)>=abs(r))+1)/(n+1)
def boot(x,y,n=2000):
    d=pd.concat([x,y],axis=1,keys=['x','y']).dropna().values
    bs=[spearmanr(*d[rng.integers(len(d),size=len(d))].T).statistic for _ in range(n)]
    return np.percentile(bs,[2.5,97.5])
def partial(x,y,ctrl):
    d=pd.concat([x,y]+ctrl,axis=1).dropna(); R=d.rank().values; R=R-R.mean(0)
    Z=np.c_[np.ones(len(R)),R[:,2:]]
    ex=R[:,0]-Z@np.linalg.lstsq(Z,R[:,0],rcond=None)[0]; ey=R[:,1]-Z@np.linalg.lstsq(Z,R[:,1],rcond=None)[0]
    r=np.corrcoef(ex,ey)[0,1]
    sims=np.array([np.corrcoef(ex,rng.permutation(ey))[0,1] for _ in range(5000)])
    return r,(np.sum(np.abs(sims)>=abs(r))+1)/5001
rows=[]
for name,y in (('calls',yc),('tonnes',yt)):
    out=y.index.difference(list(S)); ex=out[X.loc[out,'b0_S0']<=-0.03]
    for c,lab in preds.items():
        na,ra,pa=perm_p(X[c],y); no,ro,po=perm_p(X[c],y[out]); ne,re_,pe=perm_p(X[c],y[ex]); ci=boot(X[c],y[ex])
        rows.append(dict(outcome=name,pred=c,label=lab,n_all=na,rho_all=ra,p_all=pa,n_out=no,rho_out=ro,p_out=po,n_exp=ne,rho_exp=re_,p_exp=pe,ci_lo=ci[0],ci_hi=ci[1]))
T=pd.DataFrame(rows)
# Holm correction within each outcome x subgroup family (8 predictors)
for col in ('p_all','p_out','p_exp'):
    T[col+'_holm']=np.nan
    for o,g in T.groupby('outcome'):
        order=g[col].sort_values(); m=len(order); adj=np.maximum.accumulate([min(1,p*(m-i)) for i,p in enumerate(order)])
        T.loc[order.index,col+'_holm']=adj
T.to_csv(f'{W}/out/scores_v2.csv',index=False)
pd.set_option('display.width',250); print(T.drop(columns='label').round(3).to_string())
# partial correlations (exposed ports): substitution model controlling for size, distance, own exposure
ctrl_sets={'none':[], 'size':[X['size']], 'distance':[X['dist']], 'own exposure (b0)':[X['b0_S0']], 'size+distance':[X['size'],X['dist']], 'size+distance+b0':[X['size'],X['dist'],X['b0_S0']]}
pr=[]
for name,y in (('calls',yc),('tonnes',yt)):
    out=y.index.difference(list(S)); ex=out[X.loc[out,'b0_S0']<=-0.03]
    for cn,cs in ctrl_sets.items():
        r,p=partial(X['b1_S1'],y[ex],cs) if cs else (perm_p(X['b1_S1'],y[ex])[1:])
        pr.append(dict(outcome=name,controls=cn,rho_b1=r,p=p))
    # region fixed effect: exclude South Asia; exclude Russia
    for lab,drop in (('excl. Russia',P.index[P.iso3=='RUS']),('excl. India/Pakistan/Bangladesh/Sri Lanka',P.index[P.iso3.isin(['IND','PAK','BGD','LKA'])]),('excl. within 3000 km of Hormuz',P.index[P.d_hormuz<3000])):
        e2=ex.difference(drop); n,r,p=perm_p(X['b1_S1'],y[e2],5000); n0,r0,p0=perm_p(X['b0_S0'],y[e2],5000)
        pr.append(dict(outcome=name,controls=lab,n=n,rho_b1=r,p=p,rho_b0=r0,p_b0=p0))
PR=pd.DataFrame(pr); PR.to_csv(f'{W}/out/partial.csv',index=False); print(PR.round(3).to_string())
yt.to_csv(f'{W}/out/outcome_tonnes.csv')
