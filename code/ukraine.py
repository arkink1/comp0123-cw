"""Out-of-sample replication: closure of Ukraine's Black Sea / Azov ports from 24 Feb 2022.
Outcome: ln change in port calls, Mar-Jul 2022 vs Mar-Jul 2021 (before the Black Sea Grain Initiative of 1 Aug 2022)."""
import sys,json,glob; sys.path.append('/tmp/hz/work')
from common import *
from predict import flow_model, dbetw, dclose
from scipy.stats import spearmanr, rankdata
rng=np.random.default_rng(11)
P=ports(); F=flows(); G=backbone()
S=set(P.index[(P.iso3=='UKR')&(P.short!='Kerch')]); RUS=set(P.index[P.iso3=='RUS'])
m=pd.concat([pd.read_csv(f) for f in glob.glob(f'{W}/pw_m/202[12]_*.csv')]); m['pid']=m.portid.str.extract(r'^port(\d+)$')[0]; m=m.dropna(subset=['pid']); m['pid']=m.pid.astype(int)
m.to_csv(f'{W}/pw_monthly_2021_2022.csv',index=False)
def outcome(col,months,mn):
    k=m[m.month.isin(months)]; t=k.pivot_table(index='pid',columns='year',values=col,aggfunc='sum').fillna(0)
    s=t.index[t[2021]>=mn].intersection(pd.Index(list(G)))
    return np.log((t.loc[s,2022]+1)/(t.loc[s,2021]+1))
X=pd.DataFrame(index=P.index)
X['b0']=flow_model(F,S,False,0); X['b1']=flow_model(F,S,False,1); X['bet']=dbetw(G,S,False); X['clo']=dclose(G,S,False)
X['dist']=np.log(hav(P.lat,P.lon,46.5,30.7)+1); X['size']=np.log1p(P.throughput.fillna(0))
X.to_csv(f'{W}/out/ukraine_predictions.csv')
def perm(x,y,n=5000):
    d=pd.concat([x,y],axis=1,keys=['x','y']).dropna()
    if len(d)<10: return len(d),np.nan,np.nan
    r=spearmanr(d.x,d.y).statistic; rx=rankdata(d.x); ry=rankdata(d.y); rx=(rx-rx.mean())/rx.std(); ry=(ry-ry.mean())/ry.std()
    sims=np.array([np.mean(rx*rng.permutation(ry)) for _ in range(n)]); return len(d),r,(np.sum(np.abs(sims)>=abs(r))+1)/(n+1)
rows=[]
outs={'all calls Mar-Jul':outcome('s_portcalls',range(3,8),50),'dry bulk calls Mar-Jul':outcome('s_portcalls_dry_bulk',range(3,8),20),'all calls Mar-Dec':outcome('s_portcalls',range(3,13),100)}
for on,y in outs.items():
    inside=y.index.intersection(list(S)); print(on,'n',len(y),'UKR ports in sample',len(inside),'median y UKR',round(y[inside].median(),2) if len(inside) else None,'median elsewhere',round(y.drop(inside).median(),3))
    out=y.index.difference(list(S)); outnr=out.difference(list(RUS))
    for th in (0.005,0.01,0.02,0.03,0.05):
        for sn,base in (('outside',out),('outside excl. Russia',outnr)):
            ex=base[X.loc[base,'b0']<=-th]
            for c in ('b0','b1','bet','clo','dist'):
                n,r,p=perm(X[c],y[ex]); rows.append(dict(outcome=on,sample=sn,threshold=th,pred=c,n=n,rho=r,p=p))
    for sn,base in (('all',y.index),('outside',out),('outside excl. Russia',outnr)):
        for c in ('b0','b1','bet','clo','dist','size'):
            n,r,p=perm(X[c],y[base]); rows.append(dict(outcome=on,sample=sn,threshold=0,pred=c,n=n,rho=r,p=p))
T=pd.DataFrame(rows); T.to_csv(f'{W}/out/ukraine_scores.csv',index=False)
pd.set_option('display.width',250)
for on in outs:
    k=T[(T.outcome==on)]
    print('\n##',on); print(k[k.threshold==0].pivot(index='sample',columns='pred',values='rho').round(3).to_string())
    kk=k[(k.threshold>0)&(k['sample']=='outside excl. Russia')]; print(kk.pivot(index='threshold',columns='pred',values='rho').round(3).assign(n=kk.groupby('threshold').n.first()).to_string())
    print(kk[kk.pred.isin(['b0','b1'])].pivot(index='threshold',columns='pred',values='p').round(3).to_string())
y=outs['all calls Mar-Jul']; out=y.index.difference(list(S|RUS)); ex=out[X.loc[out,'b0']<=-0.01]
d=pd.DataFrame({'name':P.loc[ex,'name'],'y':y[ex].round(2),'b0':X.loc[ex,'b0'].round(3),'b1':X.loc[ex,'b1'].round(3)}).sort_values('b0'); print(d.head(25).to_string())
