import sys; sys.path.append('/tmp/hz/work')
from common import *
from scipy.stats import spearmanr
P=ports(); O=pd.read_csv(f'{W}/out/observed.csv',index_col=0); X=pd.read_csv(f'{W}/out/predictions.csv',index_col=0)
G=backbone()
def outcome(kind='t',mn=30,a='25',b='26'):
    base=O[f'{kind}{a}']; post=O[f'{kind}{b}']
    s=O.index[(base>=mn)].intersection(pd.Index(list(G)))
    return np.log((post[s]+1)/(base[s]+1))
def score(x,y,nperm=0,rng=np.random.default_rng(0)):
    d=pd.concat([x,y],axis=1,keys=['x','y']).dropna()
    r=spearmanr(d.x,d.y).statistic
    res={'n':len(d),'rho':r}
    if nperm:
        perm=np.array([spearmanr(d.x,rng.permutation(d.y.values)).statistic for _ in range(nperm)])
        res['p']=(np.sum(np.abs(perm)>=abs(r))+1)/(nperm+1)
    return res
def top_precision(x,y,k=20):
    d=pd.concat([x,y],axis=1,keys=['x','y']).dropna()
    return len(set(d.x.nlargest(k).index)&set(d.y.nlargest(k).index))/k
if __name__=='__main__':
    y=outcome(); ya=outcome('a',50); yp=outcome('t',30,'24','25')
    gulf=set(P.index[P.gulf]); out=y.index.difference(list(gulf))
    rows=[]
    for c in X.columns:
        x=X[c]
        r=dict(pred=c, **{f'all_{k}':v for k,v in score(x,y,1000).items()},
               **{f'out_{k}':v for k,v in score(x,y[out],1000).items()},
               lose=score(x,y[out][y[out]<0])['rho'], gain=score(x,y[out][y[out]>0])['rho'],
               top20=top_precision(x[out],y[out]), allcalls_out=score(x,ya[ya.index.difference(list(gulf))])['rho'],
               placebo_out=score(x,yp[yp.index.difference(list(gulf))])['rho'])
        rows.append(r)
    T=pd.DataFrame(rows); T.to_csv(f'{W}/out/scores.csv',index=False)
    pd.set_option('display.width',250); print(T.round(3).to_string())
    print('sample', len(y), 'gulf in sample', len(set(y.index)&gulf), 'median y gulf', y[list(set(y.index)&gulf)].median(), 'outside', y[out].median())
