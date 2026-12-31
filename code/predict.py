"""Closure scenarios and predictors. Usage: functions imported by score.py"""
import sys; sys.path.append('/tmp/hz/work')
from common import *
P=ports()
def gulf_set(): return set(P.index[P.gulf])

def flow_model(F, cut_set, pipes=False, alpha=0.0, col='q'):
    """F: directed flows (a,b,col). cut_set: ports cut off. Returns relative change in throughput per port.
    alpha: share of each outside port's lost flow that is replaced by its remaining neighbours, in proportion to link weight."""
    a=F.a.values; b=F.b.values; w=F[col].values.astype(float)
    ina=np.isin(a,list(cut_set)); inb=np.isin(b,list(cut_set)); cut=ina^inb
    ids=np.union1d(a,b); idx={p:i for i,p in enumerate(ids)}; n=len(ids)
    ai=np.array([idx[x] for x in a]); bi=np.array([idx[x] for x in b])
    before=np.bincount(ai,w,n)+np.bincount(bi,w,n)
    keep=w*(~cut)
    after=np.bincount(ai,keep,n)+np.bincount(bi,keep,n)
    if pipes:
        we=F['qe'].values.astype(float)
        for iso,tgt,cap in (('SAU',570,CAP_SA),('ARE',362,CAP_AE)):
            src=set(P.index[P.gulf&(P.iso3==iso)])
            sel=cut&np.isin(a,list(src))   # energy exports from that country's Gulf ports to outside
            tot=we[sel].sum(); f=min(1.0,cap/tot) if tot>0 else 0
            r=we[sel]*f
            if tgt in idx:
                after[idx[tgt]]+=r.sum()          # pipeline port loads the rerouted cargo
                np.add.at(after,bi[sel],r)        # destinations keep that part of their imports
    if alpha>0:
        lost_in=np.bincount(bi,w*cut,n); lost_out=np.bincount(ai,w*cut,n)
        lost_in[[idx[x] for x in cut_set if x in idx]]=0; lost_out[[idx[x] for x in cut_set if x in idx]]=0
        # replace lost imports of b from b's remaining suppliers a, prop. to keep weight
        sin=np.bincount(bi,keep,n); sout=np.bincount(ai,keep,n)
        with np.errstate(divide='ignore',invalid='ignore'):
            gi=np.where(sin[bi]>0, alpha*lost_in[bi]*keep/sin[bi],0)   # extra flow on a->b
            go=np.where(sout[ai]>0, alpha*lost_out[ai]*keep/sout[ai],0)
        extra=gi+go
        after+=np.bincount(ai,extra,n)+np.bincount(bi,extra,n)
    with np.errstate(divide='ignore',invalid='ignore'):
        rel=np.where(before>0,after/before-1,np.nan)
    return pd.Series(rel,index=ids)

def cut_graph(G, cut_set, pipes=False):
    H=G.copy()
    H.remove_edges_from([(u,v) for u,v in G.edges() if (u in cut_set)!=(v in cut_set)])
    if pipes:
        for u,v in PIPE_SA+PIPE_AE:
            if u in H and v in H: H.add_edge(u,v,weight=1.0)
    return H

def betw(G,k=None,seed=0):
    return pd.Series(nx.betweenness_centrality(G,k=k,seed=seed,normalized=True))

def eff_digraph(G,F):
    """Directed backbone with effective distance d_ab = 1 - ln p_ab, p_ab = q_ab / out-strength of a (lecture 17)."""
    E=set(G.edges())|{(v,u) for u,v in G.edges()}
    f=F[[ (x,y) in E for x,y in zip(F.a,F.b)]] if len(F)<5e4 else F.merge(pd.DataFrame(list(E),columns=['a','b']),on=['a','b'])
    s=f.groupby('a').q.sum(); p=f.q/f.a.map(s)
    D=nx.DiGraph(); D.add_weighted_edges_from(zip(f.a,f.b,1-np.log(p.values)),weight='d')
    D.add_nodes_from(G)
    return D

def dbetw(G,cut_set,pipes,k=None):
    b0=betw(G,k); b1=betw(cut_graph(G,cut_set,pipes),k)
    return (b1-b0).reindex(b0.index)

def dbetw_eff(G,F,cut_set,pipes,k=None):
    D0=eff_digraph(G,F); H=cut_graph(G,cut_set,pipes)
    D1=D0.copy(); D1.remove_edges_from([(u,v) for u,v in D0.edges() if not H.has_edge(u,v)])
    if pipes:
        for u,v in PIPE_SA+PIPE_AE: D1.add_edge(u,v,d=1.0); D1.add_edge(v,u,d=1.0)
    b0=pd.Series(nx.betweenness_centrality(D0,k=k,weight='d',seed=0)); b1=pd.Series(nx.betweenness_centrality(D1,k=k,weight='d',seed=0))
    return (b1-b0).reindex(b0.index)

def dclose(G,cut_set,pipes):
    c0=pd.Series(nx.closeness_centrality(G)); c1=pd.Series(nx.closeness_centrality(cut_graph(G,cut_set,pipes)))
    return (c1-c0)

def baselines():
    z=pd.read_csv('/tmp/hz/zen/chokepoint_systemic_trade_risk.csv'); h=z[z.canal=='Strait of Hormuz']
    ce=(h.set_index('iso3').q_canal/h.set_index('iso3').q)
    b=pd.DataFrame(index=P.index)
    b['dist']=np.log(P.d_hormuz)
    b['country_exposure']=-P.iso3.map(ce).fillna(0)     # Verschuur et al. 2025: country trade share via Hormuz
    b['size']=np.log1p(P.throughput.fillna(0))
    return b
