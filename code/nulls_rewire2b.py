"""Graph-randomisation nulls without the length constraint:
 'deg' = link-pair rewiring preserving degrees (Zhou & Mondragon 2007, algorithm 1, maximal random case)
 'rc'  = link-pair rewiring preserving degrees AND the rich-club coefficient phi(k) for all k (algorithm 2):
         a pair of links that is not assortatively wired is switched between the neutral and disassortative wiring."""
import sys,time,json; sys.path.append('/tmp/hz/work')
from score import *
from predict import flow_model, dbetw, gulf_set
S=gulf_set(); y=outcome(); out=y.index.difference(list(S)); exposed=out[X.loc[out,'b0_S0']<=-0.03]
def sc(pred): return dict(all=score(pred,y)['rho'], out=score(pred,y[out])['rho'], exposed=score(pred,y[exposed])['rho'])
def bbflows(H):
    e=np.array([(u,v,d['weight']) for u,v,d in H.edges(data=True)])
    return pd.DataFrame({'a':np.r_[e[:,0],e[:,1]].astype(int),'b':np.r_[e[:,1],e[:,0]].astype(int),'q':np.r_[e[:,2],e[:,2]]/2,'qe':np.r_[e[:,2],e[:,2]]/2})
DEG=dict(G.degree())
def rewire(G,nswap,mode,seed):
    r=np.random.default_rng(seed); H=G.copy(); E=[tuple(e) for e in H.edges()]; done=0; tries=0
    while done<nswap and tries<100*nswap:
        tries+=1; i,j=r.integers(len(E),size=2); a,b=E[i]; c,d=E[j]
        if len({a,b,c,d})<4: continue
        if mode=='deg':
            if r.random()<.5: c,d=d,c
            n1,n2=(a,d),(c,b)
        else:
            s=sorted([a,b,c,d],key=lambda n:(-DEG[n],n)); pos={n:k for k,n in enumerate(s)}
            cur={frozenset((pos[a],pos[b])),frozenset((pos[c],pos[d]))}
            if cur=={frozenset((0,1)),frozenset((2,3))}: continue          # assortatively wired: leave
            if cur=={frozenset((0,2)),frozenset((1,3))}: n1,n2=(s[0],s[3]),(s[1],s[2])   # neutral -> disassortative
            else: n1,n2=(s[0],s[2]),(s[1],s[3])                                           # disassortative -> neutral
        if H.has_edge(*n1) or H.has_edge(*n2): continue
        w1,w2=H[a][b]['weight'],H[c][d]['weight']
        H.remove_edge(a,b); H.remove_edge(c,d); H.add_edge(*n1,weight=w1); H.add_edge(*n2,weight=w2)
        E[i]=n1; E[j]=n2; done+=1
    return H,done
rc0=nx.rich_club_coefficient(G,normalized=False); rows=[]
for mode in ('rc',):
    for s in range(10,50):
        t=time.time(); H,done=rewire(G,3*G.number_of_edges(),mode,s); Fh=bbflows(H)
        rc=nx.rich_club_coefficient(H,normalized=False)
        r={'mode':mode,'seed':s,'swaps':done,'r_assort':nx.degree_assortativity_coefficient(H),'C':nx.average_clustering(H),
           'rc_maxdiff':max(abs(rc[k]-rc0[k]) for k in rc0),'deg_same':dict(H.degree())==DEG,
           'gulf_cross_links':sum((u in S)!=(v in S) for u,v in H.edges())}
        for k,f in (('b1',lambda:flow_model(Fh,S,False,1)),('b0',lambda:flow_model(Fh,S,False,0)),('bet',lambda:dbetw(H,S,False))):
            for kk,v in sc(f()).items(): r[f'{k}_{kk}']=v
        rows.append(r); print({k:(round(float(v),3) if not isinstance(v,(str,bool)) else v) for k,v in r.items()},round(time.time()-t,1),flush=True)
        pd.DataFrame(rows).to_csv(f'{W}/out/null_rewired2_rc_more.csv',index=False)
print('real gulf cross links',sum((u in S)!=(v in S) for u,v in G.edges()))
