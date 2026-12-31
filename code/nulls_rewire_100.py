"""100 rewired networks per null (run: python3 nulls_rewire_100.py MODE, MODE in deg|rc|len).
 deg = link-pair rewiring preserving degrees; rc = preserving degrees and rich-club coefficient phi(k) (Zhou & Mondragon 2007);
 len = preserving degrees and link lengths (new links within 25% of the old lengths).
 3 accepted swaps per link; weights travel with links; flow models on backbone flows; exposed set = the real Hormuz one.
 Also reports the share of original links that survive (edge overlap)."""
import sys,time,math; sys.path.append('/tmp/hz/work')
from score import *
from predict import flow_model, gulf_set
mode=sys.argv[1]; N=int(sys.argv[2]) if len(sys.argv)>2 else 100
S0=int(sys.argv[3]) if len(sys.argv)>3 else 0; SPL=int(sys.argv[4]) if len(sys.argv)>4 else 3; TAG=sys.argv[5] if len(sys.argv)>5 else ''
S=gulf_set(); y=outcome(); out=y.index.difference(list(S)); exposed=out[X.loc[out,'b0_S0']<=-0.03]
def sc(pred): return dict(all=score(pred,y)['rho'], out=score(pred,y[out])['rho'], exposed=score(pred,y[exposed])['rho'])
def bbflows(H):
    e=np.array([(u,v,d['weight']) for u,v,d in H.edges(data=True)])
    return pd.DataFrame({'a':np.r_[e[:,0],e[:,1]].astype(int),'b':np.r_[e[:,1],e[:,0]].astype(int),'q':np.r_[e[:,2],e[:,2]]/2,'qe':np.r_[e[:,2],e[:,2]]/2})
DEG=dict(G.degree()); LAT=P.lat.to_dict(); LON=P.lon.to_dict()
def length(u,v):
    p1,p2=math.radians(LAT[u]),math.radians(LAT[v]); dl=math.radians(LON[v]-LON[u])
    h=math.sin((p2-p1)/2)**2+math.cos(p1)*math.cos(p2)*math.sin(dl/2)**2
    return 12742*math.asin(math.sqrt(min(1,h)))
def rewire(G,nswap,mode,seed,tol=0.25):
    r=np.random.default_rng(seed); H=G.copy(); E=[tuple(e) for e in H.edges()]; done=0; tries=0
    while done<nswap and tries<400*nswap:
        tries+=1; i,j=r.integers(len(E),size=2); a,b=E[i]; c,d=E[j]
        if len({a,b,c,d})<4: continue
        if mode in ('deg','len'):
            if r.random()<.5: c,d=d,c
            n1,n2=(a,d),(c,b)
            if mode=='len':
                l1,l2=length(a,b),length(c,d); m1,m2=length(a,d),length(c,b)
                if abs(m1-l1)>tol*max(l1,200) or abs(m2-l2)>tol*max(l2,200): continue
        else:
            s=sorted([a,b,c,d],key=lambda n:(-DEG[n],n)); pos={n:k for k,n in enumerate(s)}
            cur={frozenset((pos[a],pos[b])),frozenset((pos[c],pos[d]))}
            if cur=={frozenset((0,1)),frozenset((2,3))}: continue
            if cur=={frozenset((0,2)),frozenset((1,3))}: n1,n2=(s[0],s[3]),(s[1],s[2])
            else: n1,n2=(s[0],s[2]),(s[1],s[3])
        if H.has_edge(*n1) or H.has_edge(*n2): continue
        w1,w2=H[a][b]['weight'],H[c][d]['weight']
        H.remove_edge(a,b); H.remove_edge(c,d); H.add_edge(*n1,weight=w1); H.add_edge(*n2,weight=w2)
        E[i]=n1; E[j]=n2; done+=1
    return H,done
E0={frozenset(e) for e in G.edges()}; rows=[]
Fb=bbflows(G); base={'b1':sc(flow_model(Fb,S,False,1))['exposed'],'b0':sc(flow_model(Fb,S,False,0))['exposed']}; print('base',base,flush=True)
for s in range(S0,N):
    t=time.time(); H,done=rewire(G,SPL*G.number_of_edges(),mode,s); Fh=bbflows(H)
    r={'mode':mode,'seed':s,'swaps':done,'overlap':len(E0&{frozenset(e) for e in H.edges()})/len(E0),'deg_same':dict(H.degree())==DEG,
       'gulf_cross_links':sum((u in S)!=(v in S) for u,v in H.edges()),'real_b1':base['b1'],'real_b0':base['b0']}
    for k,al in (('b1',1),('b0',0)):
        for kk,v in sc(flow_model(Fh,S,False,al)).items(): r[f'{k}_{kk}']=v
    rows.append(r); pd.DataFrame(rows).to_csv(f'{W}/out/null_rewired100_{mode}{TAG}.csv',index=False)
    print(mode,s,round(r['b1_exposed'],3),round(r['b0_exposed'],3),round(r['overlap'],3),round(time.time()-t,1),flush=True)
