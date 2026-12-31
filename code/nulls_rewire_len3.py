import sys,time,json; sys.path.append('/tmp/hz/work')
from score import *
from predict import flow_model, dbetw, gulf_set
rng=np.random.default_rng(42)
F=flows(); S=gulf_set(); y=outcome(); out=y.index.difference(list(S))
exposed=out[X.loc[out,'b0_S0']<-0.03]
def sc(pred): return dict(all=score(pred,y)['rho'], out=score(pred,y[out])['rho'], exposed=score(pred,y[exposed])['rho'])
R={'hormuz':{'b0':sc(X.b0_S0),'b1':sc(X.b1_S0)}}
R=json.load(open(f'{W}/out/nulls_i.json'))
# (ii) length-constrained link-pair rewiring (weights travel with links); flows on backbone only
def bbflows(H):
    e=np.array([(u,v,d['weight']) for u,v,d in H.edges(data=True)])
    return pd.DataFrame({'a':np.r_[e[:,0],e[:,1]].astype(int),'b':np.r_[e[:,1],e[:,0]].astype(int),'q':np.r_[e[:,2],e[:,2]]/2,'qe':np.r_[e[:,2],e[:,2]]/2})
LAT=P.lat.to_dict(); LON=P.lon.to_dict()
import math
def length(u,v):
    p1,p2=math.radians(LAT[u]),math.radians(LAT[v]); dl=math.radians(LON[v]-LON[u])
    h=math.sin((p2-p1)/2)**2+math.cos(p1)*math.cos(p2)*math.sin(dl/2)**2
    return 12742*math.asin(math.sqrt(min(1,h)))
def rewire(G,nswap,tol=0.25,seed=0):
    r=np.random.default_rng(seed); H=G.copy(); E=list(H.edges()); done=0; tries=0
    while done<nswap and tries<400*nswap:
        tries+=1; i,j=r.integers(len(E),size=2); a,b=E[i]; c,d=E[j]
        if r.random()<.5: c,d=d,c
        if len({a,b,c,d})<4 or H.has_edge(a,d) or H.has_edge(c,b): continue
        l1,l2=length(a,b),length(c,d); n1,n2=length(a,d),length(c,b)
        if abs(n1-l1)>tol*max(l1,200) or abs(n2-l2)>tol*max(l2,200): continue
        w1,w2=H[a][b]['weight'],H[c][d]['weight']
        H.remove_edge(a,b); H.remove_edge(c,d); H.add_edge(a,d,weight=w1); H.add_edge(c,b,weight=w2)
        E[i]=(a,d); E[j]=(c,b); done+=1
    return H,done,tries
Fb=bbflows(G)
base={'b1':sc(flow_model(Fb,S,False,1)),'b0':sc(flow_model(Fb,S,False,0)),'bet':sc(dbetw(G,S,False))}
rw=[]
for s in range(10):
    t=time.time(); H,done,tries=rewire(G,3*G.number_of_edges(),seed=s); Fh=bbflows(H)
    r={'seed':s,'swaps':done,'tries':tries,'r_assort':nx.degree_assortativity_coefficient(H),'C':nx.average_clustering(H)}
    for k,f in (('b1',lambda:flow_model(Fh,S,False,1)),('b0',lambda:flow_model(Fh,S,False,0)),('bet',lambda:dbetw(H,S,False))):
        for kk,v in sc(f()).items(): r[f'{k}_{kk}']=v
    rw.append(r); print(r, round(time.time()-t,1),flush=True)
rw=pd.DataFrame(rw); rw.to_csv(f'{W}/out/null_rewired_len3.csv',index=False)
json.dump({'nulls_i':R,'rewire_base':base},open(f'{W}/out/nulls_len3.json','w'),indent=1,default=float)
print('BASE (backbone flows)',base)
print(rw.describe().T[['mean','std']])
