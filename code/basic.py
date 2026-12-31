import sys; sys.path.append('/tmp/hz/work')
from common import *
import json, random, time
from networkx.algorithms import community as nxc
P=ports(); G=backbone(); N=G.number_of_nodes(); L=G.number_of_edges()
res={'N':N,'L':L,'density':2*L/(N*(N-1))}
deg=np.array([d for _,d in G.degree()]); st=np.array([d for _,d in G.degree(weight='weight')])
res.update(kmean=deg.mean(),kmax=int(deg.max()),smean=st.mean())
GC=G.subgraph(max(nx.connected_components(G),key=len)).copy()
res['gc_N']=GC.number_of_nodes(); res['ncomp']=nx.number_connected_components(G)
t=time.time(); res['aspl']=nx.average_shortest_path_length(GC); res['diam']=nx.diameter(GC); print('paths',time.time()-t)
res['C']=nx.average_clustering(G); res['C_w']=nx.average_clustering(G,weight=None)
res['r']=nx.degree_assortativity_coefficient(G)
# ER reference G(n,m), 10 realisations
er={'C':[],'r':[],'aspl':[]}
for s in range(10):
    E=nx.gnm_random_graph(N,L,seed=s); Ec=E.subgraph(max(nx.connected_components(E),key=len))
    er['C'].append(nx.average_clustering(E)); er['r'].append(nx.degree_assortativity_coefficient(E)); er['aspl'].append(nx.average_shortest_path_length(Ec))
res['ER']={k:[float(np.mean(v)),float(np.std(v))] for k,v in er.items()}
# rich club, normalised by link-pair rewiring (degree-preserving)
rc=nx.rich_club_coefficient(G,normalized=False)
rcr=[]
for s in range(10):
    R=G.copy(); nx.double_edge_swap(R,nswap=5*L,max_tries=100*L,seed=s); rcr.append(nx.rich_club_coefficient(R,normalized=False))
    if s==0: res['rewired_r']=nx.degree_assortativity_coefficient(R); res['rewired_C']=nx.average_clustering(R)
ks=sorted(rc); rho={k:rc[k]/np.mean([r[k] for r in rcr if k in r]) for k in ks if all(k in r for r in rcr) and np.mean([r[k] for r in rcr])>0}
knn=nx.average_degree_connectivity(G)
# communities (Louvain, weighted)
comms=nxc.louvain_communities(G,weight='weight',seed=1); Q=nxc.modularity(G,comms,weight='weight')
res['louvain_n']=len(comms); res['louvain_Q']=Q
gulf=set(P.index[P.gulf])&set(G); cg=[len(gulf&c) for c in comms]; i=int(np.argmax(cg)); cm=comms[i]
res['gulf_ports_in_backbone']=len(gulf); res['gulf_comm_size']=len(cm); res['gulf_in_that_comm']=cg[i]
res['gulf_comm_top']=[P.loc[n,'name'] for n in sorted(cm,key=lambda n:-G.degree(n,weight='weight'))[:12]]
# rich club membership: top-20 by degree
top=sorted(G,key=lambda n:-G.degree(n))[:20]; sub=G.subgraph(top)
res['top20']=[(P.loc[n,'name'],G.degree(n)) for n in top]; res['top20_density']=nx.density(sub)
res['top20_gulf']=[P.loc[n,'name'] for n in top if P.loc[n,'gulf']]
# spatial
lat=P.lat.to_dict(); lon=P.lon.to_dict()
ll=np.array([hav(lat[a],lon[a],lat[b],lon[b]) for a,b in G.edges()])
nodes=list(G); la=np.array([lat[n] for n in nodes]); lo=np.array([lon[n] for n in nodes])
iu=np.triu_indices(N,1); dall=hav(la[iu[0]],lo[iu[0]],la[iu[1]],lo[iu[1]])
bins=np.arange(0,20500,500); hl,_=np.histogram(ll,bins); ha,_=np.histogram(dall,bins)
res['linklen_median']=float(np.median(ll)); res['pairdist_median']=float(np.median(dall))
json.dump(res,open(f'{W}/out/basic.json','w'),indent=1,default=float)
pd.DataFrame({'k':list(rho),'rho':list(rho.values()),'phi':[rc[k] for k in rho]}).to_csv(f'{W}/out/richclub.csv',index=False)
pd.DataFrame({'k':list(knn),'knn':list(knn.values())}).sort_values('k').to_csv(f'{W}/out/knn.csv',index=False)
pd.DataFrame({'bin':bins[:-1],'links':hl,'pairs':ha}).to_csv(f'{W}/out/spatial.csv',index=False)
pd.DataFrame({'deg':deg,'strength':st}).to_csv(f'{W}/out/degree.csv',index=False)
pd.DataFrame([(n,i) for i,c in enumerate(comms) for n in c],columns=['pid','comm']).to_csv(f'{W}/out/louvain.csv',index=False)
print(json.dumps(res,indent=1,default=float))
