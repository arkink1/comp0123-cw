import pandas as pd, numpy as np, networkx as nx
D="/tmp/hz/mend/Global port supply-chains"
W="/tmp/hz/work"
THR=1e5   # backbone threshold, tonnes per year
HORMUZ=(26.57,56.25)
def hav(lat1,lon1,lat2,lon2):
    lat1,lon1,lat2,lon2=map(np.radians,(lat1,lon1,lat2,lon2))
    a=np.sin((lat2-lat1)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin((lon2-lon1)/2)**2
    return 2*6371*np.arcsin(np.sqrt(a))
def ports():
    import geopandas as gpd, os
    fn=f"{W}/ports_all.csv"
    if not os.path.exists(fn):
        n=gpd.read_file(f"{D}/Network/nodes_maritime.gpkg"); n=n[n.infra=='port'].copy()
        n['lat']=n.geometry.y; n['lon']=n.geometry.x
        w=pd.read_csv(f"{D}/Port_statistics/port_locations_weight.csv")[['id','throughput']]
        n=n.merge(w,on='id',how='left')[['id','name','iso3','lat','lon','throughput']]; n.to_csv(fn,index=False)
    p=pd.read_csv(fn); p['name']=p.name.fillna(p.id)
    p['pid']=p.id.str.replace('port','').astype(int)
    p['gulf']=(p.lon>47.5)&(p.lon<56.3)&(p.lat>23.5)&(p.lat<31)
    p['d_hormuz']=hav(p.lat,p.lon,*HORMUZ)
    p['short']=p.name.str.split('_').str[0]
    return p.set_index('pid')
def flows():  # directed full flow matrix
    return pd.read_parquet(f"{W}/p2p_directed.parquet")
def backbone(thr=THR):
    u=pd.read_parquet(f"{W}/p2p_undirected.parquet"); u=u[u.q>=thr]
    G=nx.Graph(); G.add_weighted_edges_from(zip(u.x,u.y,u.q))
    return G
PIPE_SA=[(1091,570),(526,570)]   # Ras Tanura, Ju'aymah -> Yanbu (King Fahd)  East-West pipeline
PIPE_AE=[(512,362)]              # Jebel Dhanna/Ruwais -> Fujairah  (Habshan-Fujairah pipeline)
CAP_SA=5.0*49.8e6; CAP_AE=1.5*49.8e6   # tonnes/yr (1 mb/d ~ 49.8 Mt/yr)
