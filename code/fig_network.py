import sys; sys.path.append('/tmp/hz/work')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from common import *
B1,B2,B3,DG,LG,TX,RED='#257de0','#f47230','#00b894','#666666','#c2c2c2','#191919','#ec4647'
plt.rcParams.update({'font.size':9,'axes.edgecolor':'#c2c2c2','axes.linewidth':0.8,'axes.grid':False,'xtick.color':'#666666','ytick.color':'#666666','legend.frameon':False,'savefig.dpi':220,'font.family':'DejaVu Sans'})
P=ports(); G=backbone(); S=set(P.index[P.gulf]); L=pd.read_csv(f'{W}/out/louvain.csv').set_index('pid').comm
lon=P.lon.to_dict(); lat=P.lat.to_dict(); deg=dict(G.degree())
sizes=L.value_counts(); main=list(sizes.index[:4])
def cname(c):
    m=L[L==c].index; iso=P.loc[m,'iso3'].value_counts().index[:3].tolist()
    return iso
print({c:(sizes[c],cname(c)) for c in main})
# name communities by their dominant countries
names={}
for c in main:
    iso=set(cname(c))
    names[c]='Europe–Mediterranean' if iso&{'NOR','ITA','GBR','TUR','ESP'} else 'Asia–Indian Ocean' if iso&{'IDN','IND','MYS'} else 'Americas' if iso&{'USA','CAN','BRA'} else 'Japan–Australia'
style={'Europe–Mediterranean':(B1,'o'),'Asia–Indian Ocean':(B2,'o'),'Americas':(B3,'o'),'Japan–Australia':(DG,'^')}
def segs(edges):
    out=[]
    for u,v in edges:
        x1,y1,x2,y2=lon[u],lat[u],lon[v],lat[v]
        if abs(x1-x2)>180:
            if x1<x2: out+= [[(x1+360,y1),(x2,y2)],[(x1,y1),(x2-360,y2)]]
            else: out+= [[(x1-360,y1),(x2,y2)],[(x1,y1),(x2+360,y2)]]
        else: out.append([(x1,y1),(x2,y2)])
    return out
E=sorted(G.edges(data='weight'),key=lambda e:-e[2])
fig=plt.figure(figsize=(7.2,7.4)); ax=fig.add_axes([0.085,0.535,0.90,0.435]); bx=fig.add_axes([0.085,0.055,0.90,0.40])
top=[(u,v) for u,v,w in E[:2500]]
ax.add_collection(LineCollection(segs(top),colors='#9c9c9c',linewidths=0.25,alpha=0.35,zorder=1))
for c in main:
    col,mk=style[names[c]]; m=[n for n in L[L==c].index if n in G]
    ax.scatter([lon[n] for n in m],[lat[n] for n in m],s=[3+deg[n]*0.09 for n in m],color=col,marker=mk,edgecolor='white',linewidth=0.25,zorder=3,label=f'{names[c]} ({len(m)})')
oth=[n for n in G if L.get(n) not in main]; ax.scatter([lon[n] for n in oth],[lat[n] for n in oth],s=5,color=LG,zorder=2,label=f'other ({len(oth)})')
for n,(dx,dy) in {1201:(5,-10),1188:(6,-2),1114:(-50,8),1065:(6,4),664:(-58,4),815:(6,-2)}.items():
    if n in G: ax.annotate(P.loc[n,'short'].replace('Pusan','Busan').replace('-New Jersey',''),(lon[n],lat[n]),xytext=(dx,dy),textcoords='offset points',fontsize=7,color=TX,zorder=5)
ax.plot(HORMUZ[1],HORMUZ[0],marker='x',color=TX,ms=6,mew=1.5,zorder=6); ax.annotate('Hormuz',(HORMUZ[1],HORMUZ[0]),xytext=(-12,8),textcoords='offset points',fontsize=7.5)
ax.set_xlim(-170,180); ax.set_ylim(-58,74); ax.set_ylabel('latitude'); ax.legend(loc='lower left',fontsize=7.5,ncol=1,markerscale=1.2,handletextpad=0.3)
ax.set_title('(a) Port backbone: 1,039 ports, the 2,500 heaviest of 20,054 links, coloured by Louvain community',loc='left',fontsize=8.5)
# (b) zoom: links removed by the closure
x0,x1,y0,y1=28,128,-12,46
cross=[(u,v) for u,v,w in E if (u in S)!=(v in S)]; rest=[(u,v) for u,v in top[:1500] if (u in S)==(v in S)]
bx.add_collection(LineCollection(segs(rest),colors='#9c9c9c',linewidths=0.3,alpha=0.35,zorder=1))
bx.add_collection(LineCollection(segs(cross),colors=RED,linewidths=0.3,alpha=0.30,zorder=2))
o=[n for n in G if n not in S]; g=[n for n in G if n in S]
bx.scatter([lon[n] for n in o],[lat[n] for n in o],s=[3+deg[n]*0.09 for n in o],color='#9c9c9c',edgecolor='white',linewidth=0.25,zorder=3)
bx.scatter([lon[n] for n in g],[lat[n] for n in g],s=[6+deg[n]*0.09 for n in g],color=TX,edgecolor='white',linewidth=0.3,zorder=4)
for u,v in PIPE_SA[:1]+PIPE_AE: bx.plot([lon[u],lon[v]],[lat[u],lat[v]],color=B1,lw=1.8,ls=(0,(3,1.5)),zorder=5)
for n,t,(dx,dy) in ((570,'Yanbu',(-30,6)),(362,'Fujairah',(6,-9)),(1201,'Singapore',(5,-9)),(776,'Mumbai',(5,-3)),(540,'Kandla',(4,5))):
    if n in lon: bx.annotate(t,(lon[n],lat[n]),xytext=(dx,dy),textcoords='offset points',fontsize=7.5,color=TX,zorder=6)
bx.plot(HORMUZ[1],HORMUZ[0],marker='x',color=TX,ms=7,mew=1.6,zorder=7)
bx.set_xlim(x0,x1); bx.set_ylim(y0,y1); bx.set_xlabel('longitude'); bx.set_ylabel('latitude')
h=[Line2D([],[],color=RED,lw=1.2,label=f'links removed by the closure ({len(cross):,})'),Line2D([],[],color='#9c9c9c',lw=1.2,label='links kept (heaviest shown)'),
   Line2D([],[],color=B1,lw=1.8,ls=(0,(3,1.5)),label='bypass pipelines (scenario S1)'),Line2D([],[],marker='o',color='w',markerfacecolor=TX,markersize=6,label=f'Gulf ports ({len(g)})')]
bx.legend(handles=h,loc='lower left',fontsize=7.5)
bx.set_title('(b) The closure: every link between a Gulf port and a port outside the strait is removed',loc='left',fontsize=8.5)
fig.savefig(f'{W}/fig/fig0_network.pdf'); fig.savefig(f'{W}/fig/fig0_network.png'); print('cross',len(cross))
