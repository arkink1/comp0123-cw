import sys,json; sys.path.append('/tmp/hz/work')
from score import *
S=set(P.index[P.gulf]); y=outcome(); out=y.index.difference(list(S)); exposed=out[X.loc[out,'b0_S0']<-0.03]
preds=['b0_S0','b1_S1','bet_S1','clo_S1','country_exposure','dist']
rows=[]
def add(name,yy):
    o=yy.index.difference(list(S)); e=yy.index.intersection(exposed)
    for c in preds:
        rows.append({'window':name,'pred':c,'all':score(X[c],yy)['rho'],'out':score(X[c],yy[o])['rho'],'exposed':score(X[c],yy[e])['rho'],'n_exp':len(e)})
add('Mar-Nov',y)
add('Mar-May (P1)',outcome('t',10,'25p1','26p1'))
add('Aug-Nov (P2)',outcome('t',10,'25p2','26p2'))
for mo in range(3,12): add(f'month {mo}',outcome('t',3,f'25m{mo}',f'26m{mo}'))
add('all calls',outcome('a',50))
add('placebo 2025 vs 2024',outcome('t',30,'24','25'))
# volume outcome: tanker import+export tonnes
v=pd.read_csv(f'{W}/pw_vol_monthly.csv'); v['pid']=v.portid.str.extract(r'^port(\d+)$')[0]; v=v.dropna(subset=['pid']); v['pid']=v.pid.astype(int)
v=v[v.month.between(3,11)]; v['tt']=v.s_import_tanker+v.s_export_tanker; v['all']=v.s_import+v.s_export
vt=v.pivot_table(index='pid',columns='year',values='tt',aggfunc='sum').fillna(0)
s=vt.index[vt[2025]>=1e5].intersection(pd.Index(list(G))); add('tanker tonnes',np.log((vt.loc[s,2026]+1e3)/(vt.loc[s,2025]+1e3)))
R=pd.DataFrame(rows); R.to_csv(f'{W}/out/robustness.csv',index=False)
print(R.pivot(index='window',columns='pred',values='exposed').round(2).to_string())
print(R.pivot(index='window',columns='pred',values='out').round(2).to_string())
# pipeline ports: observed tanker export tonnes
vx=v.pivot_table(index='pid',columns='year',values='s_export_tanker',aggfunc='sum')
for pid in [570,1408,362,561,988,518,1081,1091,526,744,743,1090]:
    print(pid,P.loc[pid,'short'],'export tanker t 2025',round(vx.loc[pid,2025]/1e6,2),'2026',round(vx.loc[pid,2026]/1e6,2),'Mt')
