import sys; sys.path.append('/tmp/hz/work')
from common import *
m=pd.read_csv(f'{W}/pw_monthly.csv'); m['pid']=m.portid.str.extract(r'^port(\d+)$')[0]
m=m.dropna(subset=['pid']); m['pid']=m.pid.astype(int)
def per(y,months,col): return m[(m.year==y)&m.month.isin(months)].groupby('pid')[col].sum()
MN=range(3,12); P1=range(3,6); P2=range(8,12)
o=pd.DataFrame({
 't25':per(2025,MN,'s_portcalls_tanker'),'t26':per(2026,MN,'s_portcalls_tanker'),'t24':per(2024,MN,'s_portcalls_tanker'),
 'a25':per(2025,MN,'s_portcalls'),'a26':per(2026,MN,'s_portcalls'),'a24':per(2024,MN,'s_portcalls'),
 't25p1':per(2025,P1,'s_portcalls_tanker'),'t26p1':per(2026,P1,'s_portcalls_tanker'),
 't25p2':per(2025,P2,'s_portcalls_tanker'),'t26p2':per(2026,P2,'s_portcalls_tanker')}).fillna(0)
for mo in MN:
    o[f't25m{mo}']=per(2025,[mo],'s_portcalls_tanker'); o[f't26m{mo}']=per(2026,[mo],'s_portcalls_tanker')
o=o.fillna(0)
P=ports(); pw=pd.read_csv(f'{W}/pw_ports.csv'); pw['pid']=pw.portid.str.extract(r'^port(\d+)$')[0]
pw=pw.dropna(subset=['pid']); pw['pid']=pw.pid.astype(int); pw=pw.set_index('pid')
common=P.index.intersection(pw.index)
same_iso=(P.loc[common,'iso3']==pw.loc[common,'ISO3']).mean()
dist=hav(P.loc[common,'lat'],P.loc[common,'lon'],pw.loc[common,'lat'],pw.loc[common,'lon'])
G=backbone(); bb=pd.Index(sorted(G))
tot=m[(m.year==2025)&m.month.isin(MN)].s_portcalls.sum(); tott=m[(m.year==2025)&m.month.isin(MN)].s_portcalls_tanker.sum()
print(f"IDs in both: {len(common)} of {len(P)} Verschuur ports; same ISO3 {same_iso:.3f}; median coord gap {np.median(dist):.2f} km; >20km: {(dist>20).sum()}")
print(f"backbone ports with PortWatch data: {len(bb.intersection(o.index))} of {len(bb)}; share of 2025 calls {o.loc[bb.intersection(o.index),'a25'].sum()/tot:.3f}, tanker {o.loc[bb.intersection(o.index),'t25'].sum()/tott:.3f}")
o.to_csv(f'{W}/out/observed.csv')
