"""Reconstruct a port-to-port freight network from Verschuur et al. (2022) port_trade_network.csv.
For each origin-destination country pair (O,D): export ports in O, import ports in D, transhipment ports T.
Share tau = min(1, sum_T/Q) of the flow goes via one hub (e->t->i), the rest direct (e->i);
ports are paired in proportion to their flows (independence assumption)."""
import pandas as pd, numpy as np, sys
t=pd.read_parquet('/tmp/hz/work/ptn.parquet')
t['energy']=t.Industries.isin([3,7])
t['q_en']=np.where(t.energy,t.q_sea_flow,0.0)
g=t.groupby(['iso3_O','iso3_D','flow','id'],as_index=False)[['q_sea_flow','q_en']].sum()
parts=[]; buf=[]
def flush():
    global buf
    if buf:
        df=pd.DataFrame(np.concatenate(buf),columns=['a','b','q','qe'])
        parts.append(df.groupby(['a','b'],as_index=False).sum()); buf=[]
pid=lambda s: s.str.replace('port','').astype(int)
g['pid']=pid(g['id'])
n=0
for (o,d),grp in g.groupby(['iso3_O','iso3_D'],sort=False):
    E=grp[grp.flow=='port_export']; I=grp[grp.flow=='port_import']; T=grp[grp.flow=='port_trans']
    if len(E)==0 or len(I)==0: continue
    for col,k in (('q_sea_flow',2),('q_en',3)):
        pass
    qe,qi,qt=E.q_sea_flow.values,I.q_sea_flow.values,T.q_sea_flow.values
    ee,ie,te=E.q_en.values,I.q_en.values,T.q_en.values
    Q=qe.sum(); Qe=ee.sum()
    tau=min(1.0,qt.sum()/Q) if Q>0 else 0; taue=min(1.0,te.sum()/Qe) if Qe>0 else 0
    rows=[]
    # direct e->i
    A,Bi=np.meshgrid(E.pid.values,I.pid.values,indexing='ij')
    w=(1-tau)*np.outer(qe,qi)/Q if Q>0 else np.zeros(A.shape)
    we=(1-taue)*np.outer(ee,ie)/Qe if Qe>0 else np.zeros(A.shape)
    rows.append(np.column_stack([A.ravel(),Bi.ravel(),w.ravel(),we.ravel()]))
    if len(T):
        st=qt.sum(); ste=te.sum()
        A,Bt=np.meshgrid(E.pid.values,T.pid.values,indexing='ij')
        w=tau*np.outer(qe,qt)/st if st>0 else np.zeros(A.shape); we=taue*np.outer(ee,te)/ste if ste>0 else np.zeros(A.shape)
        rows.append(np.column_stack([A.ravel(),Bt.ravel(),w.ravel(),we.ravel()]))
        A,Bi=np.meshgrid(T.pid.values,I.pid.values,indexing='ij')
        w=tau*np.outer(qt,qi)/st if st>0 else np.zeros(A.shape); we=taue*np.outer(te,ie)/ste if ste>0 else np.zeros(A.shape)
        rows.append(np.column_stack([A.ravel(),Bi.ravel(),w.ravel(),we.ravel()]))
    buf.extend(rows); n+=sum(len(r) for r in rows)
    if n>3_000_000: flush(); n=0
flush()
p=pd.concat(parts).groupby(['a','b'],as_index=False).sum()
p=p[p.a!=p.b]; p[['a','b']]=p[['a','b']].astype(int)
p.to_parquet('/tmp/hz/work/p2p_directed.parquet')
print(p.shape, p.q.sum()/1e9, p.qe.sum()/1e9, p.a.nunique(), p.b.nunique())
