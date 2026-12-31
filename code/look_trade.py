import pandas as pd, sys
D=sys.argv[1]
t=pd.read_csv(f"{D}/Port_to_port_network/port_trade_network.csv",usecols=['from_id','to_id','flow','iso3_O','iso3_D','q_sea_flow','v_sea_flow','Industries','id'])
print(t.shape); print(t.flow.value_counts()); print(t.groupby('flow').q_sea_flow.sum()/1e9)
print(t[t.flow!='port_export'].head(5))
print("ports", t.id.nunique(), "ODI", t.groupby(['iso3_O','iso3_D','Industries']).ngroups)
t.to_parquet('/tmp/hz/work/ptn.parquet')
