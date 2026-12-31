import json, urllib.request, urllib.parse, pandas as pd, time, sys, os
from concurrent.futures import ThreadPoolExecutor
U="https://services9.arcgis.com/weJ1QsnbMYJlCHdG/arcgis/rest/services/Daily_Ports_Data/FeatureServer/0/query?"
stats=json.dumps([{"statisticType":"sum","onStatisticField":c,"outStatisticFieldName":"s_"+c} for c in ["portcalls","portcalls_tanker","portcalls_container","portcalls_dry_bulk"]])
def q(params):
    url=U+urllib.parse.urlencode(params)
    for k in range(5):
        try:
            with urllib.request.urlopen(url, timeout=200) as r: d=json.load(r)
            if 'error' in d: raise RuntimeError(d['error'])
            return d
        except Exception as e: print("retry",params.get('where'),params.get('resultOffset'),e,flush=True); time.sleep(10)
    raise RuntimeError("failed")
def month(ym):
    yr,mo=ym; fn=f"pw_m/{yr}_{mo:02d}.csv"
    if os.path.exists(fn): return
    out=[];off=0
    while True:
        d=q({"where":f"date >= DATE '{yr}-{mo:02d}-01' AND date < DATE '{yr+(mo==12)}-{mo%12+1:02d}-01'","outStatistics":stats,"groupByFieldsForStatistics":"portid","orderByFields":"portid","resultOffset":off,"resultRecordCount":1000,"f":"json"})
        out+=[f['attributes'] for f in d['features']]; off+=len(d['features'])
        if not d.get('exceededTransferLimit') or not d['features']: break
    df=pd.DataFrame(out); df['year']=yr; df['month']=mo; df.to_csv(fn,index=False); print("done",yr,mo,len(df),flush=True)
os.makedirs("pw_m",exist_ok=True)
jobs=[(y,m) for y in (2026,2025,2024) for m in range(1,13)]
with ThreadPoolExecutor(2) as ex: list(ex.map(month,jobs))
