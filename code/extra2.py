"""Reviewer checks: earlier-trend control, energy-layer predictors, scenario x model table, country-clustered inference,
degree-distribution tail, degree vs size."""
import sys,json,glob; sys.path.append('/tmp/hz/work')
from extra import *            # yc, yt, perm_p, boot, partial, X, P, S, G, O, v, tonnes
from predict import flow_model
F=flows(); res={}
def expo(y): out=y.index.difference(list(S)); return out, out[X.loc[out,'b0_S0']<=-0.03]
# 1. earlier trend (calls): previous-year change, difference-in-differences, two-year baseline
yprev=np.log((O.t25+1)/(O.t24+1)); ybase2=np.log((O.t26+1)/((O.t25+O.t24)/2+1))
out,ex=expo(yc); rows=[]
for p in ('b0_S0','b1_S1','country_exposure','dist'):
    r0=perm_p(X[p],yc[ex],5000); rpl=perm_p(X[p],yprev[ex],5000)
    rp=partial(X[p],yc[ex],[yprev]); rdd=perm_p(X[p],(yc-yprev)[ex],5000); rb=perm_p(X[p],ybase2[ex],5000)
    rp2=partial(X[p],yc[ex],[yprev,X['size'],X['dist']]) if p!='dist' else (np.nan,np.nan)
    rows.append(dict(pred=p,rho=r0[1],p=r0[2],placebo_2425=rpl[1],p_placebo=rpl[2],partial_prev=rp[0],p_partial=rp[1],did=rdd[1],p_did=rdd[2],base2=rb[1],p_base2=rb[2],partial_prev_size_dist=rp2[0],p_ppsd=rp2[1]))
T1=pd.DataFrame(rows); T1.to_csv(f'{W}/out/pretrend.csv',index=False); print(T1.round(3).to_string())
print('corr(y, yprev) exposed',spearmanr(yc[ex],yprev[ex]).statistic,'all outside',spearmanr(yc[out],yprev[out]).statistic)
# tonnes with 2024 if available
fs=glob.glob(f'{W}/pw_v/2024_*.csv')
if len(fs)>=9:
    v24=pd.concat([pd.read_csv(f) for f in fs]); v24['pid']=v24.portid.str.extract(r'^port(\d+)$')[0]; v24=v24.dropna(subset=['pid']); v24['pid']=v24.pid.astype(int)
    t24=(v24.s_import_tanker+v24.s_export_tanker).groupby(v24.pid).sum()
    k=v[v.month.isin(range(3,12))]; tt=(k.s_import_tanker+k.s_export_tanker).groupby([k.pid,k.year]).sum().unstack().fillna(0)
    ytprev=np.log((tt[2025]+1e3)/(t24.reindex(tt.index).fillna(0)+1e3)); outt,ext=expo(yt); rows=[]
    for p in ('b0_S0','b1_S1'):
        r0=perm_p(X[p],yt[ext],5000); rpl=perm_p(X[p],ytprev[ext],5000); rp=partial(X[p],yt[ext],[ytprev]); rdd=perm_p(X[p],(yt-ytprev)[ext],5000)
        rows.append(dict(pred=p,rho=r0[1],p=r0[2],placebo_2425=rpl[1],p_placebo=rpl[2],partial_prev=rp[0],p_partial=rp[1],did=rdd[1],p_did=rdd[2]))
    T1t=pd.DataFrame(rows); T1t.to_csv(f'{W}/out/pretrend_tonnes.csv',index=False); print('TONNES\n',T1t.round(3).to_string())
# 2+3. scenario x model, all cargo and energy layer
E={'b0e_S0':flow_model(F,S,False,0,col='qe'),'b0e_S1':flow_model(F,S,True,0,col='qe'),'b1e_S0':flow_model(F,S,False,1,col='qe'),'b1e_S1':flow_model(F,S,True,1,col='qe')}
for k,s in E.items(): X[k]=s
rows=[]
for name,y in (('calls',yc),('tonnes',yt)):
    out,ex=expo(y); exe=out[X.loc[out,'b0e_S0']<=-0.03]
    for p in ('b0_S0','b0_S1','b1_S0','b1_S1','b0e_S0','b0e_S1','b1e_S0','b1e_S1'):
        a=perm_p(X[p],y[out],2000); b=perm_p(X[p],y[ex],5000); c=perm_p(X[p],y[exe],5000)
        rows.append(dict(outcome=name,pred=p,rho_out=a[1],rho_exp=b[1],p_exp=b[2],n_exp=b[0],rho_exp_energy_set=c[1],p_exp_e=c[2],n_exp_e=c[0]))
T2=pd.DataFrame(rows); T2.to_csv(f'{W}/out/scenario_model.csv',index=False); print(T2.round(3).to_string())
# 4. country-clustered inference for b1 and b0 on exposed ports
rng2=np.random.default_rng(11); rows=[]
for name,y in (('calls',yc),('tonnes',yt)):
    out,ex=expo(y); iso=P.loc[ex,'iso3']; cs=iso.unique(); grp={c:ex[iso==c] for c in cs}
    for p in ('b1_S1','b0_S0'):
        bs=[]
        for _ in range(4000):
            idx=np.concatenate([grp[c] for c in rng2.choice(cs,len(cs))]); bs.append(spearmanr(X.loc[idx,p],y[idx]).statistic)
        lo,hi=np.percentile(bs,[2.5,97.5])
        # country-level: aggregate exposed ports by country
        d=pd.DataFrame({'x':X.loc[ex,p],'y':y[ex],'iso':iso}); cm=d.groupby('iso').agg(x=('x','mean'),y=('y','mean'),n=('x','size'))
        rc=perm_p(cm.x,cm.y,5000); cm3=cm[cm.n>=2]; rc3=perm_p(cm3.x,cm3.y,5000)
        # within-country: demean ranks by country (countries with >=3 exposed ports)
        big=d[d.iso.map(d.iso.value_counts())>=3].copy(); big['xr']=big.groupby('iso').x.transform(lambda s:s-s.mean()); big['yr']=big.groupby('iso').y.transform(lambda s:s-s.mean())
        rw=perm_p(big.xr,big.yr,5000)
        rows.append(dict(outcome=name,pred=p,n_countries=len(cs),ci_lo=lo,ci_hi=hi,share_boot_le0=float(np.mean(np.array(bs)<=0)),country_rho=rc[1],country_p=rc[2],country2_rho=rc3[1],country2_p=rc3[2],n_c2=len(cm3),within_rho=rw[1],within_p=rw[2],n_within=rw[0]))
T4=pd.DataFrame(rows); T4.to_csv(f'{W}/out/country_cluster.csv',index=False); print(T4.round(3).to_string())
out,ex=expo(yc); print(P.loc[ex,'iso3'].value_counts().head(12).to_dict())
# 7. degree-distribution tail (discrete MLE, continuous approximation; KS-minimising kmin)
k=np.array(sorted(dict(G.degree()).values())); best=None
for kmin in range(5,200):
    t=k[k>=kmin]
    if len(t)<50: break
    a=1+len(t)/np.sum(np.log(t/(kmin-0.5))); xs=np.unique(t); emp=np.array([(t>=x).mean() for x in xs]); th=(xs/kmin)**(1-a); ks=np.max(np.abs(emp-th))
    if best is None or ks<best[2]: best=(kmin,a,ks,len(t))
print('tail fit kmin,alpha,KS,n',best); res['degree_tail']=dict(kmin=best[0],alpha=best[1],ks=best[2],n=best[3])
# lognormal check on ln k
lk=np.log(k); res['lnk_mean']=lk.mean(); res['lnk_sd']=lk.std(); res['median_k']=float(np.median(k)); res['share_k_le_10']=float((k<=10).mean())
# 9. degree vs size, strength concentration
deg=pd.Series(dict(G.degree())); stg=pd.Series(dict(G.degree(weight='weight')))
res['spearman_degree_throughput']=spearmanr(deg,P.loc[deg.index,'throughput']).statistic; res['spearman_degree_strength']=spearmanr(deg,stg).statistic
res['top10_strength_share']=float(stg.nlargest(10).sum()/stg.sum()); res['top10pct_strength_share']=float(stg.nlargest(104).sum()/stg.sum())
res['gulf_median_calls_change']=float(yc[yc.index.intersection(list(S))].median())
json.dump(res,open(f'{W}/out/extra2.json','w'),indent=1,default=float); print(res)
