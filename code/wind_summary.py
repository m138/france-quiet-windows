"""Summary of the results by treatment of wind. usage: wind_summary.py outdir"""
import sys,numpy as np,pandas as pd; C=['lille','strasbourg','rennes','lyon','toulouse','marseille']; r=[]
for v in ('ref','calm','half','double','mean','dir'):
    for c in C:
        R=pd.read_parquet(f'data/wind/{c}_{v}.parquet'); X=R.assign(i=R.groupby('sc').cumcount()).pivot(index='i',columns='sc',values='hw_mean'); q=R[R.sc=='open'].qmin.values; ns=R[R.sc=='open'].nside.values; a=q>=50
        for g,m in (('affected',a),('all',a|~a),('2+ sides',ns>1)): x=X[m].mean(); r.append(dict(var=v,city=c,group=g,loss=x['shut']-x['open'],gain5=x['n0']-x['n5'],rec5=100*(x['shut']-x['n5'])/(x['shut']-x['open'])))
T=pd.DataFrame(r); T.to_csv(sys.argv[1]+'/wind_sensitivity.csv',index=False); print(T.groupby(['group','var'],sort=False)[['loss','gain5','rec5']].mean().round(2).to_string()); print(T[T.group=='affected'].pivot(index='city',columns='var',values='loss').round(2).to_string()); print(T[T.group=='affected'].pivot(index='city',columns='var',values='rec5').round(0).to_string())
W=pd.read_parquet('data/wind_dd.parquet'); P=pd.concat([pd.read_parquet(f'data/wxh/{d}.parquet') for d in (13,31,35,59,67,69,75,92,94)]); import re,glob; o=[]
for c in C:
    s=re.search(r"'station': '([^']+)'",open(f'data/wind/{c}_ref.log').read()).group(1); k=int(P[P.NOM_USUEL==s].NUM_POSTE.iloc[0]); w=W[W.NUM_POSTE==k].copy(); t=pd.to_datetime(w.AAAAMMJJHH.astype(str),format='%Y%m%d%H')+pd.Timedelta(hours=2); w['h']=t.dt.hour; h=w[(t>='2026-06-17 12:00')&(t<'2026-07-03 12:00')]; n=h[(h.h>=23)|(h.h<7)]
    u=n[n.DD.between(1,360)]; th=np.radians(u.DD); o.append(dict(city=c,station=s,night=n.FF.mean(),day=h[(h.h>=12)&(h.h<20)].FF.mean(),h23=h[h.h==23].FF.mean(),h2=h[h.h==2].FF.mean(),h5=h[h.h==5].FF.mean(),under1=100*(n.FF<=1).mean(),main_dir=np.degrees(np.arctan2(np.sin(th).mean(),np.cos(th).mean()))%360,steadiness=np.hypot(np.sin(th).mean(),np.cos(th).mean())))
U=pd.DataFrame(o).round(2); U.to_csv(sys.argv[1]+'/night_wind.csv',index=False); print(U.to_string(index=False))
