"""The same dwellings and calculation as rooms_cut.py with the summer weather of other years. The heatwave nights are, for each city and year, the 16 consecutive nights with the highest mean outdoor temperature from 23:00 to 07:00 (fixed at June 17 to July 2 in the main calculation for 2026).
Weather: {W}/{year}/{department}.parquet (wxh_years.py). Shadows are interpolated by date between June 21, July 21 and August 21 and do not depend on the year. usage: rooms_years.py CITY n outdir W YEAR ..."""
import sys,os
import os; B=os.path.dirname(os.path.abspath(__file__))+'/'; code=open(B+'rooms_cut.py').read(); C,n,O,W=sys.argv[1:5]
def sub(s,a,b): assert s.count(a)==1,(s.count(a),a[:70]); return s.replace(a,b)
code=sub(code,"NS=['open','shut']+[f'n{d}' for d in CUT]+([f'h{d}' for d in CUT]+[f'b{d}' for d in CUT]+['dawn'] if LY else [])","NS=['open','shut','n0','n5','n10']")
i=code.index("R,i=run(CITY"); code=code[:i]
code=sub(code,"; exec(src)","\nrp(\"hw=(cl['loc']>='2026-06-17 12:00')&(cl['loc']<'2026-07-03 12:00')\",\"hw=HOT(cl)\")\nsrc=src.replace(\"'data/wxh/{d}.parquet'\",f\"'{WX}/{YEAR}/{{d}}.parquet'\").replace('2026-',YEAR+'-').replace(\"W['G']=\",\"W=W.astype({k:float for k in ('LAT','LON','T','TD','FF','GLO','GLO2','N')}); W['G']=\",1); exec(src)")
import numpy as np,pandas as pd
def HOT(cl):
    l=cl['loc']; h=l.hour.values; nt=(h>=23)|(h<7); y=str(l[1000].year); k=((l-pd.Timestamp(f'{y}-05-31 12:00'))//pd.Timedelta('1D')).values; m=pd.Series(cl['ta'][nt]).groupby(k[nt]).mean(); m=m[(m.index>=0)&(m.index<92)]; r=m.rolling(16).mean(); e=int(r.idxmax()); s=e-15
    print('hot nights',y,(pd.Timestamp(f'{y}-05-31')+pd.Timedelta(days=s)).date(),round(r.max(),2),'summer nights',round(m.mean(),2),flush=True); return (k>=s)&(k<=e)
for YEAR in sys.argv[5:]:
    if os.path.exists(f'{O}/{C}_{YEAR}.parquet'): continue
    sys.argv=['x',C,n,O,'f0.05']; G=dict(__file__=__file__,YEAR=YEAR,WX=W,HOT=HOT,__name__='rooms_years'); exec(code,G); R,i=G['run'](C,int(n),7,'f0.05'); R['year']=int(YEAR); R.to_parquet(f'{O}/{C}_{YEAR}.parquet'); a=R[R.qmin>=50].groupby('sc').hw_mean.mean(); print(C,YEAR,i['station'],i['sun_station'],i['missing_pct'],'lost',round(a['shut']-a['open'],3),'gain5',round(a['shut']-a['n5'],3),flush=True)
