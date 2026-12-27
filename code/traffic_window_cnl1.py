"""Traffic near the dwelling and opening of the bedroom window at night (first national housing survey, OQEI CNL1, 2003-2005, Licence Ouverte 2.0). The first part of this script is used by window_temp_cnl1.py.
Exposure: traffic on roads within 100 m (surveyor's record, maximum of three road types; 3 = heavy). Main comparison: heavy against the rest.
Outcome: bedroom window open 30 minutes or more per night in the week of measurement (SOFN4=2). Control: daytime in the same week (SOFJ4=2). Dwellings surveyed in May to September without cooling.
Differences are from linear probability models (points, robust standard errors), adjusted for month, apartment, outdoor night temperature of the department in the survey week, and ground floor.
usage: traffic_window_cnl1.py cnl1dir wxdir outdir (needs data/cnl1_dep.csv: dwelling code and department)"""
import sys,glob,numpy as np,pandas as pd,statsmodels.formula.api as smf
D,W,O=sys.argv[1:4]
A=pd.read_csv(D+'/ml.csv',sep=';',encoding='latin-1',dtype=str,low_memory=False).set_index('CODELIEU')
L=pd.read_csv(D+'/ll.csv',encoding='utf-16',dtype=str,sep=None,engine='python').set_index('CODELIEU').reindex(A.index); dep=pd.read_csv('data/cnl1_dep.csv',dtype=str).set_index('CODELIEU').dep
num=lambda c:pd.to_numeric(A[c],errors='coerce')
road={'street':('XPA1','XPA11'),'main':('XPA2','XPA12'),'motorway':('XPA3','XPA13')}
I=pd.DataFrame({k:num(b).where(num(a)==1,0) for k,(a,b) in road.items()})
X=pd.DataFrame(dict(tr=I.max(axis=1)),index=A.index); X['heavy']=(X.tr==3)*1; X['heavy_main']=(I[['main','motorway']].max(axis=1)==3)*1
v=pd.to_datetime(L.DVISIT1,format='%Y-%m-%d',errors='coerce'); X['v1']=v; X['month']=v.dt.month; X['v2']=pd.to_datetime(L.DVISIT2,format='%Y-%m-%d',errors='coerce').fillna(v+pd.Timedelta('7d'))
X['w']=pd.to_numeric(L.POIDS2006,errors='coerce'); X['flat']=(~A.FC3.isin(['1','6']))*1; X['ground']=(num('FC6').fillna(9).eq(0)&(X.flat==1))*1; X['ac']=A.KCL1.isin(['1','2'])
trafsrc=lambda b,s:(A[b].isin(['1','2'])&(A[s]=='1'))
X['dirt']=(trafsrc('QPX1','QPX2')|trafsrc('QOD1','QOD2'))*1   # bothered by dust or smell from traffic when windows are open
X['dirt_other']=((A.QPX1.isin(['1','2'])|A.QOD1.isin(['1','2']))&(X.dirt==0))*1   # control: dust or smell from sources other than traffic
for k,c in (('night','SOFN4'),('day','SOFJ4')): X[k]=(A[c]=='2').where(A[c].isin(['0','1','2'])).astype(float)
X['any_night']=A.SOFN4.isin(['1','2']).where(A.SOFN4.isin(['0','1','2'])).astype(float)
wx=pd.concat([pd.read_parquet(f) for f in glob.glob(W+'/*.parquet')]).reset_index(); wx['h']=pd.to_datetime(wx.AAAAMMJJHH.astype(str),format='%Y%m%d%H'); wx=wx[(wx.h.dt.hour>=21)|(wx.h.dt.hour<5)]; g={d:x.set_index('h')['T'].sort_index() for d,x in wx.groupby('dep')}
X['tout']=[g[d][a:b].mean() if d in g and pd.notna(a) else np.nan for d,a,b in zip(dep.reindex(X.index),X.v1,X.v2)]
S=X[X.month.between(5,9)&~X.ac&X.night.notna()&X.day.notna()].copy(); print('warm-season homes',len(S),'outdoor missing',S.tout.isna().sum()); S=S[S.tout.notna()]; S['diff']=S.night-S.day
print(S.groupby('tr')[['night','any_night','day','flat','tout']].agg('mean').round(3).join(S.groupby('tr').size().rename('n'))); print(S.groupby(['flat','heavy'])[['night','day','tout']].mean().round(3).join(S.groupby(['flat','heavy']).size().rename('n')))
R=[]
def f(s,y,x,lab,adj='+C(month)+flat+ground+tout'):
    s=s.dropna(subset=[y]); a=adj.replace('+flat+ground','') if s.flat.nunique()<2 and s.ground.nunique()<2 else (adj.replace('+flat','') if s.flat.nunique()<2 else adj)
    m=smf.ols(f'{y}~{x}{a}',s).fit(cov_type='HC3'); e=m.bse[x]; R.append(dict(case=lab,outcome=y,exposure=x,homes=len(s),exposed=int((s[x]==s[x].max()).sum()),open_exposed=round(100*s[s[x]==s[x].max()][y].mean(),1),open_other=round(100*s[s[x]<s[x].max()][y].mean(),1),diff_pt=round(100*m.params[x],1),lo=round(100*(m.params[x]-1.96*e),1),hi=round(100*(m.params[x]+1.96*e),1),p=round(m.pvalues[x],3)))
for y in ('night','day','diff'): f(S,y,'heavy','main')
f(S,'night','heavy','unadjusted',''); f(S,'any_night','heavy','any opening'); f(S,'night','tr','per traffic level'); f(S,'night','heavy_main','main road or motorway only'); f(S,'night','dirt','bothered by traffic dust or smell'); f(S,'day','dirt','bothered by traffic dust or smell')
f(S[S.flat==1],'night','heavy','flats'); f(S[S.flat==1],'day','heavy','flats'); f(S[S.flat==0],'night','heavy','houses'); f(S[S.month.between(6,8)],'night','heavy','Jun-Aug'); f(S[S.tout>=S.tout.median()],'night','heavy','warmer half of weeks')
a0='+C(month)+flat+ground+tout'; f(S,'diff','dirt','bothered by traffic dust or smell'); f(S,'night','dirt','same, also adjusted for heavy traffic',a0+'+heavy'); f(S,'night','dirt','same, reference without any dust or smell',a0+'+dirt_other'); f(S,'night','dirt_other','control: dust or smell not from traffic',a0+'+dirt'); f(S[S.flat==1],'night','dirt','flats, traffic dust or smell'); f(S[S.flat==0],'night','dirt','houses, traffic dust or smell')
R=pd.DataFrame(R); R.to_csv(O+'/traffic_window_cnl1.csv',index=False); print(R.to_string(index=False))
