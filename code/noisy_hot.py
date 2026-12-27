"""Dwelling records used for the room temperature calculation: windows by orientation, night noise, and heat conditions (no air conditioning recorded, direct solar radiation on the windows on a clear summer day, number of nights with a minimum of 20 °C or more at the nearest station).
Also counts the dwellings whose windows all face 50 (55) dB or more at night, by city and condition."""
import os,sys,glob,numpy as np,pandas as pd,pyproj
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from window_model import panel,V
C=['lille','paris','strasbourg','rennes','lyon','toulouse','marseille']; DEP=dict(lille='59',paris='75',strasbourg='67',rennes='35',lyon='69',toulouse='31',marseille='13')
W=pd.concat([pd.read_parquet(p) for d in ('59','75','92','94','67','35','69','31','13') for p in glob.glob(f'data/wx/{d}.parquet')]); W['y']=W.AAAAMMJJ//10000; W=W[W.AAAAMMJJ//100%100<=9]
k=W.groupby('NUM_POSTE').AAAAMMJJ.nunique(); W=W[W.NUM_POSTE.isin(k[k>=.95*8*153].index)]; T=pyproj.Transformer.from_crs(2154,4326,always_xy=True)
R,Z=[],[]
for c in C:
    F=pd.read_parquet(f'data/out/{c}_pts.parquet',columns=['x','y','bg','h']); lo,la=T.transform(F.x.mean(),F.y.mean()); st=W.drop_duplicates('NUM_POSTE').set_index('NUM_POSTE'); d=np.hypot((st.LAT-la)*111.2,(st.LON-lo)*111.2*np.cos(np.radians(la))); s=d.idxmin(); w=W[W.NUM_POSTE==s]; tn=(w.TN>=20).groupby(w.y).sum()
    A=panel(c); e=A.pivot(index='bg',columns='q',values='es').reindex(columns=range(4)); n=A.pivot(index='bg',columns='q',values='n').reindex(columns=range(4))
    D=pd.read_parquet(f'data/out/{c}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D[D.surface_habitable_logement>8]; g=D[V].values; E,N=e.reindex(D.bg).values,n.reindex(D.bg).values; ok=~((g>0)&(np.isnan(E)|np.isnan(N))).any(1)&((g>0).any(1)); all_=len(D)
    D,g,E,N=D[ok].copy(),g[ok],E[ok],N[ok]; D['q']=np.where(g>0,N,99).min(1); D['mx']=np.where(g>0,N,0).max(1); D['load']=np.nansum(g*np.nan_to_num(E),1)/D.surface_habitable_logement.values; D['noac']=D.type_generateur_climatisation.isna(); D['nside']=(g>0).sum(1)
    f=D.type_fermeture.astype('string').str.lower(); D['noshut']=(f.isna()|f.str.contains('abs.?ence',na=False)).astype(bool); D['h']=D.bg.map(F.groupby('bg').h.max()); D['city']=c
    r=dict(city=c,records=len(D),kept_share=round(100*len(D)/all_,1),buildings=D.bg.nunique(),station_km=round(d[s],1),TN20_nights_mean=round(tn.mean(),1),TN20_nights_2026=int(tn.get(2026,-1)),one_side=100*(D.nside==1).mean(),noAC=100*D.noac.mean(),noshut=100*D.noshut.mean())
    for t in (50,55): a=D.q>=t; r[f'any{t}']=100*(D.mx>=t).mean(); r[f'all{t}']=100*a.mean(); r[f'all{t}_noAC']=100*(a&D.noac).mean(); r[f'all{t}_noAC_sun']=100*(a&D.noac&(D.load>=.35)).mean()
    R.append(r); Z.append(D[['city','bg','q','mx','load','noac','noshut','nside','annee_construction_dpe','surface_habitable_logement','h']])
R=pd.DataFrame(R).round(1); R.to_csv('data/noisy_hot_dwellings7.csv',index=False); print(R.T.to_string()); Z=pd.concat(Z); Z.to_parquet('data/noisy_hot_records.parquet')
import statsmodels.api as sm
Z=Z.dropna(subset=['annee_construction_dpe','h']); Z['era']=pd.cut(Z.annee_construction_dpe,[0,1947,1974,1989,2005,2100],labels=['<1948','1948-74','1975-89','1990-2005','>=2006']).astype(str); Z['size']=pd.cut(Z.surface_habitable_logement,[8,30,50,75,1e4],labels=['<30','30-50','50-75','>=75']).astype(str); Z['sides']=Z.nside.clip(upper=3).map({1:'1',2:'2',3:'3+'}); Z['height']=pd.cut(Z.h,[0,12,20,300],labels=['<12m','12-20m','>=20m']).astype(str)
ref=dict(era='1948-74',size='50-75',sides='2',height='12-20m'); O=[]
for t in (50,55):
    Z['y']=(Z.q>=t)*1.; w=1/Z.groupby('city').y.transform('size')   # the same weight for each city
    for v in ref:
        s=Z.groupby(['city',v]).y.mean().unstack(0); [O.append(dict(t=t,var=v,level=l,kind='share_%',**(100*s.loc[l]).round(1).to_dict())) for l in s.index]
    X=pd.concat([pd.get_dummies(Z[v]).drop(columns=ref[v]).add_prefix(v+':') for v in ref]+[pd.get_dummies(Z.city)],axis=1).astype(float); m=sm.WLS(Z.y,X,weights=w).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(Z.city+Z.bg)[0]})
    for v in X.columns[:-7]: O.append(dict(t=t,var=v,kind='adj_diff_pt',est=round(100*m.params[v],1),lo=round(100*(m.params[v]-1.96*m.bse[v]),1),hi=round(100*(m.params[v]+1.96*m.bse[v]),1)))
O=pd.DataFrame(O); O.to_csv('data/noisy_hot_who.csv',index=False); print(O[O.kind=='share_%'].dropna(axis=1,how='all').to_string(index=False)); print(O[O.kind=='adj_diff_pt'][['t','var','est','lo','hi']].to_string(index=False))
