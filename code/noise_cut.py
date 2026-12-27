"""Share of dwellings whose windows all face 50 dB or more when nighttime road noise is reduced uniformly on all façades. Includes oblique buildings (the assignment near of robust_count.py).
The maps are in 5 dB bands, so only 5 and 10 dB for all cities (the same as thresholds of 55 and 60 dB); 1 dB steps for Lyon with the continuous values. usage: noise_cut.py outdir"""
import sys,os,numpy as np,pandas as pd
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; O=sys.argv[1]; R=[]
def q(c,cont):
    D=pd.read_parquet(f'data/out/{c}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D[D.surface_habitable_logement>8]; g=D[V].fillna(0).values>0
    F=pd.read_parquet(f'data/out/{c}_pts.parquet'); N=pd.read_parquet(f'data/noise/{c}.parquet'); F['n']=N.ln.values if cont else np.where(N.band.isna(),np.nan,np.where(N.band<50,42.5,N.band+2.5)); F=F.dropna(subset=['n']); k=D.bg.value_counts(); F=F[F.bg.isin(k[k>=5].index)]; F['q']=np.round(F.naz/90).astype(int)%4
    G=[F.bg,F.q]; w=F.w.groupby(G).sum(); n=10*np.log10((10**(F.n/10)*F.w).groupby(G).sum()/w); n=n[w>=4].unstack().reindex(columns=range(4)).reindex(D.bg).values; ok=~(g&np.isnan(n)).any(1)&g.any(1); return np.where(g[ok],n[ok],99).min(1),g[ok].sum(1)
for c in ['lille','strasbourg','rennes','lyon','toulouse','marseille']:
    x,s=q(c,False); R.append(dict(city=c,map='5 dB bands',**{f'cut{d}':100*(x>=50+d).mean() for d in (0,5,10)},one_cut0=100*(x[s==1]>=50).mean(),one_cut5=100*(x[s==1]>=55).mean()))
R=pd.DataFrame(R); R=pd.concat([R,pd.DataFrame([dict(city='mean of 6',map='5 dB bands',**R.mean(numeric_only=True))])]); x,s=q('lyon',True); R=pd.concat([R,pd.DataFrame([dict(city='lyon',map='continuous',**{f'cut{d}':100*(x>=50+d).mean() for d in (0,1,2,3,4,5,6,8,10)})])]).round(1); R.to_csv(O+'/noise_cut.csv',index=False); print(R.to_string(index=False))
