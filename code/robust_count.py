"""Robustness of the share of dwellings whose windows all face 50 (55) dB or more at night. Needs data/out and data/noise.
base = buildings with 20% or less of oblique walls. near = all buildings, walls assigned to the nearest of the four orientations. low/high = oblique walls may belong to either adjacent orientation, with the quieter/louder side taken.
rand = number of sides with windows kept, sides drawn at random within the building in proportion to wall length. Intervals from 200 resamplings of buildings (sampling error only).
usage: robust_count.py outdir"""
import sys,os,numpy as np,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from window_model import panel,V
O=sys.argv[1]; C=['lille','strasbourg','rennes','lyon','toulouse','marseille']; rng=np.random.default_rng(1); R=[]
piv=lambda A,v:A.pivot(index='bg',columns='q',values=v).reindex(columns=range(4))
def count(D,N,Wd,city,lab,rand=False):
    g=D[V].values>0; n=N.reindex(D.bg).values; ok=~(g&np.isnan(n)).any(1)&g.any(1); d=D[ok]; g,n=g[ok],n[ok]; q=np.where(g,n,99).min(1); bn=N.reindex(d.bg).values; r=dict(city=city,method=lab,records=len(d),kept=100*len(d)/len(D),buildings=d.bg.nunique())
    b,_=pd.factorize(d.bg); G=b.max()+1; size=np.bincount(b); idx=[rng.integers(0,G,G) for _ in range(200)]
    for t in (50,55):
        y=(q>=t)*1.; r[f'all{t}']=100*y.mean(); s=np.bincount(b,y); bs=[s[i].sum()/size[i].sum() for i in idx]; r[f'lo{t}'],r[f'hi{t}']=100*np.percentile(bs,[2.5,97.5])
        r[f'quiet_side_in_bldg{t}']=100*(np.nanmin(bn,1)<t)[y==1].mean(); r[f'bldg_max{t}']=100*(np.nanmax(bn,1)>=t).mean()
        k=g.sum(1); 
        if rand:
            w=Wd.reindex(d.bg).values; e=[]
            for _ in range(20):
                z=np.where(np.isnan(w)|np.isnan(n),-1e9,np.log(np.where(np.isnan(w),1,w))+rng.gumbel(size=w.shape)); o=np.argsort(-z,1).argsort(1)<k[:,None]; e.append((np.where(o,n,99).min(1)>=t).mean())
            r[f'rand{t}']=100*np.mean(e)
            m=k==1; r[f'one{t}']=100*y[m].mean(); r[f'multi{t}']=100*y[~m].mean()
    R.append(r)
for c in C:
    D=pd.read_parquet(f'data/out/{c}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D[D.surface_habitable_logement>8]; D[V]=D[V].fillna(0)
    A=panel(c); count(D,piv(A,'n'),piv(A,'w'),c,'base',True)
    F=pd.read_parquet(f'data/out/{c}_pts.parquet'); B=pd.read_parquet(f'data/noise/{c}.parquet').band.values; F['n']=np.where(np.isnan(B),np.nan,np.where(B<50,42.5,B+2.5)); F=F.dropna(subset=['n']); cn=D.bg.value_counts(); F=F[F.bg.isin(cn[cn>=5].index)]
    def side(col,vals):
        F['q']=vals; k=[F.bg,F.q]; w=F.w.groupby(k).sum(); n=10*np.log10((10**(F.n/10)*F.w).groupby(k).sum()/w); return n[w>=4],w[w>=4]
    n,w=side('q',np.round(F.naz.values/90).astype(int)%4); count(D,n.unstack().reindex(columns=range(4)),w.unstack().reindex(columns=range(4)),c,'near',True)
    n8,_=side('q',np.round(F.naz.values/45).astype(int)%8); n8=n8.unstack().reindex(columns=range(8)); S=lambda f:pd.DataFrame({q:f(n8[[2*q,(2*q+1)%8,(2*q-1)%8]],axis=1) for q in range(4)})
    count(D,S(lambda x,axis:x.min(axis=1)),None,c,'low'); count(D,S(lambda x,axis:x.max(axis=1)),None,c,'high')
R=pd.DataFrame(R); M=R.groupby('method',sort=False).mean(numeric_only=True).reset_index(); M.insert(0,'city','mean of 6'); R=pd.concat([R,M]).round(1); R.to_csv(O+'/robust_count.csv',index=False); pd.set_option('display.width',250); print(R[['city','method','kept','all50','lo50','hi50','rand50','quiet_side_in_bldg50','bldg_max50','one50','multi50','all55','rand55','quiet_side_in_bldg55']].to_string(index=False))
