"""Façades and window areas by orientation for each building: panel() joins the receptors of city_sun.py, the 5 dB noise bands of noise_walls.py and the window areas in the energy performance certificates. rooms.py uses panel(). fit() is a conditional logit of the split of window area between orientations.
Input: data/out/{CITY}_dpe.parquet, data/out/{CITY}_pts.parquet, data/noise/{CITY}.parquet"""
import numpy as np, pandas as pd, os
from scipy.optimize import minimize
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']
LAT=dict(lille=50.63,paris=48.86,strasbourg=48.58,rennes=48.11,clermont=45.78,lyon=45.76,bordeaux=44.84,toulouse=43.60,marseille=43.30)
def panel(city,diag=.2,cont=False,noise=True,minN=5):
    F=pd.read_parquet(f'data/out/{city}_pts.parquet'); D=pd.read_parquet(f'data/out/{city}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'})
    if noise:
        N=pd.read_parquet(f'data/noise/{city}.parquet'); F['n']=N.ln.clip(lower=47.5) if cont else np.where(N.band.isna(),np.nan,np.where(N.band<50,47.5,N.band+2.5)); F=F.dropna(subset=['n'])
    else: F['n']=50.
    for a in ('ew','es','ep','hw'):   # mean of 4 m and the top floor (low buildings have only one of them)
        F[a]=F[[a,a+'t']].mean(axis=1)
    F=F.dropna(subset=['ew','es']); F['dg']=F.d.isin([2,4,6,8]); dg=(F.w*F.dg).groupby(F.bg).sum()/F.groupby('bg').w.sum()
    F=F[(F.bg.map(dg)<=diag)&~F.dg]; F['q']=F.d.map({1:0,3:1,5:2,7:3}); k=[F.bg,F.q]; w=F.w.groupby(k).sum()
    A=pd.DataFrame({'w':w,'n':10*np.log10((10**(F.n/10)*F.w).groupby(k).sum()/w),**{a:(F[a]*F.w).groupby(k).sum()/w for a in ('ew','es','ep','hw')}})
    g=D.groupby('bg')[V].sum(); g.columns=range(4); A['g']=g.stack().reindex(A.index); A=A[A.w>=4].reset_index()
    ac=D.type_generateur_climatisation.notna().groupby(D.bg).mean(); yr=D.groupby('bg').annee_construction_dpe.median(); n=D.groupby('bg').size()
    A['N'],A['yr'],A['ac'],A['h']=A.bg.map(n),A.bg.map(yr),A.bg.map(ac),A.bg.map(F.groupby('bg').h.max())
    A=A[(A.N>=minN)&A.g.notna()]; A=A[A.groupby('bg').g.transform('sum')>0]; A=A[A.groupby('bg').q.transform('size')>=2]
    A['noise10']=A.n/10; A['lw']=np.log(A.w); A['E'],A['S'],A['W']=(A.q==1)*1,(A.q==2)*1,(A.q==3)*1; A['city']=city; return A
def fit(A,cols):
    A=A.sort_values('bg'); b,_=pd.factorize(A.bg); X=A[cols].values.astype(float); X=X-X.mean(0); off=np.log(A.w.values); y=(A.g/A.groupby('bg').g.transform('sum')).values; G=b.max()+1
    def ll(be):
        u=off+X@be; m=np.full(G,-1e9); np.maximum.at(m,b,u); e=np.exp(u-m[b]); p=e/np.bincount(b,e)[b]; return -(y*np.log(p.clip(1e-300))).sum(),-(X.T@(y-p)),p
    o=minimize(lambda q:ll(q)[:2],np.zeros(X.shape[1]),jac=True,method='BFGS'); p=ll(o.x)[2]
    Xc=X-np.stack([np.bincount(b,p*X[:,j]) for j in range(X.shape[1])],1)[b]; H=(Xc*p[:,None]).T@Xc
    S=np.stack([np.bincount(b,(y-p)*Xc[:,j]) for j in range(X.shape[1])],1); iH=np.linalg.inv(H); se=np.sqrt(np.diag(iH@(S.T@S)@iH)); return pd.DataFrame({'b':o.x,'se':se},index=cols),G
def pc(r,k,u=1): b,s=r.loc[k]; return '%.1f (%.1f, %.1f)'%tuple(100*(np.exp(u*np.array([b,b-1.96*s,b+1.96*s]))-1))
ERA=((0,1948),(1948,1975),(1975,1990),(1990,2006),(2006,2030))
