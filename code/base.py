"""Common part of the analysis: window area by orientation of each dwelling, nighttime noise by orientation, and wall length. Paris is not in the list C of the six cities whose mean is reported."""
import glob,numpy as np,pandas as pd
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; C=['lille','strasbourg','rennes','lyon','toulouse','marseille']
def lev(c,mode='band',low=42.5):
    """band: public values in 5 dB steps. cont: continuous values for Lyon. cband: continuous values for Lyon put into 5 dB steps, with values below 50 dB set to low (the default 42.5 nearly reproduces the share from the continuous values). fine: continuous values for Lyon with only the values below 50 dB set to low"""
    N=pd.read_parquet(f'data/noise/{c}.parquet'); b=N.band.values; l=N.ln.values if 'ln' in N else None
    if mode=='band': return np.where(np.isnan(b),np.nan,np.where(b<50,low,b+2.5))
    if mode=='cont': return l
    if mode=='cband': return np.where(np.isnan(l),np.nan,np.where(l<50,low,np.minimum(np.floor(l/5)*5,70)+2.5))
    if mode=='fine': return np.where(np.isnan(l),np.nan,np.where(l<50,low,l))
def rec(c,D=None):
    if D is None: D=pd.read_parquet(f'data/out/{c}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'})
    D=D[D.surface_habitable_logement>8].copy(); D[V]=D[V].fillna(0); return D
def sides(c,n,keep,nq=4):
    F=pd.read_parquet(f'data/out/{c}_pts.parquet',columns=['w','naz','bg']); F['n']=n; F=F[F.n.notna()&F.bg.isin(keep)]; F['q']=np.round(F.naz/(360/nq)).astype(int)%nq; g=[F.bg,F.q]; w=F.w.groupby(g).sum(); L=10*np.log10((10**(F.n/10)*F.w).groupby(g).sum()/w); return L[w>=4].unstack().reindex(columns=range(nq)),w[w>=4].unstack().reindex(columns=range(nq))
def load(c,mode='band',low=42.5,D=None,minrec=5,wall='near'):
    D=rec(c,D); k=D.bg.value_counts(); keep=k[k>=minrec].index; n=lev(c,mode,low)
    L,W=sides(c,n,keep)
    if wall!='near':
        l8,_=sides(c,n,keep,8); f=(lambda x:x.min(axis=1)) if wall=='low' else (lambda x:x.max(axis=1)); L=pd.DataFrame({q:f(l8[[2*q,(2*q+1)%8,(2*q-1)%8]]) for q in range(4)})
    A=D[V].values; g=A>0; N=L.reindex(D.bg).values; ok=~(g&np.isnan(N)).any(1)&g.any(1); return D[ok].reset_index(drop=True),A[ok],N[ok],W.reindex(D.bg).values[ok]
def quietest(A,N): return np.where(A>0,N,999).min(1)
def boot(bg,num,den=None,n=200,seed=1):
    b=pd.factorize(np.asarray(bg))[0]; x=np.bincount(b,np.asarray(num,float)); d=np.bincount(b,None if den is None else np.asarray(den,float)); r=np.random.default_rng(seed); return np.array([(lambda i:x[i].sum()/d[i].sum())(r.integers(0,len(x),len(x))) for _ in range(n)])
def ademe(): return pd.concat([pd.read_parquet(f) for f in glob.glob('data/ademe/*.parquet')]).drop_duplicates('numero_dpe').set_index('numero_dpe')
