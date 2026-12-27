"""Join the CO2 concentration of the bedroom to the nights of validate2_cnl1.py (CNL1): mean from 01:00 to 06:00 and baseline of each dwelling (lowest 2%, limited to 300-420 ppm in the later scripts). Input: data/cnl1/ml.csv and co2.txt. Output: work/co2n.parquet"""
import os,sys,numpy as np,pandas as pd
sys.argv=['x','data/cnl1','data/wx0405','work']; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import importlib.util; import validate2_cnl1 as v
R=v.measured(); A=pd.read_csv('data/cnl1/ml.csv',sep=';',encoding='latin-1',dtype=str,low_memory=False).set_index('CODELIEU')
C=pd.read_csv('data/cnl1/co2.txt',sep='\t',dtype={'IDN_PIECE':str}); C=C[C.IDN_PIECE.isin(['11','12','13','55'])]; C['t']=pd.to_datetime(C.DATE_HEURE)-pd.Timedelta('2h'); C['p']=C.IDN_PIECE.map({'11':0,'12':1,'13':2,'55':3}); C=C[C.p==C.groupby('CODELIEU').p.transform('min')]
G={k:g.set_index('t').VALEUR.sort_index() for k,g in C.groupby('CODELIEU')}; td=v.td
def f(r):
    x=G.get(r.home)
    if x is None: return pd.Series(dict(co2=np.nan,base=np.nan,c0=np.nan))
    y=x[r.night+td(23):r.night+td(28)]; return pd.Series(dict(co2=y.mean() if len(y)>=20 else np.nan,base=x.quantile(.02),c0=x[r.night+td(18):r.night+td(21)].mean()))
R=pd.concat([R,R.apply(f,axis=1)],axis=1); R['prtn']=R.home.map(A.PRTN); R['hs']=pd.to_numeric(R.home.map(A.HSRF),errors='coerce'); R.to_parquet('work/co2n.parquet')
print(len(R),R.co2.notna().sum(),R[R.co2.notna()].home.nunique()); print(R.base.describe())
Q=R[R.co2.notna()]; print(Q.groupby('win').co2.describe().round(0)); W=Q[(Q.t0>=24)&(Q.t0-Q.out).between(4,12)]; print(W.groupby('win').agg(n=('co2','size'),h=('home','nunique'),q10=('co2',lambda x:x.quantile(.1)),q25=('co2',lambda x:x.quantile(.25)),m=('co2','median'),q75=('co2',lambda x:x.quantile(.75))).round(0))
print(W.groupby(['win','prtn']).co2.agg(['median','size']))
