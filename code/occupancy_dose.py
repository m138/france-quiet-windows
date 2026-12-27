"""CNL1: the residents' record of the room occupied each night. (1) Only nights with someone in the bedroom, (2) effect by size of the CO2 rise (within dwellings), (3) air flow from the CO2 balance. usage: occupancy_dose.py w81.parquet cnl1dir outdir"""
import sys,numpy as np,pandas as pd,statsmodels.formula.api as smf,warnings; warnings.filterwarnings('ignore')
W=pd.read_parquet(sys.argv[1]); D,O=sys.argv[2:4]
B=pd.read_csv(D+'/infos-beta.csv',sep=';',encoding='utf-16'); I=pd.read_csv(D+'/individu.csv',sep=';',encoding='latin-1',dtype=str)
CD=pd.read_csv(D+'/co2.txt',sep='\t',dtype={'IDN_PIECE':str}); CD=CD[CD.IDN_PIECE.isin(['11','12','13','55'])]; CD['p']=CD.IDN_PIECE.map({'11':0,'12':1,'13':2,'55':3}); CD=CD[CD.p==CD.groupby('CODELIEU').p.transform('min')]; st=pd.to_datetime(CD.DATE_HEURE).groupby(CD.CODELIEU).min(); rm=CD.groupby('CODELIEU').IDN_PIECE.first()
I['NUM_OCCUPANT']=I.NUM_OCCUPANT.astype(int); B=B.merge(I[['CODELIEU','NUM_OCCUPANT','AGE','SEXE']],how='left'); print('codes',pd.Series(B[[f'NUIT{i}' for i in range(1,8)]].astype(str).values.ravel()).value_counts().head(25).to_dict())
n1=st.dt.normalize(); W['k']=[(n-n1[h]).days+1 for h,n in zip(W.home,W.night)]; print('night index',W.k.value_counts().sort_index().to_dict()); W['room']=W.home.map(rm)
def occ(r,sh=0):
    b=B[(B.CODELIEU==r.home)&(B.TAUX_REMPLI_BET>0)]; k=r.k+sh
    if not len(b) or not 1<=k<=7: return pd.Series(dict(nin=np.nan,ncov=0,hum=np.nan,G=np.nan))
    z=pd.to_numeric(b[f'NUIT{k}'],errors='coerce'); u=z.notna()&(z<400); i=u&(z==float(r.room)); a=pd.to_numeric(b.AGE,errors='coerce').fillna(35); s=b.SEXE.astype(str)
    g=np.where(a<11,7.,np.where(a<16,11.,np.where(s=='1',13.5,10.5)))   # CO2 production during sleep, L/h (approximation for 0.95 met, Persily and de Jonge 2017)
    return pd.Series(dict(nin=i.sum() if u.any() else np.nan,ncov=u.sum(),hum=pd.to_numeric(b.AGE,errors='coerce').size,G=(g*i.values).sum()))
W=pd.concat([W,W.apply(occ,axis=1)],axis=1); W['full']=W.ncov==W.hum
print('occupancy known',W.nin.notna().sum(),'zero',(W.nin==0).sum(),W.groupby(['v',W.nin.fillna(-1)]).size().unstack().to_string()); print('excess by n',W.groupby('nin').ex.describe().round(0).to_string())
def fit(x,fm,fe=False,ks=('v',)):
    if fe: x=x[x.groupby('home').home.transform('size')>1]
    m=smf.ols(fm+('+C(home)' if fe else ''),x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); return m
o=[]
def rep(l,x,fm='d~v+g8+t26',k='v',s=1.):
    for nm,y,fe in (('pooled',x,False),('pooled, switching',x[x.groupby('home').v.transform('nunique')>1],False),('home FE',x[x.groupby('home').v.transform('nunique')>1] if k=='v' else x,True)):
        if len(y)<20: continue
        m=fit(y,fm,fe); b,se=m.params[k]*s,m.bse[k]*abs(s); o.append(dict(sample=l,model=nm,nights=len(y),homes=y.home.nunique(),b=b,lo=b-1.96*se,hi=b+1.96*se))
P=W[W.nin>0]; rep('diary: someone slept in the room',P); rep('diary, flats',P[P.apt==1]); rep('diary, same number of sleepers',P[P.nin==P.groupby('home').nin.transform('median')])
hi=W[(W.v==0)].ex.median(); lo=W[(W.v==1)].ex.median(); never=W[W.groupby('home').v.transform('max')==0].ex.median(); W['lx']=np.log(W.ex.clip(40,3000)); P=W[W.nin>0].copy(); S=np.log(hi/lo); print('median excess',hi,lo,never,'log contrast',S)
for l,x in (('dose, all',W),('dose, diary',P),('dose, flats',W[W.apt==1]),('dose, diary flats',P[P.apt==1])): rep(l,x,'d~lx+g8+t26','lx',-S)
T=pd.DataFrame(o).round(2); T.to_csv(O+'/occupancy_dose.csv',index=False); print(T.to_string(index=False))
P['Q']=P.G/1000/(P.ex.clip(30)*1e-6); P['vol']=P.hs*2.5; P['ach_home']=P.Q/P.vol
for l,x in (('all',P),('flats',P[P.apt==1])): print(l,'outdoor-equivalent flow m3/h'); print(x.groupby('v')[['nin','ex','Q','vol','ach_home']].describe(percentiles=[.25,.5,.75]).loc[:,lambda d:[c for c in d if c[1] in('count','25%','50%','75%')]].T.round(2).to_string())
s=P[P.groupby('home').v.transform('nunique')>1]; print('switchers flow',s.groupby('v')[['Q','ach_home']].median().round(2).to_string()); P.to_parquet('work/p81.parquet')
