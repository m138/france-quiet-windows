"""Additional fall in room temperature on well-ventilated nights (CO2 rise below 200 ppm), with other criteria and subsamples, and conversion to the effect of a 5 dB reduction. Input: work/co2n.parquet"""
import os,numpy as np,pandas as pd,statsmodels.formula.api as smf
R=pd.read_parquet('work/co2n.parquet'); R['base']=R.base.clip(300,420); R['ex']=R.co2-R.base
W0=R[R.co2.notna()&(R.t0-R.out).between(4,12)].copy(); W0['g8']=W0.t0-W0.out-8; W0['t26']=W0.t0-26; W0['d']=W0.t4-W0.t0; W0['rep']=(W0.win=='2')*1; W0['lx']=np.log(W0.ex.clip(40,3000)/400)
K=np.array([[0,0],[.207,.02],[.494,.05],[.87,.1],[1.40,.2],[2.04,.4],[2.78,1.]]); F=np.array([0,.02,.05,.1,.2,1.]); G5=np.array([0,np.nan,.432,.709,1.068,1.916]); B5=np.array([0,np.nan,.087,.140,.209,.359]); ok=~np.isnan(G5)
def mp(e): f=np.interp(e,K[:,0],K[:,1]); return f,np.interp(f,F[ok],G5[ok]),np.interp(f,F[ok],B5[ok])
def fit(x,fm,k):
    m=smf.ols(fm,x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); return m.params[k],m.bse[k]
def show(l,x,fm,k,s=1):
    b,se=fit(x,fm,k); e=-b*s; e1=sorted([-(b-1.96*se)*s,-(b+1.96*se)*s]); print(f'{l:52s} n={len(x)} homes={x.home.nunique()} extra {e:.2f} ({e1[0]:.2f},{e1[1]:.2f}) | f, step5, beh5:',np.round(mp(max(e,0)),3),'hi',np.round(mp(max(e1[1],0)),2),'lo',np.round(mp(max(e1[0],0)),2))
W=W0[W0.t0>=24].copy(); W['v']=(W.ex<200)*1; a='d~v+g8+t26'
show('base',W,a,'v'); show('drop excess<50 (maybe empty room)',W[W.ex>=50],a,'v'); show('drop excess<80',W[W.ex>=80],a,'v'); show('flats',W[W.apt==1],a,'v'); show('houses',W[W.apt==0],a,'v'); show('only homes reporting open',W[W.rep==1],a,'v'); show('only homes reporting shut',W[W.rep==0],a,'v'); show('door shut/ajar',W[W.prtn.isin(['2','3'])],a,'v'); show('door open',W[W.prtn=='1'],a,'v'); show('+t26 without gap',W,'d~v+t26','v'); show('+month',W,a+'+C(month)','v')
x=W.copy(); x['cv']=x.ex-x.ex; 
# home fixed effects: same home, different nights
m=smf.ols(a+'+C(home)',W[W.groupby('home').v.transform('nunique')>1]).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(W[W.groupby('home').v.transform('nunique')>1].home)[0]}); print('within same home',round(-m.params.v,2),round(1.96*m.bse.v,2),W[W.groupby('home').v.transform('nunique')>1].home.nunique())
# one value per home weight
W['wt']=1/W.groupby('home').d.transform('size'); m=smf.wls(a,W,weights=W.wt).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(W.home)[0]}); print('home-weighted',round(-m.params.v,2),round(1.96*m.bse.v,2))
for f0 in (0,20,60): W['ex2']=W.co2-(360+f0); W['v']=(W.ex2<200)*1; show(f'fixed base {360+f0}',W,a,'v')
W['v']=(W.ex<200)*1
for i,s in enumerate(('23-1','1-3','3-5','5-7')): W['s']=W[f't{i+1}']-W[f't{i}']; b,se=fit(W,'s~v+g8+t26','v'); print(s,round(-b,2),round(1.96*se,2))
m=smf.ols(a,W).fit(); print(m.params)
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import load,quietest
P=lambda L:.89/(1+np.exp((L-59.7)/8.8)); C=['lille','paris','strasbourg','rennes','lyon','toulouse','marseille']; o=[]
for v in (.02,.05,.1,.2,1):
  for c in C:
    B=np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]); D,A,N,_=load(c,'cont' if c=='lyon' else 'band'); q=quietest(A,N); pp=np.histogram(q,B)[0]/len(q); z=np.load(f'data/night/{c}_f{v}.npz',allow_pickle=True); k=np.digitize(z['qmin'],B)-1; s=np.bincount(k,minlength=len(pp))/len(k); a_=z['qmin']>=50; w=(pp/np.where(s>0,s,1))[k][a_]; L=z['L'][a_]; T=z['N'].mean(1)[:,a_]; cn=T[1]-T[2:]; r={}
    for d in (0,5,10,99):
      for nm,g in (('step',(L-d<50)*(L<900)*1.),('beh',np.where(L<900,P(np.where(L<900,L-d,0)),0))): g=np.c_[g,np.zeros(len(L))]; r[nm,d]=np.average(((g[:,:4]-g[:,1:]).T*cn).sum(0),weights=w)
    o.append(dict(f=v,ach=np.average(z['A'][0][a_],weights=w),**{f'{n}_{q}':r[n,e]-r[n,0] for n in('step','beh') for q,e in (('5',5),('10',10),('lost',99))}))
M=pd.DataFrame(o).groupby('f').mean(); print(M.round(3)); M0=pd.concat([pd.DataFrame(0,index=[0.],columns=M.columns),M])
for e in (.499,.72,1.06,1.40): f=np.interp(e,K[:,0],K[:,1]); print(e,round(f,3),{c:round(float(np.interp(f,M0.index,M0[c])),3) for c in M0})
