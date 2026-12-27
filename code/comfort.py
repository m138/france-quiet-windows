"""Share of dwellings without a window on a quiet side by national summer comfort rating, building conditions, neighborhood income, social housing, floor area, construction period, energy class and air conditioning. usage: comfort.py outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
O=sys.argv[1]; ad=ademe(); DEP=dict(lille=['59'],strasbourg=['67'],rennes=['35'],lyon=['69'],toulouse=['31'],marseille=['13']); I=pd.read_csv('data/extraM/filo_iris.csv',sep=';',dtype=str).set_index('IRIS').DISP_MED21; I=pd.to_numeric(I.str.replace(',','.'),errors='coerce'); L=[]
for c in C:
    D,A,N,W=load(c); B=pd.read_parquet(f'data/extraM/bg_{DEP[c][0]}.parquet'); x=B.reindex(D.bg); q=quietest(A,N); a=ad.reindex(D.identifiant_dpe); e=pd.read_parquet(f'data/bdnb/{DEP[c][0]}.parquet',columns=['identifiant_dpe','classe_bilan_dpe']).set_index('identifiant_dpe').classe_bilan_dpe.reindex(D.identifiant_dpe).values
    r=pd.DataFrame(dict(city=c,bg=D.bg.values,iris=x.code_iris.values,q=q,noac=D.type_generateur_climatisation.isna().values,area=D.surface_habitable_logement.values,yr=D.annee_construction_dpe.values,comfort=a.indicateur_confort_ete.values,trav=pd.to_numeric(a.logement_traversant,errors='coerce').values,ener=e,social=(pd.to_numeric(x.rpls_nb_log,errors='coerce')/pd.to_numeric(x.nb_log,errors='coerce')).fillna(0).values>=.5)); r['inc']=r.iris.map(I).values; r['adj_sides']=(A>0).sum(1); L.append(r)
X=pd.concat(L,ignore_index=True); X['nq']=X.q>=50; X['nq55']=X.q>=55; X['nq60']=X.q>=60; X['triple']=np.where(X.comfort.isna(),np.nan,(X.comfort=='insuffisant')&X.nq&X.noac); X['iris']=X.iris.fillna(X.bg); X.to_parquet('data/extraM/records_6.parquet')
print('income known',X.inc.notna().mean(),'social',X.groupby('city').social.mean().round(3).to_dict(),'comfort known',X.comfort.notna().mean())
u=X[X.inc.notna()].drop_duplicates(['city','iris'])   # fifths by number of dwellings within each city
X['income quintile in city']=X.groupby('city').inc.transform(lambda s:pd.qcut(s,5,labels=False,duplicates='drop'))+1; X['area']=pd.cut(X.area,[0,30,50,75,999],labels=['<30 m2','30-50','50-75','75+']).astype(str); X['built']=pd.cut(X.yr,[0,1947,1974,1989,2005,2100],labels=['-1947','1948-74','1975-89','1990-2005','2006-']).astype(str); X['tenure']=np.where(X.social,'social housing building','other'); X['energy class']=X.ener.astype(object); X['cooling']=np.where(X.noac,'no cooling recorded','cooling recorded'); X['summer comfort']=X.comfort; X['cross-ventilated']=X.trav
def ci(s,col,n=200):   # resample neighborhoods within each city and take the simple mean of the cities
    rng=np.random.default_rng(2); o=np.zeros(n)
    for c,g in s.groupby('city'): b=pd.factorize(g.iris)[0]; v=g[col].values.astype(float); k=~np.isnan(v); z=np.bincount(b[k],v[k],b.max()+1); m=np.bincount(b[k],minlength=b.max()+1); o+=[(lambda i:z[i].sum()/m[i].sum())(rng.integers(0,len(m),len(m))) for _ in range(n)]
    return 100*np.percentile(o/s.city.nunique(),[2.5,97.5])
r=[]
for k in ('all','summer comfort','cross-ventilated','income quintile in city','tenure','area','built','energy class','cooling'):
    X['all']='all'
    for l,s in X.groupby(k):
        if s.city.nunique()<len(C): print('skip',k,l,s.city.nunique()); continue
        g=s.groupby('city'); lo,hi=ci(s,'nq'); t=g.triple.mean(); tl,th=ci(s,'triple'); cm=g.nq.mean()*100; r.append(dict(by=k,level=l,n=len(s),share=100*(g.size()/X.groupby('city').size()).mean(),nq=cm.mean(),lo=lo,hi=hi,cmin=cm.min(),cmax=cm.max(),nq55=100*g.nq55.mean().mean(),nq60=100*g.nq60.mean().mean(),triple=100*t.mean(),tlo=tl,thi=th,low_comfort=100*g.comfort.apply(lambda v:(v=='insuffisant').sum()/v.notna().sum()).mean()))
T=pd.DataFrame(r).round(1); T.to_csv(O+'/groups.csv',index=False); pd.set_option('display.width',250); pd.set_option('display.max_columns',30); print(T.to_string(index=False))
Q=X[X['income quintile in city'].notna()].pivot_table(index='city',columns='income quintile in city',values='nq',aggfunc='mean')*100; Q.loc['mean of 6']=Q.mean(); print(Q.round(1)); Q.round(1).to_csv(O+'/income_by_city.csv')
W=X[X.comfort.notna()].groupby(['city','comfort']).nq.mean().unstack()*100; print(W.round(1)); W.round(1).to_csv(O+'/comfort_by_city.csv')
