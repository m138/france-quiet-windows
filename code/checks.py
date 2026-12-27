"""Checks of the share of dwellings without a window on a quiet side: meaning of the mean, effect of 5 dB bands, façade orientation, duplicate records, and reassignment of orientations. usage: checks.py outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
O=sys.argv[1]; ad=ademe(); pd.set_option('display.width',250); pd.set_option('display.max_columns',40); Z={c:load(c) for c in C}
def save(T,f,nd=2): T=pd.DataFrame(T).round(nd); T.to_csv(f'{O}/{f}.csv',index=False); print('\n##',f); print(T.to_string(index=False))
def m7(T,k): T=pd.DataFrame(T); M=T.groupby(k,sort=False).mean(numeric_only=True).reset_index(); M.insert(0,'city','mean of 6'); return pd.concat([T,M])
# 1 meaning of the mean
r=[]; 
for c,(D,A,N,W) in Z.items(): q=quietest(A,N)>=50; b=np.nanmin(N,1)<50; r.append(dict(city=c,n=len(D),noquiet=q.mean()*100,noquiet_bldg_quiet=(q&b).mean()*100,noquiet_bldg_none=(q&~b).mean()*100,within=100*(q&b).sum()/q.sum(),all55=100*(quietest(A,N)>=55).mean()))
T=pd.DataFrame(r); w=T.n/T.n.sum(); m=T.mean(numeric_only=True); T=pd.concat([T,pd.DataFrame([dict(city='mean of 6',**m),dict(city='pooled records',n=T.n.sum(),**{k:(T[k]*w).sum() for k in ('noquiet','noquiet_bldg_quiet','noquiet_bldg_none','all55')})])]); T['within_equal_city_weight']=100*T.noquiet_bldg_quiet/T.noquiet; save(T,'decomposition',4)   # 4 decimals: Fig. 2 and Table 1 round this file again
# 2 effect of the bands (Lyon) and of the value below 50 dB
r=[]
for lab,mode,low in [('continuous map','cont',0),('continuous, <50 set to 47.5','fine',47.5)]+[(f'continuous map cut into 5 dB bands, <50 = {l}','cband',l) for l in (40,42.5,45,47.5,49)]+[(f'public 5 dB band map, <50 = {l}','band',l) for l in (40,42.5,45,47.5,49)]:
    D,A,N,W=load('lyon',mode,low); q=quietest(A,N); r.append(dict(case=lab,n=len(D),all50=100*(q>=50).mean(),cut5=100*(q>=55).mean()))
save(r,'lyon_banding'); r=[]
for l in (40,42.5,45,47.5,49):
    for c in C: D,A,N,W=load(c,'band',l); q=quietest(A,N); b=np.nanmin(N,1)<50; r.append(dict(city=c,low=l,all50=100*(q>=50).mean(),cut5=100*(q>=55).mean(),ratio5=(q>=55).mean()/(q>=50).mean(),bldg_quiet=100*b[q>=50].mean()))
save(m7(r,['low']),'low_value')
# 3 assignment of orientations
r=[]
for w_ in ('low','near','high'):
    for c in C: D,A,N,W=load(c,wall=w_); q=quietest(A,N); cf=ad.indicateur_confort_ete.reindex(D.identifiant_dpe).values; b=np.nanmin(N,1)<50; g=cf=='bon'; r.append(dict(city=c,wall=w_,all50=100*(q>=50).mean(),cut5=100*(q>=55).mean(),relative_cut5=100*(1-(q>=55).mean()/(q>=50).mean()),good=100*(q[g]>=50).mean(),good_over_all=(q[g]>=50).mean()/(q>=50).mean(),bldg_quiet=100*b[q>=50].mean()))
save(m7(r,['wall']),'wall_assignment')
# 4 duplicate records
DEP=dict(lille=['59'],strasbourg=['67'],rennes=['35'],lyon=['69'],toulouse=['31'],marseille=['13']); r=[]
fl=pd.read_parquet('data/floor/lyon_floor.parquet').drop_duplicates('numero_dpe').set_index('numero_dpe')
for c in C:
    U=pd.read_parquet(f'data/extraM/raw_{DEP[c][0]}.parquet'); P=set(pd.read_parquet(f'data/out/{c}_pts.parquet',columns=['bg']).bg); U=U[U.bg.isin(P)]; B=pd.read_parquet(f'data/extraM/bg_{DEP[c][0]}.parquet').nb_log
    def ad1(lab,D,A,N,wt=None): q=quietest(A,N); wt=np.ones(len(D)) if wt is None else wt; r.append(dict(city=c,case=lab,n=len(D),bldg=D.bg.nunique(),all50=100*(wt*(q>=50)).sum()/wt.sum(),cut5=100*(wt*(q>=55)).sum()/wt.sum()))
    D,A,N,W=Z[c]; ad1('current',D,A,N); e=load(c,D=U); ad1('no removal',*e[:3]); nl=pd.to_numeric(B.reindex(D.bg),errors='coerce').values; k=D.groupby('bg').bg.transform('size').values; ok=nl>=1; ad1('weighted by registered dwellings',D[ok],A[ok],N[ok],(nl/k)[ok]); wt=(nl/k); ad1('same buildings, unweighted',D[ok],A[ok],N[ok])
    if c=='lyon': x=U.copy(); f=fl.reindex(x.identifiant_dpe); x['f']=f.complement_adresse_logement.fillna('').astype(object).str.lower().str.extract(r'(rdc|\d+)\s*(?:er|e|è|eme|ème|ième)?\s*(?:etage|étage|etg)?')[0].fillna('?').values; x=x.drop_duplicates(['bg','surface_habitable_logement','f']+V); ad1('floor text also used',*load(c,D=x)[:3])
save(m7(r,['case']),'duplicates')
# 5 reassignment: the pattern of window orientations (adjacent, opposite) is kept and rotated. Only rotations for which the building has all façades, weighted by the sum of their wall lengths
r=[]; E=[0,1948,1975,1990,2006,2100]
for c,(D,A,N,W) in Z.items():
    g=A>0; e=~np.isnan(N); P=[];T5=[]
    for k in range(4): h=np.roll(g,k,1); v=~(h&~e).any(1); P.append(np.where(v,(np.nan_to_num(W)*h).sum(1),0)); T5.append(np.where(h,np.nan_to_num(N,nan=999),999).min(1)>=50)
    P=np.array(P); T5=np.array(T5); ex=(P*T5).sum(0)/P.sum(0); ac=quietest(A,N)>=50; y=np.digitize(D.annee_construction_dpe.fillna(0),E)
    for lab,m in [('all',np.ones(len(D),bool)),('1 side',g.sum(1)==1),('2 sides',g.sum(1)==2),('2 opposite',(g.sum(1)==2)&((g[:,0]&g[:,2])|(g[:,1]&g[:,3])))]+[(f'built {a}-{b}',y==i) for i,(a,b) in enumerate(zip(E[:-1],E[1:]),1)]:
        bs=boot(D.bg[m],(ac-ex)[m]); r.append(dict(city=c,group=lab,n=int(m.sum()),actual=100*ac[m].mean(),rotated=100*ex[m].mean(),diff=100*(ac-ex)[m].mean(),lo=100*np.percentile(bs,2.5),hi=100*np.percentile(bs,97.5)))
save(m7(r,['group']),'rotation')
