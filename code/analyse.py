"""Noise by floor (Lyon): comparison at 4 m, reading of the floor, and share of dwellings without a window on a quiet side. usage: analyse.py outdir model.parquet label
Reads data/floor/lyon_floor.parquet (floor of each dwelling taken from the certificates); this file is not distributed because it contains address information."""
import sys,re,numpy as np,pandas as pd
O,MF,LAB=sys.argv[1:4]; V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; rng=np.random.default_rng(0)
def lv(s):
    s=s.lower().replace('é','e').replace('è','e').replace('ê','e')
    if re.search(r'etage\s*:?\s*(nc|na)\b',s): return np.nan
    m=re.search(r'\b(\d{1,2})\s*(?:er|ere|e|eme|nd|nde|ieme|°)\s*(?:et\.?|etg|etage)\b',s) or re.search(r'\b(?:etage|etg|niveau)\s*:?\s*(?:n°)?\s*(\d{1,2})(?!\d)',s) or re.search(r'^\s*(\d{1,2})\s*(?:er|ere|e|eme|nd)\s*;?\s*$',s)
    if m: return float(m[1]) if int(m[1])<=40 else np.nan
    return 0. if re.search(r'\brdc\b|rez[ -]de|\brdj\b',s) else np.nan
A=pd.read_parquet('data/floor/lyon_floor.parquet').drop_duplicates('numero_dpe'); A['t']=[lv(s) if isinstance(s,str) else np.nan for s in A.complement_adresse_logement]; e=A.numero_etage_appartement.where(A.numero_etage_appartement>0); both=A.t.notna()&e.notna(); print(LAB,'text vs field, n',both.sum(),'same',round((A.t==e)[both].mean(),3)); A['k']=A.t.fillna(e)
D=pd.read_parquet('data/out/lyon_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D[D.surface_habitable_logement>8]; k5=D.bg.value_counts(); D=D[D.bg.isin(k5[k5>=5].index)]; D=D.merge(A[['numero_dpe','k']].rename(columns={'numero_dpe':'identifiant_dpe'}),on='identifiant_dpe',how='left')
F=pd.read_parquet('data/out/lyon_pts.parquet'); F['n']=pd.read_parquet('data/noise/lyon.parquet').ln.values; M=pd.read_parquet(MF); u=(M.m4>-50).values&F.n.notna().values; F['near']=F.n>0
# --- comparison at 4 m ---
z=F.assign(m=M.m4.values)[u]; b=(z.m-z.n).median(); r=z.m-z.n
print('4 m: n',len(z),'r',round(z[['m','n']].corr().iloc[0,1],3),'rank r',round(z[['m','n']].corr('spearman').iloc[0,1],3),'median diff',round(b,1),'IQR',np.percentile(r-b,[25,75]).round(1),'MAE after offset',round((r-b).abs().mean(),1)); print(z.assign(band=pd.cut(z.n,[0,40,45,50,55,60,65,90]),d=r-b).groupby('band',observed=True).d.agg(['size','median','std']).round(1).to_string())
g=z.groupby('bg'); zz=pd.DataFrame(dict(m=z.m-g.m.transform('mean'),n=z.n-g.n.transform('mean'))); print('within building r',round(zz.corr().iloc[0,1],3))
# --- values by height: matched to the public value at 4 m (the missing part is treated as a uniform component such as reflections) ---
E=lambda a:10**(np.asarray(a,float)/10)
m4=E(M.m4)*10**(-b/10); off=E(F.n); s=np.minimum(1,off/np.maximum(m4,1e-12)); res=np.maximum(off-m4*s,0); FL=[f'f{i}' for i in range(11)]
main={c:10*np.log10(np.maximum(E(M[c])*10**(-b/10)*s+res,1e-3)) for c in FL}; diff={c:F.n.values+np.where(u,(M[c]-M.m4).values,0) for c in FL}; half={c:(main[c]+F.n.values)/2 for c in FL}
F['q']=np.round(F.naz/90).astype(int)%4; ok=F.n.notna()&F.bg.isin(D.bg); ex=F.n>=50
print('mean change from 4 m, by floor'); print(pd.DataFrame({'exposed walls (>=50)':[(main[c]-F.n)[ok&ex].mean() for c in FL],'quiet walls (<50)':[(main[c]-F.n)[ok&~ex].mean() for c in FL],'quiet, difference only':[(diff[c]-F.n)[ok&~ex].mean() for c in FL]},index=FL).round(1).T.to_string())
def side(v):
    X=F[ok]; e=pd.Series(E(v)[ok.values]*X.w.values,X.index); w=X.w.groupby([X.bg,X.q]).sum(); n=10*np.log10(e.groupby([X.bg,X.q]).sum()/w); return n[w>=4].unstack().reindex(columns=range(4))
base=side(F.n.values); ix=D.bg; gl=D[V].fillna(0).values>0; B=base.reindex(ix).values; use=~(gl&np.isnan(B)).any(1)&gl.any(1); hb=F.groupby('bg').h.max().reindex(ix).values; kk=D.k.values; fl=use&(kk>=0)&(3*kk+1.5<=hb+1.5); print('records used',use.sum(),'floor known',(use&(kk>=0)).sum(),'and fits the building height',fl.sum())
mn=lambda N,sel:np.where(gl[sel],N[sel],999).min(1); ki=np.clip(np.nan_to_num(kk),0,10).astype(int); R=[]
def ap(T):
    S=np.stack([side(T[c]).reindex(ix).values for c in FL]); return S[ki,np.arange(len(ix))]
q0=mn(B,fl); bgc=pd.factorize(ix[fl])[0]; one=gl[fl].sum(1)==1; kf=ki[fl]; cl=pd.cut(kf,[-1,0,2,5,20],labels=['0','1-2','3-5','6+'])
def ci(d): 
    s=np.bincount(bgc,d); c=np.bincount(bgc); bs=[(lambda i:100*s[i].sum()/c[i].sum())(rng.integers(0,len(c),len(c))) for _ in range(500)]; return np.percentile(bs,[2.5,97.5]).round(1)
print('all records, 4 m',round(100*(mn(B,use)>=50).mean(),1))
for nme,T in dict(main=main,difference_only=diff,half=half).items():
    q=mn(ap(T),fl)
    for t in (50,55): R.append(dict(model=LAB,case=nme,threshold=t,n=int(fl.sum()),at4m=100*(q0>=t).mean(),by_floor=100*(q>=t).mean(),change=100*((q>=t).mean()-(q0>=t).mean()),ci=ci((q>=t)*1.-(q0>=t)),leaves=100*((q0>=t)&(q<t)).mean(),enters=100*((q0<t)&(q>=t)).mean(),one4=100*(q0[one]>=t).mean(),one_f=100*(q[one]>=t).mean()))
    if nme!='half': print(nme); print(pd.DataFrame(dict(cl=cl,a=q0>=50,b=q>=50,c5=q>=55)).groupby('cl',observed=True).agg(n=('a','size'),at4m=('a','mean'),by_floor=('b','mean'),by_floor55=('c5','mean')).round(3).to_string())
R=pd.DataFrame(R).round(1); print(R.to_string(index=False)); R.to_csv(f'{O}/floor_result_{LAB}.csv',index=False)
