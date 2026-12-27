"""National summer comfort rating (ADEME; bon/moyen/insuffisant = good/medium/insufficient) and whether all windows of a dwelling face 50 dB or more at night. Includes oblique buildings. usage: comfort_noise.py outdir (needs data/ademe)"""
import sys,glob,numpy as np,pandas as pd
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; O=sys.argv[1]; R=[]
A=pd.concat([pd.read_parquet(f) for f in glob.glob('data/ademe/*.parquet')]).drop_duplicates('numero_dpe').set_index('numero_dpe'); rng=np.random.default_rng(1)
for c in ['lille','strasbourg','rennes','lyon','toulouse','marseille']:
    D=pd.read_parquet(f'data/out/{c}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D[D.surface_habitable_logement>8]; g=D[V].fillna(0).values>0
    F=pd.read_parquet(f'data/out/{c}_pts.parquet'); B=pd.read_parquet(f'data/noise/{c}.parquet').band.values; F['n']=np.where(np.isnan(B),np.nan,np.where(B<50,42.5,B+2.5)); F=F.dropna(subset=['n']); k=D.bg.value_counts(); F=F[F.bg.isin(k[k>=5].index)]; F['q']=np.round(F.naz/90).astype(int)%4
    G=[F.bg,F.q]; w=F.w.groupby(G).sum(); n=10*np.log10((10**(F.n/10)*F.w).groupby(G).sum()/w); n=n[w>=4].unstack().reindex(columns=range(4)).reindex(D.bg).values; ok=~(g&np.isnan(n)).any(1)&g.any(1)
    X=pd.DataFrame(dict(bg=D.bg[ok],id=D.identifiant_dpe[ok],q=np.where(g[ok],n[ok],99).min(1),ac=D.type_generateur_climatisation[ok].notna())); J=A.reindex(X.id); X['comfort']=J.indicateur_confort_ete.values; X['trav']=pd.to_numeric(J.logement_traversant,errors='coerce').values; X['meth']=J.methode_application_dpe.values
    b=dict(city=c,records=len(X),found=100*X.id.isin(A.index).mean(),rated=100*X.comfort.notna().mean()); Y=X[X.comfort.notna()]
    def add(lab,m):
        b_=pd.factorize(m.bg)[0]; z=np.c_[np.bincount(b_),np.bincount(b_,m.q>=50)]; bs=[(lambda s:100*s[:,1].sum()/s[:,0].sum())(z[rng.integers(0,len(z),len(z))]) for _ in range(200)] if len(z)>1 else [np.nan]
        R.append({**b,'group':lab,'n':len(m),'share_of_rated':100*len(m)/len(Y),'all50':100*(m.q>=50).mean(),'lo':np.percentile(bs,2.5),'hi':np.percentile(bs,97.5),'all55':100*(m.q>=55).mean(),'all50_noAC':100*((m.q>=50)&~m.ac).mean()})
    for l in ('bon','moyen','insuffisant'): add(l,Y[Y.comfort==l])
    add('cross-ventilated',Y[Y.trav==1]); add('good and cross-ventilated',Y[(Y.trav==1)&(Y.comfort=='bon')]); add('good, individual assessment only',Y[(Y.comfort=='bon')&(Y.meth=='dpe appartement individuel')])
R=pd.DataFrame(R); M=R.groupby('group',sort=False).mean(numeric_only=True).reset_index(); M.insert(0,'city','mean of 6'); R=pd.concat([R,M]).round(1); R.to_csv(O+'/comfort_noise.csv',index=False); pd.set_option('display.width',250); print(R.to_string(index=False))
