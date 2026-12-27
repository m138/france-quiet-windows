"""Recalculation of the national summer rating "good" from window area, shutters, heat capacity and fixed ceiling fans, following Annex 9 of the order of March 31, 2021. Roof insulation is not available and is left to the official rating.
strict = officially good and also satisfies the recalculated conditions. free = satisfies the recalculated conditions other than the roof (the official rating is not used). usage: comfort_recalc.py outdir"""
import sys,numpy as np,pandas as pd
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; O=sys.argv[1]; R=[]
P=dict(lille='59',strasbourg='67',rennes='35',lyon='69',toulouse='31',marseille='13')
for c,d in P.items():
    D=pd.read_parquet(f'data/out/{c}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D[D.surface_habitable_logement>8]; a=D[V].fillna(0).values; g=a>0
    F=pd.read_parquet(f'data/out/{c}_pts.parquet'); B=pd.read_parquet(f'data/noise/{c}.parquet').band.values; F['n']=np.where(np.isnan(B),np.nan,np.where(B<50,42.5,B+2.5)); F=F.dropna(subset=['n']); k=D.bg.value_counts(); F=F[F.bg.isin(k[k>=5].index)]; F['q']=np.round(F.naz/90).astype(int)%4
    G=[F.bg,F.q]; w=F.w.groupby(G).sum(); n=10*np.log10((10**(F.n/10)*F.w).groupby(G).sum()/w); n=n[w>=4].unstack().reindex(columns=range(4)).reindex(D.bg).values; ok=~(g&np.isnan(n)).any(1)&g.any(1); q=np.where(g,n,99).min(1)
    J=pd.read_parquet(f'data/ademe/{d}.parquet').drop_duplicates('numero_dpe').set_index('numero_dpe').reindex(D.identifiant_dpe)
    num=lambda s:pd.to_numeric(J[s],errors='coerce').fillna(0).values==1
    s=D.type_fermeture.astype('string').str.lower(); shut=(~(s.isna()|s.str.contains('abs.?ence',na=False))).values.astype(bool); esw=a[:,1:].sum(1)/a.sum(1).clip(1e-9); prot=shut|(esw==0); prot2=num('protection_solaire_exterieure'); trav=(a.max(1)/a.sum(1).clip(1e-9))<.75; heavy=D.classe_inertie.astype('string').str.contains('ourde',na=False).values.astype(bool); fan=num('presence_brasseur_air')
    good=(J.indicateur_confort_ete=='bon').values; two=(trav*1+heavy*1+fan*1)>=2; rated=J.indicateur_confort_ete.notna().values
    for l,m in (('official good',good),('strict',good&prot&prot2&two),('free',rated&prot&two)):
        m=m&ok; R.append(dict(city=c,case=l,n=int(m.sum()),all50=100*(q[m]>=50).mean(),all55=100*(q[m]>=55).mean()))
    R.append(dict(city=c,case='agreement: official good that also meet recalculated rules',n=int((good&ok).sum()),all50=100*(good&ok&prot&two).sum()/(good&ok).sum()))
R=pd.DataFrame(R); M=R.groupby('case',sort=False)[['n','all50','all55']].mean().reset_index(); M.insert(0,'city','mean of 6'); R=pd.concat([R,M]).round(1); R.to_csv(O+'/comfort_recalc.csv',index=False); print(R.to_string(index=False))
