"""Read only two tables from the BDNB ZIP file of each department by range requests, and keep the windows, shutters, air conditioning and insulation of each energy performance certificate of a dwelling in a multi-dwelling building. usage: bdnb_remote.py outdir DEP ..."""
import sys,io,zipfile,urllib.request,time,pandas as pd,os
U='https://open-data.s3.fr-par.scw.cloud/bdnb_millesime_2026-02-b/millesime_2026-02-b_dep{0}/open_data_millesime_2026-02-b_dep{0}_csv.zip'
class R(io.RawIOBase):
    def __init__(s,u,b=16<<20):
        s.u,s.p,s.b,s.c=u,0,b,(0,b'')
        with urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60) as r: s.n=int(r.headers['Content-Length'])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def readinto(s,buf):
        if s.p>=s.n: return 0
        a,d=s.c
        if not a<=s.p<a+len(d):
            for k in range(6):
                try:
                    e=min(s.n,s.p+s.b)-1; d=urllib.request.urlopen(urllib.request.Request(s.u,headers={'Range':f'bytes={s.p}-{e}'}),timeout=90).read(); break
                except Exception as x: time.sleep(2*(k+1)); d=b''
            if not d: raise IOError('range')
            a=s.p; s.c=(a,d)
        k=min(len(buf),a+len(d)-s.p); buf[:k]=d[s.p-a:s.p-a+k]; s.p+=k; return k
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest','surface_vitree_horizontal']
K=['identifiant_dpe','type_dpe','type_batiment_dpe','annee_construction_dpe','surface_habitable_logement','type_fermeture','type_generateur_climatisation','classe_inertie','traversant','type_isolation_plancher_haut','type_plancher_haut_deperditif','surface_plancher_haut_deperditif','type_isolation_mur_exterieur','classe_bilan_dpe','facteur_solaire_baie_vitree','presence_balcon']+V
def run(dep,od):
    t=time.time(); Z=zipfile.ZipFile(io.BufferedReader(R(U.format(dep)),1<<20))
    D=pd.concat([c[(c.type_dpe=='dpe arrêté 2021 3cl logement')&c.type_batiment_dpe.isin(['appartement','maison'])] for c in pd.read_csv(Z.open('csv/dpe_logement.csv'),sep=';',usecols=K,chunksize=200000,low_memory=False)])
    J=pd.concat([c[c.identifiant_dpe.isin(set(D.identifiant_dpe))] for c in pd.read_csv(Z.open('csv/rel_batiment_groupe_dpe_logement.csv'),sep=';',usecols=['identifiant_dpe','batiment_groupe_id','cle_interop_adr'],chunksize=400000,dtype=str)]).drop_duplicates('identifiant_dpe')
    J['com']=J.cle_interop_adr.str[:5]; D=D.merge(J[['identifiant_dpe','batiment_groupe_id','com']],on='identifiant_dpe'); D=D.drop(columns='type_dpe').drop_duplicates(['batiment_groupe_id','surface_habitable_logement']+V)
    for c in D.columns:
        if D[c].dtype==object: D[c]=D[c].astype('string')
    D.to_parquet(f'{od}/{dep}.parquet'); print(dep,len(D),D.com.nunique(),round(D.com.isna().mean(),3),round(time.time()-t),flush=True)
if __name__=='__main__':
    os.makedirs(sys.argv[1],exist_ok=True)
    for d in sys.argv[2:]:
        if os.path.exists(f'{sys.argv[1]}/{d}.parquet'): continue
        try: run(d,sys.argv[1])
        except Exception as x: print(d,'ERR',repr(x)[:200],flush=True)
