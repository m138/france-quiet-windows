"""Energy performance certificates before duplicates are removed (BDNB 2026-02.b). usage: fetch_raw.py outdir"""
import sys,os,io,zipfile,concurrent.futures as cf,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdnb_remote import R,U
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; O=sys.argv[1]
def run(d):
    p=f'{O}/raw_{d}.parquet'
    if os.path.exists(p): return d
    Z=zipfile.ZipFile(io.BufferedReader(R(U.format(d),16<<20),1<<20)); D=pd.concat([c[(c.type_dpe=='dpe arrêté 2021 3cl logement')&(c.type_batiment_dpe=='appartement')] for c in pd.read_csv(Z.open('csv/dpe_logement.csv'),sep=';',usecols=['identifiant_dpe','type_dpe','type_batiment_dpe','surface_habitable_logement']+V,chunksize=200000,low_memory=False)])
    J=pd.concat([c[c.identifiant_dpe.isin(set(D.identifiant_dpe))] for c in pd.read_csv(Z.open('csv/rel_batiment_groupe_dpe_logement.csv'),sep=';',usecols=['identifiant_dpe','batiment_groupe_id'],chunksize=400000,dtype=str)]).drop_duplicates('identifiant_dpe'); D=D.merge(J,on='identifiant_dpe').rename(columns={'batiment_groupe_id':'bg'}); D[V]=D[V].fillna(0); s=D[V].sum(axis=1); D=D[(s>0)&(s<60)]; D.drop(columns=['type_dpe','type_batiment_dpe']).to_parquet(p); return d
with cf.ThreadPoolExecutor(3) as E:
    for d in E.map(run,['59','75','67','35','69','31','13']): print(d,'ok',flush=True)
