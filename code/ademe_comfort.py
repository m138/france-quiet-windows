"""National summer comfort rating of dwellings in multi-dwelling buildings by department, from the ADEME energy performance certificates (dpe03existant, Licence Ouverte 2.0). usage: ademe_comfort.py outdir DEP ..."""
import sys,json,time,urllib.request,urllib.parse,os,pandas as pd
from concurrent.futures import ThreadPoolExecutor
U='https://data.ademe.fr/data-fair/api/v1/datasets/dpe03existant/lines?'; S='numero_dpe,indicateur_confort_ete,logement_traversant,presence_brasseur_air,protection_solaire_exterieure,methode_application_dpe'
def get(u):
    for k in range(7):
        try: return json.load(urllib.request.urlopen(u,timeout=90))
        except Exception as x: time.sleep(3*(k+1)); e=x
    raise e
def run(d,o):
    f=f'{o}/{d}.parquet'
    if os.path.exists(f): return
    u=U+urllib.parse.urlencode(dict(size=10000,qs=f'code_departement_ban:"{d}" AND type_batiment:appartement',select=S)); R=[]; n=None
    while u:
        j=get(u); n=n or j.get('total'); R+=j['results']; u=j.get('next') if j['results'] else None
    D=pd.DataFrame(R).drop(columns='_score',errors='ignore'); D.to_parquet(f); print(d,n,len(D),D.indicateur_confort_ete.value_counts(dropna=False).to_dict(),flush=True)
if __name__=='__main__':
    o=sys.argv[1]; os.makedirs(o,exist_ok=True)
    with ThreadPoolExecutor(4) as p: list(p.map(lambda d:run(d,o),sys.argv[2:]))
