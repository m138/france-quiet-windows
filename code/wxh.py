"""Temperature, dew point, wind, global radiation and cloud cover for May to August 2026 from the hourly observations of Météo-France. usage: wxh.py outdir DEP ..."""
import sys,subprocess,io,pandas as pd
from concurrent.futures import ThreadPoolExecutor
B='https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/BASE/HOR/H_{}_latest-2025-2026.csv.gz'; U=['NUM_POSTE','NOM_USUEL','LAT','LON','ALTI','AAAAMMJJHH','T','TD','FF','GLO','GLO2','DIF','DIF2','N']
def g(d):
    r=subprocess.run(['curl','-sf','-m','200','--retry','3',B.format(d)],capture_output=True,check=True); c=pd.read_csv(io.BytesIO(r.stdout),sep=';',compression='gzip',usecols=U,dtype={'NUM_POSTE':str})
    c=c[c.AAAAMMJJHH.between(2026052000,2026090100)]; c.to_parquet(f'{sys.argv[1]}/{d}.parquet'); s=c.groupby(['NOM_USUEL','LAT','LON','ALTI'])[['T','FF','GLO','GLO2','DIF','N']].count(); return d,s[s.GLO+s.GLO2>2000]
with ThreadPoolExecutor(3) as e:
    for d,s in e.map(g,sys.argv[2:]): print(d); print(s.to_string())
