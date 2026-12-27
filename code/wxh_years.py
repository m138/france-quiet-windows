"""Hourly observations of Météo-France by year (May 20 to September 1), stored as {outdir}/{year}/{department}.parquet. The columns are the same as in wxh.py. usage: wxh_years.py outdir DEP ..."""
import sys,os,subprocess,pandas as pd
from concurrent.futures import ProcessPoolExecutor
B='https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/BASE/HOR/H_{}_{}.csv.gz'; U=['NUM_POSTE','NOM_USUEL','LAT','LON','ALTI','AAAAMMJJHH','T','TD','FF','GLO','GLO2','DIF','DIF2','N']
P={'previous-2020-2024':range(2020,2025),'latest-2025-2026':[2025,2026],'2010-2019':[2019]}; O=sys.argv[1]
def g(a):
    d,k=a
    try:
        p=subprocess.Popen(f"curl -sf -m 900 --retry 3 {B.format(d,k)} | gzip -dc | awk -F';' 'NR==1||($6>=2019000000&&$6%1000000>=52000&&$6%1000000<=90100)'",shell=True,stdout=subprocess.PIPE); o=[]
        for c in pd.read_csv(p.stdout,sep=';',usecols=U,dtype={'NUM_POSTE':str},chunksize=200000): o.append(c)
        x=pd.concat(o); y=x.AAAAMMJJHH//1000000
        for i in P[k]: os.makedirs(f'{O}/{i}',exist_ok=True); x[y==i].to_parquet(f'{O}/{i}/{d}.parquet')
        return d,k,{i:int((y==i).sum()) for i in P[k]}
    except Exception as e: return d,k,repr(e)[:150]
if __name__=='__main__':
    with ProcessPoolExecutor(4) as e:
        for r in e.map(g,[(d,k) for d in sys.argv[2:] for k in P]): print(*r,flush=True)
