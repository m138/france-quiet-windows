"""Hourly wind direction DD (degrees, from) and speed FF from Météo-France. usage: winddir.py out.parquet"""
import sys,io,gzip,urllib.request,pandas as pd
from concurrent.futures import ThreadPoolExecutor
B='https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/BASE/HOR/H_{}_latest-2025-2026.csv.gz'
def one(d):
    b=urllib.request.urlopen(B.format(d),timeout=300).read(); r=[]
    for x in pd.read_csv(io.BytesIO(b),sep=';',compression='gzip',usecols=lambda c:c.strip() in ('NUM_POSTE','AAAAMMJJHH','DD','FF'),chunksize=200000): r.append(x[(x.AAAAMMJJHH>=2026052000)&(x.AAAAMMJJHH<=2026090100)])
    return pd.concat(r)
with ThreadPoolExecutor(3) as ex: R=pd.concat(ex.map(one,['13','31','35','59','67','69','75','92','94']))
R.to_parquet(sys.argv[1]); print(R.describe().to_string(),R.DD.isna().mean())
