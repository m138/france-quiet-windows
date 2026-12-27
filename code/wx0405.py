"""Hourly temperature and wind by department for May to September 2004 and 2005 (median of the stations below 500 m). usage: wx0405.py outdir DEP ..."""
import sys,subprocess,io,pandas as pd
from concurrent.futures import ProcessPoolExecutor
B='https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/BASE/HOR/H_{}_2000-2009.csv.gz'
def g(d):
    try:
        p=subprocess.Popen(f"curl -sf -m 300 --retry 3 {B.format(d)} | gzip -dc | awk -F';' 'NR==1||($6>=2004050100&&$6<=2004093023)||($6>=2005050100&&$6<=2005093023)'",shell=True,stdout=subprocess.PIPE); o=[]
        for c in pd.read_csv(p.stdout,sep=';',usecols=['NUM_POSTE','ALTI','AAAAMMJJHH','T','FF'],chunksize=300000): o.append(c[(c.ALTI<500)&c['T'].notna()])
        x=pd.concat(o).groupby('AAAAMMJJHH')[['T','FF']].median(); x['dep']=d; x.to_parquet(f'{sys.argv[1]}/{d}.parquet'); return d,len(x)
    except Exception as e: return d,repr(e)[:80]
if __name__=='__main__':
    with ProcessPoolExecutor(4) as e:
        for r in e.map(g,sys.argv[2:]): print(*r,flush=True)
