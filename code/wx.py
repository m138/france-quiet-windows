"""Daily maximum and minimum temperature for May to October since 2019 from the daily observations of Météo-France by department. usage: wx.py outdir DEP ..."""
import sys,os,io,subprocess,pandas as pd
B='https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/BASE/QUOT/Q_{}_{}_RR-T-Vent.csv.gz'
od=sys.argv[1]; os.makedirs(od,exist_ok=True)
for d in sys.argv[2:]:
    if os.path.exists(f'{od}/{d}.parquet'): continue
    o=[]
    for k in ('previous-1950-2024','latest-2025-2026'):
        r=subprocess.run(['curl','-sf','-m','120','--retry','3',B.format(d,k)],capture_output=True)
        if r.returncode: print(d,k,'ERR',r.returncode,flush=True); break
        for c in pd.read_csv(io.BytesIO(r.stdout),sep=';',compression='gzip',usecols=['NUM_POSTE','LAT','LON','ALTI','AAAAMMJJ','TN','TX'],dtype={'NUM_POSTE':str},chunksize=500000):
            c=c[(c.AAAAMMJJ>=20190101)&(c.AAAAMMJJ//100%100).between(5,10)].dropna(subset=['TN','TX']); o.append(c)
    else: pd.concat(o).to_parquet(f'{od}/{d}.parquet'); print(d,'ok',flush=True)
