"""Mean traffic by segment and hour for June to August 2026 from the permanent counters of the City of Paris (comptages-routiers-permanents, ODbL). Hours are aggregated in UTC and changed to summer time (UTC+2). usage: paris_hourly.py out.parquet"""
import sys,json,time,urllib.request,urllib.parse,pandas as pd
from concurrent.futures import ThreadPoolExecutor
U='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/comptages-routiers-permanents/records?'
def f(h):
    q=dict(select='avg(q) as q,count(q) as n',group_by='iu_ac',where=f"t_1h>=date'2026-06-01' and t_1h<date'2026-09-01' and hour(t_1h)={h}",limit=20000)
    for k in range(5):
        try: d=json.load(urllib.request.urlopen(U+urllib.parse.urlencode(q),timeout=80)); return pd.DataFrame(d['results']).assign(h=(h+2)%24)
        except Exception as e: x=e; time.sleep(3)
    raise x
with ThreadPoolExecutor(4) as p: D=pd.concat(p.map(f,range(24)))
D.to_parquet(sys.argv[1]); print(len(D),D.iu_ac.nunique()); print((D.q*D.n).groupby(D.h).sum().div(D.n.groupby(D.h).sum()).round(0).to_dict())
