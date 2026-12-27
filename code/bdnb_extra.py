"""Center of the addresses of each municipality (Lambert-93) and the urban heat layer (grand_iris_icu) from BDNB. usage: bdnb_extra.py outdir DEP ..."""
import sys,os,io,zipfile,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from bdnb_remote import R,U
def run(d,od):
    Z=zipfile.ZipFile(io.BufferedReader(R(U.format(d),4<<20),1<<20))
    a=pd.read_csv(Z.open('csv/adresse.csv'),sep=';',usecols=['WKT','code_commune_insee'],dtype=str).dropna()
    xy=a.WKT.str.extract(r'\(([-\d.]+) ([-\d.]+)\)').astype(float); a['x'],a['y']=xy[0],xy[1]
    a.groupby('code_commune_insee').agg(x=('x','mean'),y=('y','mean'),n=('x','size')).to_csv(f'{od}/xy_{d}.csv')
    if 'csv/grand_iris_icu_sat4bdnb.csv' in Z.namelist(): open(f'{od}/icu_{d}.csv','wb').write(Z.read('csv/grand_iris_icu_sat4bdnb.csv'))
    print(d,'ok',flush=True)
if __name__=='__main__':
    os.makedirs(sys.argv[1],exist_ok=True)
    for d in sys.argv[2:]:
        if os.path.exists(f'{sys.argv[1]}/xy_{d}.csv'): continue
        try: run(d,sys.argv[1])
        except Exception as x: print(d,'ERR',repr(x)[:200],flush=True)
