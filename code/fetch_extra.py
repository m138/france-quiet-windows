"""IRIS code, number of registered dwellings and social housing of each building (BDNB 2026-02.b), income by IRIS (INSEE Filosofi 2021), and the reduced speed zones of Lyon (Grand Lyon). usage: fetch_extra.py outdir [DEP ...]"""
import sys,os,io,re,json,zipfile,urllib.request,concurrent.futures as cf,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdnb_remote import R,U
O=sys.argv[1]; os.makedirs(O,exist_ok=True); D=sys.argv[2:] or ['59','75','92','93','94','67','35','69','31','13']
def dep(d):
    p=f'{O}/bg_{d}.parquet'
    if os.path.exists(p): return d
    Z=zipfile.ZipFile(io.BufferedReader(R(U.format(d),16<<20),1<<20)); rd=lambda f,c:pd.read_csv(Z.open(f'csv/{f}.csv'),sep=';',usecols=['batiment_groupe_id']+c,dtype=str).drop_duplicates('batiment_groupe_id').set_index('batiment_groupe_id')
    X=rd('batiment_groupe',['code_iris','s_geom_groupe']).join(rd('batiment_groupe_ffo_bat',['nb_log','nb_niveau'])).join(rd('batiment_groupe_rpls',['nb_log','dans_qpv']).add_prefix('rpls_')); X.to_parquet(p); return d
def get(u): return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=120).read()
def inc():
    h=get('https://www.insee.fr/fr/statistiques/8229323').decode('utf8','replace'); L=sorted(set(re.findall(r'/fr/statistiques/fichier/8229323/[^"\s]+',h))); print(L)
    for l in L:
        if 'DISP' in l and 'csv' in l.lower():
            z=zipfile.ZipFile(io.BytesIO(get('https://www.insee.fr'+l)))
            for n in z.namelist():
                b=z.read(n); print(n,len(b),b[:300])
                if n.lower().endswith('.csv') and not n.lower().startswith('meta'): open(f'{O}/filo_iris.csv','wb').write(b)
def zone():
    s,o=[],0
    while 1:
        j=json.loads(get(f'https://download.data.grandlyon.com/wfs/grandlyon?SERVICE=WFS&VERSION=2.0.0&request=GetFeature&typename=metropole-de-lyon:pvo_patrimoine_voirie.pvozoneapaisee&SRSNAME=EPSG:2154&outputFormat=application/json&startIndex={o}&count=1000&sortby=gid'))['features']; s+=j; o+=len(j)
        if len(j)<1000: break
    json.dump(s,open(f'{O}/zoneapaisee.json','w')); print('zones',len(s),s[0]['properties'],s[0]['geometry']['type'])
with cf.ThreadPoolExecutor(5) as E:
    f={E.submit(g,*a):n for n,g,a in [('inc',inc,()),('zone',zone,())]+[(d,dep,(d,)) for d in D]}
    for x in cf.as_completed(f):
        try: x.result(); print(f[x],'ok',flush=True)
        except Exception as e: print(f[x],'ERR',repr(e)[:300],flush=True)
