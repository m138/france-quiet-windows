"""Room temperature with other treatments of wind. Uses rooms_cut.py and changes only the wind. Cases: open, shut, n5 (5 dB reduction) and n0 (present).
ref = main calculation (hourly wind speed at the airport, constant pressure coefficient difference of 0.5 for cross-flow, no wind direction), calm = no wind (temperature difference only), half = half the wind speed, double = twice, mean = constant mean speed, dir = hourly pressure coefficient difference from wind direction and window orientation.
Pressure coefficients (angle between wind and wall normal 0, 45, 90, 135, 180 degrees): 0.4, 0.1, -0.3, -0.35, -0.2 (assumed typical values for low-rise buildings surrounded by buildings of the same height). usage: rooms_wind.py CITY n outdir variant"""
import sys,os
v=sys.argv[4]; H0=os.path.dirname(os.path.abspath(__file__)); s=open(H0+'/rooms_cut.py').read()
def r(a,b):
    global s; assert s.count(a)==1,(s.count(a),a[:70]); s=s.replace(a,b)
r("CUT=(0,1,2,3,5,10) if LY else (0,5,10); NS=['open','shut']+[f'n{d}' for d in CUT]+([f'h{d}' for d in CUT]+[f'b{d}' for d in CUT]+['dawn'] if LY else [])","CUT=(0,5); NS=['open','shut','n0','n5']")
r("var=sys.argv[4] if len(sys.argv)>4 else 'f0.05'","var='f0.05'; WV=sys.argv[4]")
r("R.to_parquet(f'{O}/{CITY}_{var}.parquet')","R.to_parquet(f'{O}/{CITY}_{WV}.parquet')")
s=s.replace('rp("fo=.25*(","fo=.25*(") ; exec(src)','''
if WV!='ref' and WV!='dir': rp("info.update(out_night_hw","info.update(ff=1,out_night_hw"); rp("T,Q=solve(ta,cl['sky'],cl['ff'],","T,Q=solve(ta,cl['sky'],"+{'calm':"cl['ff']*0","half":"cl['ff']*.5","double":"cl['ff']*2.","mean":"np.full(len(ta),cl['ff'][night&hw].mean())"}[WV]+",")
if WV=='dir':
    rp("return A,.6*.4*np.sqrt(.5)*x","ii=np.argsort(-a,1)[:,:2]; return A,.6*.4*x,ii")
    rp("cr=[TB[h][1] if x else AL[1] for x,h in zip(night,hr)];","SR=[(TB[h] if x else AL) for x,h in zip(night,hr)]; KC={}; cr=[KC.setdefault((id(z),b),z[1]*np.sqrt(np.abs(CPT[b][z[2][:,0]]-CPT[b][z[2][:,1]]))) for z,b in zip(SR,DB)];")
    rp("night=(hr>=23)|(hr<7);","DB,CPT=wdir(city,cl); night=(hr>=23)|(hr<7);")
def wdir(city,cl):
    W=pd.read_parquet('data/wind_dd.parquet'); import rooms; P=pd.concat([pd.read_parquet(f'data/wxh/{d}.parquet') for d in rooms.DEP[city]])
    k=P[P.NOM_USUEL==STN[0]].NUM_POSTE.iloc[0]; W=W[W.NUM_POSTE==k].copy(); W['t']=pd.to_datetime(W.AAAAMMJJHH.astype(str),format='%Y%m%d%H'); W=W.set_index('t').DD; W=W.where((W>=0)&(W<=360)).ffill().bfill()
    t=pd.date_range('2026-05-20 00:05','2026-08-31 23:55',freq='10min'); d=W.reindex(t.round('h')).ffill().bfill().values; assert len(d)==len(cl['ta']); b=np.round(d/10).astype(int)%36
    f=lambda a:np.interp(np.abs((a+180)%360-180),[0,45,90,135,180],[.4,.1,-.3,-.35,-.2]); return b,{j:f(j*10-np.arange(4)*90.) for j in range(36)}
STN=[None]
rp("cl,info=climate(city,lon,lat)","cl,info=climate(city,lon,lat); STN[0]=info['station']")
exec(src)''')
assert 'STN=[None]' in s; exec(s)
