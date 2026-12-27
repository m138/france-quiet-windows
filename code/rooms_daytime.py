"""Room temperature with other assumptions on daytime window opening (07:00-23:00). Nights are as in the main calculation (opening f0.05, the state at bedtime lasts until morning).
DAY: cool = all windows open when the outdoor air is cooler (main calculation), closed = closed by day, away = closed 08:00-18:00 and cool otherwise, camp = the measured share by outdoor temperature in 76 French dwellings (Campagna et al. 2026, Table 6; Day equation 07:00-18:00, Night equation 18:00-23:00; open even when it is hotter outdoors), noise = only the windows used at night, when the outdoor air is cooler.
usage: rooms_daytime.py CITY n outdir f0.05 DAY"""
import os,sys,numpy as np,pandas as pd
B=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path.insert(0,B); src=open(B+'rooms.py').read().split("if __name__=='__main__'")[0]; CITY,n,O=sys.argv[1],int(sys.argv[2]),sys.argv[3]; var=sys.argv[4]; DAY=sys.argv[5]; MODE='hold'; LY=CITY=='lyon'
def rp(a,b):
    global src; assert src.count(a)==1,(src.count(a),a[:60]); src=src.replace(a,b)
F=pd.read_parquet(f'data/out/{CITY}_pts.parquet',columns=['naz','w','bg']); N=pd.read_parquet(f'data/noise/{CITY}.parquet'); F['n']=N.ln.values if LY else np.where(N.band.isna(),np.nan,np.where(N.band<50,42.5,N.band+2.5)); F['q']=np.round(F.naz/90).astype(int)%4; F=F[F.n.notna()]; g=[F.bg,F.q]; w=F.w.groupby(g).sum(); SIDE=(10*np.log10((10**(F.n/10)*F.w).groupby(g).sum()/w))[w>=4].unstack().reindex(columns=range(4))
H=pd.read_csv(B+'../results/hour_profile_paris.csv',index_col=0)['median']; CUT=(0,1,2,3,5,10) if LY else (0,5,10); NS=['open','shut','k1','k2','k3','k4']
# the sample is drawn from all certificate records (including oblique buildings); dwellings with windows on a side without a noise value are excluded
rp("Z=pd.read_parquet('data/noisy_hot_records.parquet'); Z=Z[Z.city==city]; D=pd.read_parquet(f'data/out/{city}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D.loc[Z.index]; assert (D.bg.values==Z.bg.values).all(); D[['qmin','mx','nside','noac','noshut']]=Z[['q','mx','nside','noac','noshut']].values",
"D=pd.read_parquet(f'data/out/{city}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}).reset_index(names='rec'); D=D[D.surface_habitable_logement>8]; D[V]=D[V].fillna(0); kk=D.bg.value_counts(); D=D[D.bg.isin(kk[kk>=5].index)]; gg=D[V].values>0; nn=SIDE.reindex(D.bg).values; use=~(gg&np.isnan(nn)).any(1)&gg.any(1); D=D[use].copy(); D['qmin']=np.where(gg[use],nn[use],999).min(1); D['mx']=np.where(gg[use],nn[use],-9).max(1); D['nside']=gg[use].sum(1); D['noac']=D.type_generateur_climatisation.isna(); fe=D.type_fermeture.astype('string').str.lower(); D['noshut']=(fe.isna()|fe.str.contains('abs.?ence',na=False)).astype(bool)")
rp("P=panel(city).pivot(index='bg',columns='q',values='n').reindex(columns=range(4)); ","")
rp("N=P.reindex(D.bg).values;","N=SIDE.reindex(D.bg).values;")
rp("NO=openings(has*(.1 if var=='ajar' else 0.))","NO=openings(has*0.)")
rp("'ac':(NO,(hr>=18)|(hr<8))}","**{k:(None,None) for k in NS}}")
rp("for k in (only or sc):","CA={}\n    def fc(m):\n        key=m.tobytes(); CA.setdefault(key,openings(m)); return CA[key]\n    RK=np.argsort(np.argsort(np.where(has,N,999.),1),1); SL=np.sort(np.where(has,N,999.),1)\n    def pick(k,h):\n        if k=='open': return AL\n        if k=='shut': return NO\n        if k=='dawn': return AL if 2<=h<6 else NO\n        return fc(has&(RK<int(k[1:])))\n    for k in NS:")
rp("o,ac=sc[k]; Aop=[o[0] if x else AL[0] for x in night]; cr=[o[1] if x else AL[1] for x in night];","ac=None; TB={h:pick(k,h) for h in (23,0,1,2,3,4,5,6)}; DS=dayshare(hr,ta); DO=TB[23] if DAY=='noise' else AL; Aop=[TB[h][0] if x else DO[0]*d for x,h,d in zip(night,hr,DS)]; cr=[TB[h][1] if x else DO[1]*d for x,h,d in zip(night,hr,DS)];")
rp("r['city'],r['var'],r['sc']=city,var,k","r['city'],r['var'],r['sc']=city,var,k; r['open_h']=sum((TB[h][0]>0)*1. for h in TB); r[['L1','L2','L3','L4']]=SL")
rp("x=T[night&m]; r[p+'_mean'],r[p+'_h26'],r[p+'_h28']=x.mean(0),(x>26).mean(0),(x>28).mean(0)","\n            x=T[night&m]; y=T[m]; r[p+'_mean']=x.mean(0); nd=m.sum()/144.\n            for th in (26,28): r[f'{p}_h{th}']=(x>th).sum(0)/6.; r[f'{p}_dh{th}']=np.maximum(x-th,0).sum(0)/6.; r[f'{p}_dhall{th}']=np.maximum(y-th,0).sum(0)/6.\n            tt=ta[night&m][:,None]; b=np.stack([TB[h][0]>0 for h in hr[night&m]]); hot=(x>26)&(tt<x); r[p+'_lost26']=(hot&~b).sum(0)/6.; r[p+'_hot26']=hot.sum(0)/6.; r[p+'_out_mean']=ta[night&m].mean()")
CAP={}; SV={k:{} for k in 'NHSA'}
rp("out[t]=T[:,0]","out[t]=T[:,0]; SLB[t]=T[:,1+2*m]; FL[t]=op*f/(af*2.5)*3600"); rp("T=np.full((n,N),ta[:144].mean());","SLB=np.empty((len(ta),n),'f4'); FL=np.empty((len(ta),n),'f4'); CAP['s'],CAP['f']=SLB,FL; T=np.full((n,N),ta[:144].mean());")
rp("for p,m in (('hw',hw),('su',su)):","lt=cl['loc']; nid=((lt-pd.Timestamp('2026-06-17 12:00'))//pd.Timedelta('1D')).values; HRL=[23,0,1,2,3,4,5,6]; hh=lt.hour.values; ms=hw&night\n        SV['N'][k]=np.stack([T[ms&(nid==i)].mean(0) for i in range(16)]); SV['H'][k]=np.stack([T[ms&(hh==h)].mean(0) for h in HRL]); SV['S'][k]=np.stack([CAP['s'][ms&(hh==h)].mean(0) for h in HRL]); SV['A'][k]=CAP['f'][ms].mean(0); SV['o']=dict(out23=np.array([ta[ms&(nid==i)&(hh==23)].mean() for i in range(16)]),outn=np.array([ta[ms&(nid==i)].mean() for i in range(16)]),outh=np.array([ta[ms&(hh==h)].mean() for h in HRL]))\n        for p,m in (('hw',hw),('su',su)):")
_h=(pd.date_range('2026-05-20 00:05','2026-08-31 23:55',freq='10min')+pd.Timedelta('2h')).hour.values; NT=(_h>=23)|(_h<7); ST_={}
def dayshare(hr,ta):
    if DAY in('cool','noise'): return np.ones(len(hr))
    if DAY=='closed': return np.zeros(len(hr))
    if DAY=='away': return np.where((hr>=8)&(hr<18),0.,1.)
    x=np.where((hr>=7)&(hr<18),-2.995+.27*ta-.005*ta**2,-2.05+.15*ta-.001*ta**2); return 1/(1+np.exp(-x))
def HOLD(t,a,op):
    if DAY=='camp' and not NT[t]: return a>0
    if MODE=='gate' or not NT[t]: return op
    if t==0 or not NT[t-1]: ST_['o']=op|(MODE=='any')
    return ST_['o']&(a>0)
rp("f=single_sided_flow(a,1.2,wind[t],dt)","op=HOLD(t,a,op); f=single_sided_flow(a,1.2,wind[t],dt)")
rp("fo=.25*(","fo=.25*(") ; exec(src)
R,i=run(CITY,n,7,var); K=['open','shut','k1','k2','k3','k4']; R0=R[R.sc=='open']
np.savez_compressed(f'{O}/{CITY}_{var}_{DAY}.npz',**{q:np.stack([SV[q][k] for k in K]).astype('f4') for q in 'NHSA'},**SV['o'],L=R0[['L1','L2','L3','L4']].values,qmin=R0.qmin.values,bg=R0.bg.values.astype(str)); print(CITY,var,i)
