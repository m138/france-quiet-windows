"""The same calculation as rooms_cut.py when the k quietest sides are opened (k1-k4, open, shut). Whatever a person's noise tolerance threshold, the sides opened are one of these, so the behavior model only weights them with probabilities. L1-L4 are the nighttime noise of the sides with windows (quietest first).
MODE: hold = windows are opened if the room is above 22 °C and warmer than outdoors at 23:00, and the state is kept until 07:00 (main calculation). any = opened regardless of the temperature at 23:00 and kept until morning. gate = opened and closed every 10 minutes with the temperatures (as in rooms_cut.py, for comparison).
usage: rooms_rank.py CITY n outdir MODE"""
import os,sys,numpy as np,pandas as pd
B=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path.insert(0,B); src=open(B+'rooms.py').read().split("if __name__=='__main__'")[0]; CITY,n,O=sys.argv[1],int(sys.argv[2]),sys.argv[3]; var='f0.05'; MODE=sys.argv[4]; LY=CITY=='lyon'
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
rp("o,ac=sc[k]; Aop=[o[0] if x else AL[0] for x in night]; cr=[o[1] if x else AL[1] for x in night];","ac=None; TB={h:pick(k,h) for h in (23,0,1,2,3,4,5,6)}; Aop=[TB[h][0] if x else AL[0] for x,h in zip(night,hr)]; cr=[TB[h][1] if x else AL[1] for x,h in zip(night,hr)];")
rp("r['city'],r['var'],r['sc']=city,var,k","r['city'],r['var'],r['sc']=city,var,k; r['open_h']=sum((TB[h][0]>0)*1. for h in TB); r[['L1','L2','L3','L4']]=SL")
rp("x=T[night&m]; r[p+'_mean'],r[p+'_h26'],r[p+'_h28']=x.mean(0),(x>26).mean(0),(x>28).mean(0)","\n            x=T[night&m]; y=T[m]; r[p+'_mean']=x.mean(0); nd=m.sum()/144.\n            for th in (26,28): r[f'{p}_h{th}']=(x>th).sum(0)/6.; r[f'{p}_dh{th}']=np.maximum(x-th,0).sum(0)/6.; r[f'{p}_dhall{th}']=np.maximum(y-th,0).sum(0)/6.\n            tt=ta[night&m][:,None]; b=np.stack([TB[h][0]>0 for h in hr[night&m]]); hot=(x>26)&(tt<x); r[p+'_lost26']=(hot&~b).sum(0)/6.; r[p+'_hot26']=hot.sum(0)/6.; r[p+'_out_mean']=ta[night&m].mean()")
_h=(pd.date_range('2026-05-20 00:05','2026-08-31 23:55',freq='10min')+pd.Timedelta('2h')).hour.values; NT=(_h>=23)|(_h<7); ST_={}
def HOLD(t,a,op):
    if MODE=='gate' or not NT[t]: return op
    if t==0 or not NT[t-1]: ST_['o']=op|(MODE=='any')
    return ST_['o']&(a>0)
rp("f=single_sided_flow(a,1.2,wind[t],dt)","op=HOLD(t,a,op); f=single_sided_flow(a,1.2,wind[t],dt)")
rp("fo=.25*(","fo=.25*(") ; exec(src)
R,i=run(CITY,n,7,var); R.to_parquet(f'{O}/{CITY}_{MODE}.parquet'); print(CITY,i); a=R.qmin>=50
print(R[a].groupby('sc',sort=False)[['open_h','hw_mean','hw_h28','hw_dh28','hw_dhall28','su_h26','su_dh26','su_lost26']].mean().round(2)); print('all',(~a).mean(),R.groupby('sc',sort=False)[['hw_mean','hw_h28','hw_dh28','su_h26','su_lost26']].mean().round(2))
