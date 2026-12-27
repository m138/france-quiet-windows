"""(1) Cooling lost to noise and effect of a 5 dB reduction by dwelling attributes (room temperature sample). (2) Attributes of the sample compared with all records.
Present state = only windows on sides below 50 dB are opened (the state at bedtime lasts until morning); 16 heatwave nights. Weighted mean by city, then the simple mean over the cities with 15 or more dwellings in the group.
Sampled dwellings are matched to the full records by building, floor area and window area by orientation to attach the rating and the cross-ventilation record. usage: attributes.py outdir"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from base import *
O=sys.argv[1]; BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; KS=['shut','k1','k2','k3','k4']; pd.set_option('display.width',250); XR=pd.read_parquet('data/extraM/records_6.parquet'); rows=[]; rep=[]
ERA=lambda y:pd.cut(y,[0,1947,1974,1989,2005,2100],labels=['-1947','1948-74','1975-89','1990-2005','2006-']).astype(object)
for c in C:
    D,A,N,W0=load(c); xr=XR[XR.city==c].reset_index(drop=True); assert len(xr)==len(D); key=lambda d:d.bg.astype(str)+'|'+d.surface_habitable_logement.round(2).astype(str)+'|'+d[V].round(2).astype(str).agg('|'.join,axis=1)
    K=pd.DataFrame(dict(k=key(D).values,comfort=xr.comfort.values,trav=xr.trav.values)).drop_duplicates('k').set_index('k')
    Dc,Ac,Nc,_=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(Ac,Nc); pp=np.histogram(q0,BN[c])[0]/len(q0); R=pd.read_parquet(f'data/rank/{c}_hold.parquet'); n=len(R)//6; q=R.iloc[:n].reset_index(drop=True); k=np.digitize(q.qmin.values,BN[c])-1; sf=np.bincount(k,minlength=len(pp))/n; w=(pp/np.where(sf>0,sf,1))[k]
    m=K.reindex(key(q).values); q['comfort']=m.comfort.values; q['trav']=m.trav.values; g=q[V].values>0; q['era']=ERA(q.annee_construction_dpe); q['sides']=np.where((g[:,0]&g[:,2])|(g[:,1]&g[:,3]),'opposite windows',np.where(g.sum(1)==1,'one side','two adjacent sides')); q['area']=pd.cut(q.surface_habitable_logement,[0,30,50,75,999],labels=['<30 m2','30-50','50-75','75+']).astype(object); q['all']='all'; q['cross']=q.trav.map({1.:'cross-ventilated (record)',0.:'not cross-ventilated (record)'}); L=q[['L1','L2','L3','L4']].values; a=q.qmin.values>=50
    T={}
    for met in ('hw_mean','hw_dh28','hw_h28'):
        X=np.stack([R[R.sc==s][met].values for s in KS],1); op=R[R.sc=='open'][met].values; pk=lambda d:X[np.arange(n),((L<900)&(L-d<50)).sum(1)]; T[met]=dict(shut=X[:,0],now=pk(0),cut5=pk(5),free=op)
    for by in ('all','comfort','era','sides','cross','area'):
        for lv,ix in q.groupby(by).groups.items():
            ix=np.asarray(ix); 
            if len(ix)<15: continue
            z=dict(city=c,by=by,level=lv,n=len(ix),n_affected=int(a[ix].sum()),affected_pct=100*np.average(a[ix],weights=w[ix]))
            for met,t in T.items():
                for s,v in t.items(): z[f'{met}_{s}']=np.average(v[ix],weights=w[ix])
            ia=ix[a[ix]]
            if len(ia)>=10: t=T['hw_mean']; z['aff_lost']=np.average((t['now']-t['free'])[ia],weights=w[ia]); z['aff_gain5']=np.average((t['now']-t['cut5'])[ia],weights=w[ia]); t=T['hw_dh28']; z['aff_dh_now']=np.average(t['now'][ia],weights=w[ia]); z['aff_dh_lost']=np.average((t['now']-t['free'])[ia],weights=w[ia]); z['aff_dh_gain5']=np.average((t['now']-t['cut5'])[ia],weights=w[ia])
            rows.append(z)
    # sample compared with all records
    full=pd.DataFrame(dict(area=D.surface_habitable_logement.values,win=A.sum(1),one=(A>0).sum(1)==1,yr=D.annee_construction_dpe.values,noac=xr.noac.values,comfort=xr.comfort.values,q=quietest(Ac,Nc) if len(Ac)==len(D) else np.nan)); sm=pd.DataFrame(dict(area=q.surface_habitable_logement.values,win=q[V].values.sum(1),one=g.sum(1)==1,yr=q.annee_construction_dpe.values,noac=q.noac.values,comfort=q.comfort.values))
    def desc(d,ww=None):
        ww=np.ones(len(d)) if ww is None else ww; av=lambda v:np.average(v[~np.isnan(v)],weights=ww[~np.isnan(v)]); e=ERA(d.yr); r=dict(n=len(d),area=av(d.area.values.astype(float)),window_m2=av(d.win.values.astype(float)),window_ratio=100*av((d.win/d.area).values.astype(float)),one_side=100*av(d.one.values.astype(float)),no_cooling=100*av(d.noac.values.astype(float)),year_known=100*d.yr.notna().mean(),comfort_known=100*d.comfort.notna().mean())
        for l in ('-1947','1948-74','1975-89','1990-2005','2006-'): r['built '+l]=100*np.sum(ww[(e==l).values])/np.sum(ww[d.yr.notna().values])
        for l in ('bon','moyen','insuffisant'): r['comfort '+l]=100*np.sum(ww[(d.comfort==l).values])/np.sum(ww[d.comfort.notna().values])
        return r
    rep+= [dict(city=c,set='all records',**desc(full)),dict(city=c,set='sample',**desc(sm)),dict(city=c,set='sample, weighted',**desc(sm,w))]
R_=pd.DataFrame(rows); R_.round(3).to_csv(O+'/attributes_by_city.csv',index=False); G=R_.groupby(['by','level'],sort=False); M=G.mean(numeric_only=True); M['cities']=G.size(); M['n']=G.n.sum(); M['n_affected']=G.n_affected.sum(); M['lost_dh_noise']=M.hw_dh28_now-M.hw_dh28_free; M['gain5_dh']=M.hw_dh28_now-M.hw_dh28_cut5; M['aff_rec5']=100*M.aff_gain5/M.aff_lost
M=M[M.cities>=5]; M.reset_index().round(3).to_csv(O+'/attributes.csv',index=False); print(M[['cities','n','n_affected','affected_pct','hw_mean_free','hw_mean_now','hw_dh28_free','hw_dh28_now','hw_dh28_cut5','lost_dh_noise','gain5_dh','aff_dh_now','aff_lost','aff_gain5','aff_rec5','aff_dh_lost','aff_dh_gain5']].round(2).to_string())
P=pd.DataFrame(rep); Pm=P.groupby('set',sort=False).mean(numeric_only=True); Pm.T.round(1).to_csv(O+'/sample_representativeness.csv'); print(Pm.T.round(1).to_string()); P.round(2).to_csv(O+'/sample_representativeness_by_city.csv',index=False)
