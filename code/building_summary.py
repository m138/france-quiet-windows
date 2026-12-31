"""Error in passive cooling when window opening is judged by the quietest façade of the building instead of the windows of the dwelling (threshold 50 dB). Uses the indoor temperatures of rooms_building.py.
Dwelling-level: only windows on sides below 50 dB are opened (n0). Building-level: dwellings in a building with a façade below 50 dB are taken to be able to open their windows at night, applied in three ways:
main = only dwellings without a quiet window of their own change, and all their own windows are opened; one = the same dwellings, with the whole window area on one side (no cross-flow); every = all dwellings in such buildings open all their windows.
Weights match the shares of all records by noise class of the quietest window and by whether the building has a façade below 50 dB. Intervals: 1,000 resamplings of buildings in each city. usable = summer night hours above 26 °C with cooler outdoor air and a window that can be opened; lost = the same without such a window.
usage: building_summary.py CUTDIR outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
P,O=sys.argv[1:3]; NB=1000; MT=['hw_mean','hw_h28','hw_dh28','su_usable','su_lost26']; VS=['main','one','every']
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; rows=[]; BT={}; sh=[]
for ic,c in enumerate(C):
    D,A,N,W=load(c,'cont' if c=='lyon' else 'band'); q=quietest(A,N); b=np.nanmin(N,1)<50; K=len(BN[c])-1; cell=lambda q,b:(np.digitize(q,BN[c])-1)*2+b; pp=np.bincount(cell(q,b),minlength=2*K)/len(q)
    R=pd.read_parquet(f'{P}/{c}_f0.05.parquet'); R['su_usable']=R.su_hot26-R.su_lost26; sc=list(R.sc.unique()); n=len(R)//len(sc); r=R.iloc[:n].reset_index(drop=True); X={s:R[R.sc==s][MT].values.astype(float) for s in sc}
    qm,bm=r.qmin.values,r.bmin.values; bq=bm<50; k=cell(qm,bq); sf=np.bincount(k,minlength=2*K)/n; assert (sf[pp>1e-4]>0).all(),(c,sf,pp); w=(pp/np.where(sf>0,sf,1))[k]; hid=(qm>=50)&bq; non=(qm>=50)&~bq; rec=np.array([((q>=50)&b).mean(),((q>=50)&~b).mean()])
    pick=lambda m,a,z:np.where(m[:,None],a,z); d0,d5=X['n0'],X['n5']; T={'dwelling':d0,'dwelling5':d5}
    for v,m,s in (('main',hid,'open'),('one',hid,'one'),('every',bq,'open')): T[v]=pick(m,X[s],d0); T[v+'5']=pick(m|(bm<55) if v=='every' else hid|(non&(bm<55)&(qm>=55)),X[s],pick(hid,X[s],d5))
    G={'hidden':hid,'no quiet window':qm>=50,'all':np.ones(n,bool)}; f=pd.factorize(r.bg)[0]; nb=f.max()+1; ix=np.random.default_rng(ic).multinomial(nb,np.ones(nb)/nb,NB); sh.append(dict(city=c,n=n,n_hidden=int(hid.sum()),buildings_hidden=r.bg[hid].nunique(),hidden_records=100*rec[0],no_quiet_facade_records=100*rec[1],hidden_weighted=100*np.average(hid,weights=w)))
    for g,m in G.items():
        den=np.bincount(f,w*m,nb); Bd=ix@den
        for t,Y in T.items():
            num=np.stack([np.bincount(f,w*m*Y[:,j],nb) for j in range(len(MT))],1); rows.append(dict(city=c,group=g,case=t,n=int(m.sum()),**dict(zip(MT,num.sum(0)/den.sum())))); BT[c,g,t]=(ix@num)/Bd[:,None]
S=pd.DataFrame(sh); S.loc[len(S)]=['mean of 6',S.n.sum(),S.n_hidden.sum(),S.buildings_hidden.sum()]+list(S.iloc[:,4:].mean()); S.round(2).to_csv(O+'/building_level_sample.csv',index=False); print(S.round(2).to_string(index=False))
R=pd.DataFrame(rows); out=[]; ci=lambda x:np.percentile(x,[2.5,97.5]); val=lambda c,g,t:R[(R.city==c)&(R.group==g)&(R.case==t)][MT].values[0]
for c in C+['mean of 6']:
    cs=C if c=='mean of 6' else [c]; pt=lambda g,t:np.mean([val(k,g,t) for k in cs],0); bs=lambda g,t:np.mean([BT[k,g,t] for k in cs],0)
    for g in ('hidden','no quiet window','all'):
        z=dict(city=c,group=g); base=pt(g,'dwelling')
        for j,mt in enumerate(MT):
            z=dict(city=c,group=g,measure=mt,dwelling=base[j])
            for v in VS: x=pt(g,v)[j]; z[v]=x; z[v+'_diff']=x-base[j]; z[v+'_diff_lo'],z[v+'_diff_hi']=ci(bs(g,v)[:,j]-bs(g,'dwelling')[:,j])
            if mt=='su_lost26' and base[j]>0:
                for v in VS: z[v+'_missed_pct']=-100*z[v+'_diff']/base[j]; z[v+'_missed_lo'],z[v+'_missed_hi']=ci(100*(1-bs(g,v)[:,j]/bs(g,'dwelling')[:,j]))
            if mt in ('hw_mean','hw_dh28'):   # benefit of a 5 dB reduction seen by each assessment
                g0=pt(g,'dwelling')[j]-pt(g,'dwelling5')[j]; z['gain5_dwelling']=g0
                bg=bs(g,'dwelling')[:,j]-bs(g,'dwelling5')[:,j]
                for v in VS: x=pt(g,v)[j]-pt(g,v+'5')[j]; z['gain5_'+v]=x; z['gain5_'+v+'_missed_pct']=100*(1-x/g0); z['gain5_'+v+'_missed_lo'],z['gain5_'+v+'_missed_hi']=ci(100*(1-(bs(g,v)[:,j]-bs(g,v+'5')[:,j])/bg))
            out.append(z)
T=pd.DataFrame(out).round(3); T.to_csv(O+'/building_level_cooling.csv',index=False); pd.set_option('display.width',250); pd.set_option('display.max_columns',50); print(T[T.city=='mean of 6'].T.to_string())
