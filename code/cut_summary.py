"""Summary of rooms_cut.py. The dwellings concerned are fixed as those without a window on a quiet side at present. The sample is weighted so that the shares by noise class of the quietest window (steps of about 1 dB in Lyon, 5 dB elsewhere) match all records, because the room temperature calculation covers part of the records.
Fraction recovered = (closed - case) / (closed - no limit). Night is 23:00-07:00; the heatwave is the 16 nights from June 17 to July 2, 2026 (128 hours); summer is June to August. usage: cut_summary.py outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
O=sys.argv[1]; pd.set_option('display.width',260); pd.set_option('display.max_columns',40); M=['open_h','hw_mean','hw_h28','hw_dh28','hw_dhall28','su_mean','su_h26','su_dh26','su_lost26','su_hot26']; NN=128.
def wide(p): R=pd.read_parquet(p); n=len(R)//R.sc.nunique(); R['i']=np.tile(np.arange(n),R.sc.nunique()); return R.pivot(index='i',columns='sc',values=M),R.iloc[:n].reset_index(drop=True)
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}
def pop(c):
    D,A,N,W=load(c,'cont' if c=='lyon' else 'band'); q=quietest(A,N); return (q>=50).mean(),np.histogram(q,BN[c])[0]/len(q)
PP={c:pop(c) for c in C}; SH={c:PP[c][0] for c in C}; rng=np.random.default_rng(3); out=[]; IDX={}
def stat(x,bg,s,m,w=None):
    v=lambda k,sc:x[(k,sc)].values; b=pd.factorize(bg)[0]; w=np.ones(len(b)) if w is None else w; d=v(m,'shut')-v(m,s); t=v(m,'shut')-v(m,'open'); z=np.bincount(b,d*w); y=np.bincount(b,t*w); n=np.bincount(b,w); r=[(lambda i:(z[i].sum()/y[i].sum(),z[i].sum()/n[i].sum()))(np.random.default_rng(j).integers(0,len(z),len(z))) for j in range(300)]; r=np.array(r); return (d*w).sum()/(t*w).sum(),*np.percentile(r[:,0],[2.5,97.5]),(d*w).sum()/w.sum(),r
BS={}
for c,var in [(c,'f0.05') for c in C]+[('lyon','base')]:
    x,r=wide(f'data/cut/{c}_{var}.parquet'); a=(r.qmin>=50).values; k=np.digitize(r.qmin.values,BN[c])-1; sf=np.bincount(k,minlength=len(BN[c])-1)/len(k); assert (sf[PP[c][1]>1e-4]>0).all(),(c,sf,PP[c][1]); w=(PP[c][1]/np.where(sf>0,sf,1))[k]; IDX[c,var]=(x,r,a,w)
    for lab,m,ww in (('affected',a,w[a]),('all',np.ones(len(a),bool),w)):
        y=x[m]; W1=np.ones(len(y)) if ww is None else ww
        for s in x.columns.levels[1]:
            q=dict(city=c,var=var,group=lab,sc=s,n=int(m.sum()),**{k:np.average(y[(k,s)],weights=W1) for k in M})
            for k,l in (('hw_mean','rec_temp'),('hw_dh28','rec_dh'),('su_dh26','rec_su_dh26')): v,lo,hi,_,bs=stat(y,r.bg[m],s,k,ww); q[l],q[l+'_lo'],q[l+'_hi']=100*v,100*lo,100*hi; BS[c,var,lab,s,k]=bs[:,0]
            out.append(q)
T=pd.DataFrame(out); K=T[(T['var']=='f0.05')&T.sc.isin(['shut','n0','n5','n10','open'])].copy(); m7=K.groupby(['group','sc']).mean(numeric_only=True).reset_index(); m7.insert(0,'city','mean of 6'); m7.insert(1,'var','f0.05')
for i,q in m7.iterrows():
    for k,l in (('hw_mean','rec_temp'),('hw_dh28','rec_dh'),('su_dh26','rec_su_dh26')): z=np.mean([BS[c,'f0.05',q.group,q.sc,k] for c in C],0); m7.loc[i,[l+'_lo',l+'_hi']]=100*np.percentile(z,[2.5,97.5])
T=pd.concat([T,m7]); T['dT_vs_shut']=T.apply(lambda q:T[(T.city==q.city)&(T['var']==q['var'])&(T.group==q.group)&(T.sc=='shut')].hw_mean.iloc[0]-q.hw_mean,axis=1); T=T.round(2); T.to_csv(O+'/room_cut_summary.csv',index=False)
c0=['city','group','sc','n','open_h','hw_mean','dT_vs_shut','hw_h28','hw_dh28','hw_dhall28','su_h26','su_dh26','su_lost26','rec_temp','rec_temp_lo','rec_temp_hi','rec_dh','rec_dh_lo','rec_dh_hi']; print(T[(T.city=='mean of 6')|((T.city=='lyon')&(T['var']=='f0.05'))][c0].to_string(index=False)); print(T[(T['var']=='base')][c0].to_string(index=False)); print(T[(T['var']=='f0.05')&T.sc.isin(['shut','n0','n5','open'])&(T.city!='lyon')][c0].to_string(index=False))
# passive cooling lost to noise by city: hours on summer nights with a room temperature above 26 °C, cooler outdoor air and no quiet window (mean of all dwellings)
r=[]
for c in C:
    x,q,a,w=IDX[c,'f0.05']; f=lambda k,s:np.average(x[(k,s)],weights=w); r.append(dict(city=c,share=100*SH[c],share_sample=100*a.mean(),n=len(a),lost_h=f('su_lost26','n0'),lost_h_cut5=f('su_lost26','n5'),lost_h_affected=np.average(x[('su_lost26','n0')][a],weights=w[a]),usable_h_affected=np.average(x[('su_hot26','n0')][a],weights=w[a]),dT_summer_affected=np.average((x[('su_mean','shut')]-x[('su_mean','open')])[a],weights=w[a]),dT_heatwave_affected=np.average((x[('hw_mean','shut')]-x[('hw_mean','open')])[a],weights=w[a]),lost_dh26=f('su_dh26','n0')-f('su_dh26','open'),regained_dh26_cut5=f('su_dh26','n0')-f('su_dh26','n5'),lost_dh26_affected=np.average((x[('su_dh26','shut')]-x[('su_dh26','open')])[a],weights=w[a]),out_night_hw=q.hw_out_mean.iloc[0],out_night_su=q.su_out_mean.iloc[0]))
U=pd.DataFrame(r).round(2); U.to_csv(O+'/lost_cooling_by_city.csv',index=False); print(U.to_string(index=False))
# probability of window opening (Lyon): P=1/(1+exp((L-L50)/s)) for nighttime noise L at the quietest window. Decided at the start of the night and kept until morning
x,q,a,w=IDX['lyon','f0.05']; L=q.qmin.values; sh=x[('hw_mean','shut')].values; op=x[('hw_mean','open')].values; dh=x[('hw_dh28','shut')].values-x[('hw_dh28','open')].values; r=[]
for l50 in (45,50,55,60):
    for s in (2,5,10):
        P=lambda d:1/(1+np.exp((L-d-l50)/s))
        for lab,m,ww in (('affected',a,w[a]),('all',np.ones(len(a),bool),w)):
            z=dict(L50=l50,s=s,group=lab)
            for d in (0,3,5,10): p=P(d)[m]; z[f'open{d}']=100*np.average(p,weights=ww); z[f'rec{d}']=100*np.sum(ww*p*(sh-op)[m])/np.sum(ww*(sh-op)[m])
            z['gain_dT5']=np.average((P(5)-P(0))[m]*(sh-op)[m],weights=ww); z['gain_dT3']=np.average((P(3)-P(0))[m]*(sh-op)[m],weights=ww); z['gain_dh5']=np.average((P(5)-P(0))[m]*dh[m],weights=ww); r.append(z)
Z=pd.DataFrame(r).round(2); Z.to_csv(O+'/behaviour_lyon.csv',index=False); print(Z.to_string(index=False))
