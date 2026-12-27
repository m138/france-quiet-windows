"""30 dwellings in Lyon (no shadows, the same dwellings as in EnergyPlus): cooling lost with closed windows when the opening of each calculation is fitted to the measured difference of 0.48 °C (0.17-0.78) between nights within the same dwelling. usage: eplus_within.py outdir recalibration_curve.csv"""
import os,sys; import numpy as np,pandas as pd; O,CV=sys.argv[1:3]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.argv=['x','data/cnl1','data/wx0405','work']; import validate2_cnl1 as v; r=v.r
f0=r.faces; r.faces=lambda cl,city,bg,top,shadow=True:f0(cl,city,bg,top,False); R=[]; td=v.td
for f in (.01,.02,.03,.05,.08):
    S=[]; H={}
    for sc in ('open','shut'):
        q,_=r.run('lyon',30,3,f'f{f}',(sc,)); H[sc]=q.hw_mean.mean(); Z=pd.DataFrame(v.cap['T'],index=v.ix); o=pd.Series(v.cap['ta'],index=v.ix)
        for n in pd.date_range('2026-06-01','2026-08-30',freq='D'):
            g=dict(home=Z.columns.astype(str),month=n.month,out=o[n+td(21):n+td(29)].mean(),open=int(sc=='open'),apt=1)
            for i,h in enumerate((21,23,25,27,29)): g[f't{i}']=Z[n+td(h-.5):n+td(h+.5)].mean().values
            S.append(pd.DataFrame(g))
    a=v.at(pd.concat(S)); R.append(dict(opening=f,n=len(q),extra=-a['extra'],loss=H['shut']-H['open']))
R=pd.DataFrame(R); print(R.round(3)); C=pd.read_csv(CV); E=C[C.source=='eplus']; K=[]
for t in (.17,.48,.78): K.append(dict(target=t,model=np.interp(t,np.r_[0,R.extra],np.r_[0,R.loss]),eplus=np.interp(t,np.r_[0,E.extra_open],np.r_[0,E.heatwave_loss])))
K=pd.DataFrame(K); K['ratio']=K.eplus/K.model; print(K.round(3)); K.round(3).to_csv(O+'/eplus_recalibration_within.csv',index=False)
