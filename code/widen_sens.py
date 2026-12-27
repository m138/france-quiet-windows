"""Robustness of the wider sample of nights (24, 22 and 20 °C or more at 23:00): CO2 criterion, indoor-outdoor difference, cooling with closed windows, and leaving out one dwelling at a time. usage: widen_sens.py co2n.parquet outdir"""
import sys,os; CO,O=sys.argv[1:3]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.argv=['w','data/cnl1','data/wx0405',O,CO]
import numpy as np,pandas as pd,widen_cnl1 as w
M=pd.read_parquet(CO); print(list(M.columns)); M=M[M.co2.notna()].copy(); M['rise']=M.co2-M.base.clip(300,420); Q=[]
for tm in (24,22,20):
    for th in (150,200,250,300,400):
        M['open']=(M.rise<th)*1; x=w.cut(M,tm); Q.append(dict(t_min=tm,case=f'CO2 rise <{th}',**w.fe(x)))
    M['open']=(M.rise<200)*1; x=w.cut(M,tm)
    for lab,s in (('gap 4-8',x[x.g8<0]),('gap 8-12',x[x.g8>=0]),('houses',x[x.apt==0])):
        Q.append(dict(t_min=tm,case=lab,**w.fe(s)))
    y=x[x.groupby('home').open.transform('nunique')>1]; c=y[y.open==0]; Q.append(dict(t_min=tm,case='closed-night cooling',nights=len(c),homes=c.home.nunique(),b=-c.d.mean(),t0=c.t0.mean(),gap=(c.t0-c.out).mean()))
    L=[]
    for h in y.home.unique():
        z=y[y.home!=h]; a=z[['open','g8','t26','d']].astype(float); a=a-a.groupby(z.home).transform('mean'); L.append(-np.linalg.lstsq(a.values[:,:3],a.values[:,3],rcond=None)[0][0])
    Q.append(dict(t_min=tm,case='leave one home out (min-max)',homes=len(L),lo=min(L),hi=max(L)))
Q=pd.DataFrame(Q).round(4); Q.to_csv(O+'/widen_sens.csv',index=False); pd.set_option('display.width',250); print(Q.to_string(index=False))
