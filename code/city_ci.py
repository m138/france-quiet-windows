"""Table 1: share by city and 95% confidence interval from 300 resamplings of buildings. usage: city_ci.py outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
r=[]
for i,c in enumerate(C):
    D,A,N,W=load(c); q=quietest(A,N); a=q>=50; b=np.nanmin(N,1)<50; s=100*boot(D.bg,a,None,300,i+1); r.append(dict(city=c,records=len(D),buildings=D.bg.nunique(),share=100*a.mean(),lo=np.percentile(s,2.5),hi=np.percentile(s,97.5),share55=100*(q>=55).mean(),bldg_quiet=100*(a&b).mean(),bldg_none=100*(a&~b).mean(),within=100*(a&b).sum()/a.sum()))
T=pd.DataFrame(r).round(1); T.to_csv(sys.argv[1]+'/city_ci.csv',index=False); print(T.to_string(index=False)); print('pooled',np.average(T.share,weights=T.records))
