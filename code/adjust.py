"""Income fifths and the share of dwellings without a window on a quiet side: linear probability model adjusted for city, floor area, construction period and social housing (standard errors by neighborhood, the same weight for each city). usage: adjust.py outdir"""
import sys,numpy as np,pandas as pd
X=pd.read_parquet('data/extraM/records_6.parquet'); X=X[X.inc.notna()&X.yr.notna()&X.area.notna()].reset_index(drop=True); X['qi']=X.groupby('city').inc.transform(lambda s:pd.qcut(s,5,labels=False)); w=1/X.groupby('city').city.transform('size').values; y=(X.q>=50).values*100.; r=[]
D=lambda s,p:pd.get_dummies(s,prefix=p,drop_first=True,dtype=float)
base=[D(X.qi,'Q'),D(X.city,'c')]; full=base+[D(pd.cut(X.area,[0,20,30,40,50,60,75,100,999]),'a'),D(pd.cut(X.yr,[0,1947,1974,1989,2005,2100]),'y'),X[['social']].astype(float),D(X.adj_sides.clip(upper=3),'s')]
def fit(P,m,lab):
    Z=pd.concat([pd.Series(1.,index=X.index,name='i')]+P,axis=1)[m]; Z=Z.loc[:,(Z!=0).any()]; A=Z.values; W=w[m]; H=np.linalg.pinv((A*W[:,None]).T@A); b=H@(A*W[:,None]).T@y[m]; e=(y[m]-A@b)*W; g=pd.factorize(X.iris[m])[0]; S=np.zeros((g.max()+1,A.shape[1])); np.add.at(S,g,A*e[:,None]); se=np.sqrt(np.diag(H@(S.T@S)@H))
    for k in ('Q_4',): i=list(Z).index(k); r.append(dict(model=lab,contrast='richest fifth minus poorest fifth',diff=b[i],lo=b[i]-1.96*se[i],hi=b[i]+1.96*se[i]))
al=np.ones(len(X),bool); fit(base,al,'city only'); fit(full,al,'city, area, period, social housing, number of window sides')
for c in sorted(X.city.unique()): fit([base[0]]+full[2:],(X.city==c).values,f'{c}: adjusted')
T=pd.DataFrame(r).round(1); T.to_csv(sys.argv[1]+'/income_adjusted.csv',index=False); print(T.to_string(index=False))
