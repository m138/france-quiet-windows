"""Room temperature calculation (opening 5%, fitted to 0.48 °C between nights within the same dwelling) compared with quantities not used for fitting. Measurements: dwelling fixed effects (CO2 rise below 200 ppm against other nights). Calculation: the same dwelling with open and closed windows.
Subsamples, periods of the night, cooling with closed windows, and refitted openings for other building structures. usage: validate4_within.py cnl1dir wxdir outdir co2n.parquet"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); CO=sys.argv.pop(4); import validate2_cnl1 as v,numpy as np,pandas as pd,statsmodels.formula.api as smf; from multiprocessing import Pool
def fe(x,dep='d'):
    x=x[(x.t0>=24)&(x.t0-x.out).between(4,12)].copy(); x=x[x.groupby('home').open.transform('nunique')>1]; x['g8']=x.t0-x.out-8; x['t26']=x.t0-26; x['d']=x.t4-x.t0
    for i in range(4): x['s'+str(i)]=x[f't{i+1}']-x[f't{i}']
    m=smf.ols(dep+'~open+g8+t26+C(home)',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); b,s=m.params.open,m.bse.open; return dict(nights=len(x),homes=x.home.nunique(),extra=b,lo=b-1.96*s,hi=b+1.96*s)
if __name__=='__main__':
    O=sys.argv[3]; M=pd.read_parquet(CO); M=M[M.co2.notna()].copy(); M['open']=((M.co2-M.base.clip(300,420))<200)*1
    VS=['main@f0.05']+[f'{s}@f{f}' for s in ('mass2','ach025_mass2','ach025_mass3') for f in (.02,.05,.1)]
    with Pool(3) as p: E=p.map(v.one,[(c,x) for x in VS for c in v.CT],chunksize=1)
    S=pd.concat([e[0] for e in E]); L=pd.DataFrame([e[1] for e in E]).groupby('v')[['loss','shut','open']].mean(); S0=S[S.v=='main@f0.05']; Q=[]; gap=lambda x:x.t0-x.out
    for lab,f in [('all',lambda x:x.t0>-99),('flats',lambda x:x.apt==1),('gap under 8',lambda x:gap(x)<8),('gap 8 or more',lambda x:gap(x)>=8),('Jun-Jul',lambda x:x.month<=7),('Aug-Sep',lambda x:x.month>=8)]:
        Q.append(dict(case=lab,source='measured FE',**fe(M[f(M)]))); a=v.at(S0[f(S0)]); Q.append(dict(case=lab,source='model',extra=a['extra'],shut=a['shut']))
    for i,(s,_,_) in enumerate(v.SEG): Q.append(dict(case=s,source='measured FE',**fe(M,'s'+str(i)))); Q.append(dict(case=s,source='model',extra=v.at(S0,'s'+str(i))['extra']))
    a=v.at(M); Q.append(dict(case='shut nights',source='measured pooled',shut=a['shut'],lo=a['shut_lo'],hi=a['shut_hi']))
    Q=pd.DataFrame(Q).round(3); Q.to_csv(O+'/validation4_within.csv',index=False); print(Q.to_string(index=False)); print('main loss',L.loc['main@f0.05'].round(3).to_dict()); K=[]
    for s in ('mass2','ach025_mass2','ach025_mass3'):
        a=[(float(x.split('@f')[1]),v.at(S[S.v==x]),L.loss[x]) for x in VS if x.startswith(s+'@')]; f=[0]+[t[0] for t in a]; e=[0]+[-t[1]['extra'] for t in a]; ls=[0]+[t[2] for t in a]; o=np.interp(.48,e,f); K.append(dict(structure=s,target=.48,opening=o,shut=np.interp(o,f[1:],[t[1]['shut'] for t in a]),heatwave_loss=np.interp(o,f,ls)))
    K=pd.DataFrame(K).round(3); K.to_csv(O+'/validation4_joint.csv',index=False); print(K.to_string(index=False))
