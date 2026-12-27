"""Check of the equations of the room temperature calculation with the matched pair of test houses in Loughborough, UK (June 16 to July 6, 2017; Roberts et al., CC BY 4.0, https://doi.org/10.17028/rd.lboro.8094575).
Equations as in rooms.py: surface heat transfer coefficients 8 inside and 20 outside, implicit differences for the wall layers, angular response of the glazing, 30% of solar gains to the air and 70% to the mass, single-sided ventilation of De Gids and Phaff, cross-flow between sides, windows open above 22 °C.
Dimensions, U-values, glazing, opening areas, heat gains and schedules are from the documentation; nothing is fitted to the measured room temperature. Each house has four zones (three bedrooms and the rest), and the two houses are solved together (heat flow through the walls and floors between rooms and the party wall is included; adiabatic = without it). Bedroom doors are open 08:00-23:00.
West house = windows open above 22 °C when occupied; east house = not opened. The first three days are warm-up; the nights (23:00-07:00) of June 19 to July 5 are compared.
The ventilation equation is also compared with the tracer gas measurements of 2021 (https://doi.org/10.17028/rd.lboro.19308299, Table 8) at the same temperature difference and wind speed.
usage: uk_model_check.py dir2017 dir2021 outdir"""
import sys,numpy as np,pandas as pd
D17,D21,O=sys.argv[1:4]; ST=600; LON,LAT=-1.24,52.77; R0=['front','rear','single','rest']; SIG=5.67e-8
def gang(ct,p=2,qc=4): z=np.degrees(np.arccos(np.clip(ct,0,1)))/90; a,b=8,.25/qc; return np.clip(1-a*z**(5.2+.7*qc)-b*z**2-(1-a-b)*z**((5.26+.06*p)+(.73+.04*p)*qc),0,1)
def single(area,height,wind,dt): return .5*area*np.sqrt(.001*wind**2+.0035*height*np.abs(dt)+.01)
S,E,N,Wt=166.,76.,346.,256.   # the north arrow of the drawing is tilted by 14 degrees
# sides: (room, orientation, window outline, glazing, outer wall)
def facets(house):
    sd=E if house=='E' else Wt
    return [(0,S,2.83,2.206,5.0),(0,106.,.705,.359,.95),(0,226.,.705,.359,.95),(1,N,2.02,1.225,6.7),(2,S,1.29,.534,3.25),(2,sd,0,0,5.28),(3,S,3.45+.18,2.77+.18,8.),(3,106.,.84,.447,1.),(3,226.,.84,.447,1.),(3,N,5.0+1.36+1.36,2.30+.896*2,7.7+3.2),(3,sd,0,0,18.3+13.9)]
AF=np.array([14.,15.2,4.16,58.3]); VOL=np.array([33.7,36.5,10.,144.5]); MASS=np.array([24.5,27.8,8.4,114.]); TOPA=np.array([14.,15.2,4.16,12.3]); GND=np.array([0,0,0,46.])
AOP=dict(front=.5549,rear=.1395,single=.0594,living=.5487,kitchen=.1473)
def gains(h,house):   # measured heat gains W (Table 2.2, west and east)
    w=house=='W'; g=np.zeros(4)
    liv=(208 if w else 211) if 9<=h<18 else (311 if w else 324) if 18<=h<22 else (104 if w else 109) if 22<=h<24 else (37 if w else 36)
    kit=(134 if w else 138) if 9<=h<18 else (407 if w else 415) if 18<=h<20 else (182 if w else 159) if 20<=h<22 else (66 if w else 69)
    g[3]=liv+kit
    g[0]=(184 if w else 191) if 8<=h<9 else (126 if w else 131) if 9<=h<22 else (213 if w else 219) if 22<=h<23 else 118
    g[1]=(217 if w else 247) if 8<=h<9 else (143 if w else 159) if 9<=h<22 else (246 if w else 275) if 22<=h<23 else (130 if w else 142)
    g[2]=(141 if w else 109) if 8<=h<23 else (99 if w else 81); return g
def weather():
    x=pd.read_excel(D17+'/wx.xlsx',sheet_name=2).iloc[1:]; x.index=pd.to_datetime(x.iloc[:,0]); f=lambda c:pd.to_numeric(x[c],errors='coerce'); q=lambda s:s.resample('10min').mean().interpolate()
    db=pd.read_excel(D17+'/wx.xlsx',sheet_name=3); db=pd.Series(pd.to_numeric(db.iloc[:,1],errors='coerce').values,pd.to_datetime(db.iloc[:,0],errors='coerce')); db=db[db.index.notna()&db.notna()]
    w=pd.DataFrame(dict(ta=q(db),ws=q(f('Speed@10m')),rh=q(f('RH')),G=q(f('Total(SPN1).Avg1')).clip(lower=0),Dh=q(f('Diffuse(SPN1).Avg1')).clip(lower=0))).dropna(); w['Dh']=np.minimum(w.Dh,w.G)
    t=w.index-pd.Timedelta('1h')+pd.Timedelta('5min'); doy=t.dayofyear.values; g=2*np.pi/365*(doy-1); dec=.006918-.399912*np.cos(g)+.070257*np.sin(g)-.006758*np.cos(2*g)+.000907*np.sin(2*g); eq=229.18*(.000075+.001868*np.cos(g)-.032077*np.sin(g)-.014615*np.cos(2*g)-.040849*np.sin(2*g))
    ha=np.radians(15*((t.hour+t.minute/60).values+LON/15+eq/60-12)); la=np.radians(LAT); sn=np.sin(la)*np.sin(dec)+np.cos(la)*np.cos(dec)*np.cos(ha); al=np.arcsin(sn); az=np.arctan2(np.sin(ha),np.cos(ha)*np.sin(la)-np.tan(dec)*np.cos(la))+np.pi
    w['al'],w['az']=al,az; w['dn']=np.where(sn>np.sin(np.radians(3)),np.minimum((w.G-w.Dh)/np.maximum(sn,.05),1000),0); k=np.log(w.rh/100)+17.62*w.ta/(243.12+w.ta); td=243.12*k/(17.62-k); ep=.711+.0056*td+.000073*td**2; ep=ep+(1-ep)*.8*.5; w['sky']=(w.ta+273.15)*ep**.25-273.15; w['gnd']=w.ta.rolling('72h',min_periods=1).mean(); return w
BR=(.77,1700*840.); BI=(.56,1700*840.)
def build(house,o):
    F=facets(house); nz=4; idx=nz; M=[]; nodes=nz
    wall=[(i,f) for i,f in enumerate(F) if f[4]>0]; n=nz+6*len(wall)+2*nz; A=np.zeros((n,n)); C=np.zeros(n); C[:nz]=VOL*1206+o['furn']*AF; ext=np.zeros((n,len(F)))
    def link(i,j,g): A[i,i]+=g; A[j,j]+=g; A[i,j]-=g; A[j,i]-=g
    HI,HO=8.,20.; do=.105/2; di=.118/4; rc=1/1.57-1/HI-1/HO-.105/BR[0]-.118/BI[0]; assert rc>0
    p=nz
    for i,f in wall:
        ar=f[4]; r=[do/2/BR[0],do/BR[0],do/2/BR[0]+rc+di/2/BI[0]]+[di/BI[0]]*3; C[p:p+6]=np.r_[[do*BR[1]]*2,[di*BI[1]]*4]*ar
        for k in range(5): link(p+k,p+k+1,ar/r[k+1])
        link(p+5,f[0],ar/(di/2/BI[0]+1/HI)); ge=ar/(r[0]+1/HO); A[p,p]+=ge; ext[p,i]=ge; p+=6
    ms=p; dm=.0655/2
    for z in range(nz): am=MASS[z]*o['mass']; C[ms+2*z:ms+2*z+2]=dm*BI[1]*am; link(z,ms+2*z,am/(1/HI+dm/2/BI[0])); link(ms+2*z,ms+2*z+1,am/(dm/BI[0]))
    gw=np.zeros(nz)
    for f in F: gw[f[0]]+=f[2]*1.4
    gt=TOPA*.14; gg=GND*.6
    for z in range(nz): A[z,z]+=gw[z]+gt[z]+gg[z]
    return F,A,C,ext,ms,gw,gt,gg
# heat flow between rooms (room, room, area x U-value W/K): brick wall 2.1, wooden door 2.2, wooden floor 1.45, cavity brick party wall 1.18
PART=[(0,3,7.2*2.1+1.4*2.2+14.*1.45),(1,3,8.9*2.1+1.4*2.2+15.2*1.45),(2,3,3.1*2.1+1.4*2.2+4.16*1.45),(0,1,8.6*2.1),(0,2,5.3*2.1)]; PARTY=[(0,8.6*1.18),(1,10.3*1.18),(3,20.*1.18)]
def run(w,o,T0,openable=dict(E=False,W=True)):
    """Solve the two houses together. T0: {house: initial temperature of the four zones}"""
    H=['E','W']; X={h:build(h,o) for h in H}; n1=len(X['E'][2]); assert n1==len(X['W'][2]); off=dict(E=0,W=n1); n=2*n1; AA=np.zeros((n,n)); C=np.zeros(n); T=np.empty(n); ms=X['E'][4]; out={h:np.empty((len(w),4)) for h in H}; vent={h:np.empty((len(w),4)) for h in H}; pre={}
    for h in H:
        F,A,Ch,ext,_,gw,gt,gg=X[h]; k=off[h]; AA[k:k+n1,k:k+n1]=A; C[k:k+n1]=Ch; T[k:k+n1]=T0[h].mean(); T[k:k+4]=T0[h]
        for a,b_,u in PART:
            u=u*o['part']; AA[k+a,k+a]+=u; AA[k+b_,k+b_]+=u; AA[k+a,k+b_]-=u; AA[k+b_,k+a]-=u
        az=np.array([np.radians(f[1]) for f in F]); ct=(np.cos(w.al.values)[:,None]*np.cos(w.az.values[:,None]-az)).clip(0); beam=w.dn.values[:,None]*ct; dfu=(w.Dh.values*.5+w.G.values*.1)[:,None]; pre[h]=(beam*gang(ct)+dfu*.86,beam+dfu,np.array([f[3] for f in F]),np.array([f[0] for f in F]))
    for z,u in PARTY: u=u*o['party']; AA[z,z]+=u; AA[n1+z,n1+z]+=u; AA[z,n1+z]-=u; AA[n1+z,z]-=u
    hr=w.index.hour.values; v=w[['ta','ws','sky','G','gnd']].values; Cd=C/ST; di_=np.arange(n)
    for t in range(len(w)):
        ta,ws,sky,G,gnd=v[t]; h_=hr[t]; day=8<=h_<23; B=AA.copy(); b=Cd*T; B[di_,di_]+=Cd; lw=.9*4*SIG*(ta+273.15)**3*(ta-sky); occ=9<=h_<22
        for h in H:
            k=off[h]; F,A,Ch,ext,_,gw,gt,gg=X[h]; inc,tot,gl,zone=pre[h]; sh=o['shade'] if day else .6; qs=np.bincount(zone,.72*sh*inc[t]*gl,4); Tz=T[k:k+4]; f=np.zeros(4)
            if openable[h]:
                a=dict(front=AOP['front']*(Tz[0]>22),rear=AOP['rear']*(Tz[1]>22),single=AOP['single']*(Tz[2]>22),living=AOP['living']*(occ and Tz[3]>22),kitchen=AOP['kitchen']*(occ and Tz[3]>22)); a={q:x*(o['open'].get(q,1.) if isinstance(o['open'],dict) else o['open']) for q,x in a.items()}
                fl=lambda q,i:single(a[q],o['hop'],ws,Tz[i]-ta) if a[q]>0 else 0.
                f=np.array([fl('front',0),fl('rear',1),fl('single',2),fl('living',3)+fl('kitchen',3)])
                if day:
                    s_=a['front']+a['single']+a['living']; n_=a['rear']+a['kitchen']
                    if s_>0 and n_>0: x=.6*.4*np.sqrt(.5)*s_*n_/np.hypot(s_,n_)*ws*o['cross']; f=np.hypot(f,x*.5*np.array([a['front']/s_,a['rear']/n_,a['single']/s_,a['living']/s_+a['kitchen']/n_]))
            gv=(f+o['ach']*VOL/3600)*1206; B[k+np.arange(4),k+np.arange(4)]+=gv; vent[h][t]=f*3600/VOL
            if day:
                for z in range(3): m=.0469*np.sqrt(abs(Tz[z]-Tz[3])+.05)*1206; B[k+z,k+z]+=m; B[k+3,k+3]+=m; B[k+z,k+3]-=m; B[k+3,k+z]-=m
            b[k:k+n1]+=ext@(ta+(.6*tot[t]-.3*lw)/20.); b[k:k+4]+=(gv+gw)*ta+gt*(ta+(.7*G-lw)/20.)+gg*gnd+gains(h_,h)+.3*qs; b[k+ms+2*np.arange(4)]+=.7*qs
        T=np.linalg.solve(B,b)
        for h in H: out[h][t]=T[off[h]:off[h]+4]
    return {h:pd.DataFrame(out[h],w.index,R0) for h in H},{h:pd.DataFrame(vent[h],w.index,R0) for h in H}
def measured():
    X=pd.ExcelFile(D17+'/temp.xlsx'); r={}
    for h in 'EW':
        for i,k in ((1,'living'),(2,'kitchen'),(3,'front'),(4,'rear'),(5,'single')):
            t=pd.read_excel(X,[s for s in X.sheet_names if s.startswith(f'{h}.{i} ')][0],header=None); t=t[pd.to_numeric(t[0],errors='coerce').notna()]; r[h,k]=pd.Series(t[3].astype(float).values,pd.to_datetime(t[1]).dt.floor('h'))
    return pd.DataFrame(r)
WIN=dict(front=4.24,rear=2.02,single=1.29,living=5.14,kitchen=1.36); WF=lambda f:{k:.25*f*WIN[k]/AOP[k] for k in AOP}
BASE=dict(ach=.22,open=1.,hop=.31,cross=1.,shade=1.,mass=1.,furn=20000.,part=1.,party=1.)
VAR=dict(base={},infiltration_05=dict(ach=.5),opening_half=dict(open=.5),opening_5pct=dict(open=.05),height_12=dict(hop=1.2),no_cross=dict(cross=0.),glass_08=dict(shade=.8),mass_half=dict(mass=.5),mass_15=dict(mass=1.5),adiabatic=dict(part=0.,party=0.),party_only_off=dict(party=0.),
    tracer_gas=dict(open=dict(front=.615,rear=.762,single=1.51)),   # opening fitted to the tracer gas ventilation rate of 2021 (room temperature is not used)
    opening_5pct=dict(open=WF(.05),hop=1.2,ach=.5),opening_13pct=dict(open=WF(.13),hop=1.2,ach=.5))   # openings of the main calculation (5% of 25% of the window outline) and the upper value (13%)
def nightly(x,days,k0=23,k1=31):
    return pd.DataFrame({d:dict(mean=x[d+pd.Timedelta(hours=k0):d+pd.Timedelta(hours=k1-1)].mean(),start=x[d+pd.Timedelta(hours=k0)],end=x[d+pd.Timedelta(hours=k1-1)]) for d in days}).T
if __name__=='__main__':
    w=weather(); M=measured(); days=pd.date_range('2017-06-19','2017-07-05'); Q=[]; NI=[]
    for v,dv in VAR.items():
        o=BASE|dv; P={}
        T,ve=run(w,o,{h:np.array([M[h].iloc[0][k] for k in ('front','rear','single')]+[(M[h].iloc[0].living+M[h].iloc[0].kitchen)/2]) for h in 'EW'})
        for h in 'EW': P[h]=T[h].resample('h').mean(); P[h+'v']=ve[h]
        if v=='base': a=slice('2017-06-19','2017-07-06 08:00'); print('rest of house: measured living/kitchen, model',{h:(M[h,'living'][a].mean().round(2),M[h,'kitchen'][a].mean().round(2),P[h]['rest'][a].mean().round(2)) for h in 'EW'}); pd.concat({h:P[h] for h in 'EW'},axis=1).round(3).to_csv(O+'/uk_model_hourly.csv'); BASEP=P
        for k in ('front','rear','single'):
            mE,mW,pE,pW=[nightly(s,days) for s in (M['E',k],M['W',k],P['E'][k],P['W'][k])]; a=slice('2017-06-19','2017-07-06 08:00'); ix=M.loc[a].index.intersection(P['E'].loc[a].index); eE=P['E'][k][ix]-M['E',k][ix]; eW=P['W'][k][ix]-M['W',k][ix]; dm=mE['mean']-mW['mean']; dp=pE['mean']-pW['mean']; nv=P['Wv'][k]; nv=nv[(nv.index.hour>=23)|(nv.index.hour<7)]; nv=nv[a]
            Q.append(dict(case=v,room=k,closed_meas=mE['mean'].mean(),closed_model=pE['mean'].mean(),open_meas=mW['mean'].mean(),open_model=pW['mean'].mean(),effect_meas=dm.mean(),effect_model=dp.mean(),effect_r=np.corrcoef(dm,dp)[0,1],closed_drop_meas=(mE.start-mE.end).mean(),closed_drop_model=(pE.start-pE.end).mean(),open_drop_meas=(mW.start-mW.end).mean(),open_drop_model=(pW.start-pW.end).mean(),rmse_closed=(eE**2).mean()**.5,rmse_open=(eW**2).mean()**.5,ach_open_model=nv[nv>0].mean()))
            if v in('base','tracer_gas','adiabatic'): NI.append(pd.DataFrame(dict(case=v,room=k,night=days,closed_meas=mE['mean'].values,closed_model=pE['mean'].values,open_meas=mW['mean'].values,open_model=pW['mean'].values)))
    Q=pd.DataFrame(Q); g=Q.groupby('case',sort=False).mean(numeric_only=True).reset_index(); g['room']='mean of 3'; Q=pd.concat([Q,g]); Q[Q.select_dtypes('number').columns]=Q.select_dtypes('number').round(3); Q.to_csv(O+'/uk_model_check.csv',index=False); pd.concat(NI).round(3).to_csv(O+'/uk_model_nights.csv',index=False); pd.set_option('display.width',330,'display.max_columns',30); print(Q[(Q.case=='base')|(Q.room=='mean of 3')].T.to_string())
    # tracer gas (2021, east house, doors and curtains closed, windows fully open)
    TG=[('front','2021-07-21 00:12','2021-07-21 01:12',19.79),('front','2021-07-21 22:23','2021-07-21 22:59',34.44),('front','2021-07-22 22:48','2021-07-22 23:48',19.69),('rear','2021-07-21 00:06','2021-07-21 02:28',7.30),('rear','2021-07-21 22:18','2021-07-21 23:44',8.84),('rear','2021-07-22 22:46','2021-07-23 00:46',7.21),('single','2021-07-21 00:13','2021-07-21 01:13',7.56),('single','2021-07-21 22:32','2021-07-21 23:32',6.14)]
    rd=lambda f:pd.read_csv(f'{D21}/{f}.csv',na_values=['NA']); Y=rd('East_AT'); Y.index=pd.to_datetime(Y.date.str.replace('Z','')); X=rd('Weather').iloc[:,:9]; X.index=pd.to_datetime(X['Date/Time'],dayfirst=True,errors='coerce'); X=X[X.index.notna()]; X=X[~X.index.duplicated()].sort_index().resample('h').first(); q_=['Dry Bulb (degC)','Wind Speed (m/s)']; X[q_]=X[q_].interpolate(limit=2); c=dict(front='U53_frontbedroom_centre_1.1m',rear='U70_rearbedroom',single='U79_singlebedroom'); r=[]
    for k,s,e,m in TG:
        s,e=pd.Timestamp(s).floor('h'),pd.Timestamp(e).floor('h'); ti=Y[c[k]][s:e].mean(); to=X['Dry Bulb (degC)'][s:e].mean(); ws=X['Wind Speed (m/s)'][s:e].mean(); r.append(dict(room=k,start=s,indoor=ti,outdoor=to,wind=ws,measured_ls=m,model_h031=1000*single(AOP[k],.31,ws,ti-to),model_h12=1000*single(AOP[k],1.2,ws,ti-to)))
    r=pd.DataFrame(r); r['ratio']=r.model_h031/r.measured_ls; r[r.select_dtypes('number').columns]=r.select_dtypes('number').round(2); r=r.dropna(); r.to_csv(O+'/uk_tracer_gas.csv',index=False); print(r.to_string(index=False)); print(r.groupby('room')[['measured_ls','model_h031','model_h12']].mean().round(1), r[['measured_ls','model_h031','model_h12']].sum())
