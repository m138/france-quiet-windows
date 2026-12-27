"""Input for the comparison with EnergyPlus. For n dwellings in Lyon,
(1) the room temperature calculation (rooms.py) is run without the shadows of surrounding buildings and the night temperatures are summarized (model_results.csv);
(2) EnergyPlus input files (idf/) and a weather file (lyon_2026.epw) are written for the same dwellings and weather.
Cases: opening 0005, 001, 002, 005, 1 (0.5, 1, 2, 5 and 100% of 25% of the window area); suffix q = the air flow of our calculation is given to EnergyPlus. shut = closed at night (23:00-07:00 local time), open = open all night. By day, windows are open in every case when the room is above 22 °C and it is cooler outdoors.
Times are in UTC (time zone 0 in the EPW file, night = 21:00-05:00 UTC). Local time is UTC+2.
usage: make_cases.py n outdir"""
import sys,os,numpy as np,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import rooms as r
n,O=int(sys.argv[1]),sys.argv[2]; os.makedirs(O+'/idf',exist_ok=True); city='lyon'; cap={}
f0,c0,s0,k0=r.faces,r.cases,r.solve,r.climate
r.faces=lambda cl,city,bg,top,shadow=True:f0(cl,city,bg,top,False)          # no shadows of surrounding buildings
def cases(D,top,var): c=c0(D,top,var); cap['D'],cap['c']=D.copy(),c; return c
def solve(ta,*a,**k):
    o=s0(ta,*a,**k); cap['T']=o[0]; wind,Aop,cross,c=a[1],a[5],a[6],a[7]; P=np.vstack([np.full((1,o[0].shape[1]),ta[:144].mean()),o[0][:-1]]); F=np.zeros_like(P)   # air flow through windows m3/s (the equation of rooms.solve, room temperature of the previous step)
    for t in range(len(ta)): dt=P[t]-ta[t]; F[t]=((Aop[t]>0)&(dt>0)&(P[t]>22.))*np.hypot(r.single_sided_flow(Aop[t],1.2,wind[t],dt),cross[t]*wind[t])
    cap['flow']=F; return o
def climate(city,lon,lat): cl,info=k0(city,lon,lat); cap['cl'],cap['info'],cap['ll']=cl,info,(lon,lat); return cl,info
r.cases,r.solve,r.climate=cases,solve,climate
T={}
CASES=tuple((f'{sc}{k}',v,sc) for k,v in (('0005','f0.005'),('001','f0.01'),('002','f0.02'),('005','f0.05'),('1','f1')) for sc in ('shut','open'))   # use the ventilation equation of EnergyPlus
FL={}
for nm,var,sc in CASES: r.run(city,n,3,var,(sc,)); T[nm]=cap['T'].copy(); FL[nm]=cap['flow'].copy()
QC=('shut005','open005','shut1','open1')   # suffix q: the air flow of our calculation is given to EnergyPlus (compares only the heat balance)
for nm in QC: T[nm+'q']=T[nm]
D,c,cl,(lon,lat)=cap['D'].reset_index(drop=True),cap['c'],cap['cl'],cap['ll']; V=r.V; w=D[V].values.astype(float); loc=cl['loc']; hr=loc.hour.values
night=(hr>=23)|(hr<7); hw=(loc>='2026-06-17 12:00')&(loc<'2026-07-03 12:00'); su=(loc>='2026-06-01')&(loc<'2026-09-01')
R=pd.DataFrame(dict(case=[f'd{i:02d}' for i in range(len(D))],floor=c['floor'],win_N=w[:,0],win_E=w[:,1],win_S=w[:,2],win_W=w[:,3],year=D.annee_construction_dpe.values,slab=c['slab'],u_window=c['uw'],ins_wall=c['ins_wall'],ins_roof=c['ins_roof'],shutter=(~D.noshut.values.astype(bool))*1))
for nm in T: R['model_hw_'+nm]=T[nm][night&hw].mean(0); R['model_su_'+nm]=T[nm][night&su].mean(0)
R.round(4).to_csv(O+'/model_results.csv',index=False); print(R.round(2).to_string()); print(R.filter(like='model_').mean().round(3))
# weather (EPW): hourly values of the same station as in the calculation. Row H is the hour that ends at H UTC.
W,info=r.weather(city,lon,lat); H=W.index; t=cl['t']; k=((t-pd.Timestamp('2026-05-20'))//pd.Timedelta('1h')).values; hm=lambda x:pd.Series(x).groupby(k).mean().reindex(range(len(H))).values
dn,dif,G=hm(cl['dn']),hm(cl['dif']),W.G.clip(lower=0).values; sky=np.interp(H.asi8,t.asi8,cl['sky']); ta=np.interp(H.asi8,t.asi8,cl['ta']); ir=5.67e-8*(sky+273.15)**4
P=pd.concat([pd.read_parquet(f'data/wxh/{d}.parquet',columns=['NUM_POSTE','NOM_USUEL']).drop_duplicates() for d in r.DEP[city]]); sid=P[P.NOM_USUEL==info['station']].NUM_POSTE.iloc[0]
dd=pd.read_parquet('data/wind_dd.parquet'); dd=dd[dd.NUM_POSTE==int(sid)].set_index('AAAAMMJJHH').DD.reindex(pd.Index(H.strftime('%Y%m%d%H').astype('int64'))).ffill().bfill().values; assert np.isfinite(dd).all() and len(set(dd))>10
es=lambda x:6.112*np.exp(17.62*x/(243.12+x)); rh=np.clip(100*es(W.TD.values)/es(ta),5,100); L=[f'LOCATION,Lyon {info["station"]},-,FRA,Meteo-France 2026,000000,{lat:.3f},{lon:.3f},0.0,200.0','DESIGN CONDITIONS,0','TYPICAL/EXTREME PERIODS,0','GROUND TEMPERATURES,0','HOLIDAYS/DAYLIGHT SAVINGS,No,0,0,0','COMMENTS 1,Hourly observations of Meteo-France (Licence Ouverte 2.0) as used by the room model; times are UTC','COMMENTS 2,Direct and diffuse split and sky radiation as in the room model','DATA PERIODS,1,1,Data,Wednesday,5/20,8/31']
for i,h in enumerate(H):
    b=h-pd.Timedelta('1h'); L.append(','.join(map(str,[b.year,b.month,b.day,b.hour+1,0,'?9?9?9?9E0?9?9?9?9?9?9?9?9?9?9?9?9?9?9?9*9*9*9*9*9',round(ta[i],2),round(W.TD.values[i],2),round(rh[i]),101325,9999,9999,round(ir[i],1),round(G[i],1),round(dn[i],1),round(dif[i],1),999999,999999,999999,9999,int(dd[i]),round(W.FF.values[i],1),int(round(W.N.values[i]*10/8)),int(round(W.N.values[i]*10/8)),9999,99999,9,999999999,999,0.999,0,88,0.2,0,0])))
open(O+'/lyon_2026.epw','w',newline='\n').write('\n'.join(L)+'\n'); print('epw rows',len(H),info)
# EnergyPlus input
def idf(i,nm):
    af,wq,sl=c['floor'][i],w[i],c['slab'][i]; sh=.35 if R.shutter[i] else .6; fq=nm.endswith('q'); fo=.25*(0 if fq else {'0005':.005,'001':.01,'002':.02,'005':.05,'1':1.}[nm[4:]]); need=3*wq/2.5; Lx=max(np.sqrt(af),need[0],need[2])+.01; Ly=max(af/Lx,need[1],need[3])+.01; Fy=af/Lx; Z0=10.; Z1=12.5
    s=f'''Version,25.1;
SimulationControl,No,No,No,No,Yes;
Building,flat_{i:02d},0,Country,0.04,0.2,FullExterior,60,6;
Timestep,6;
HeatBalanceAlgorithm,ConductionTransferFunction;
SurfaceConvectionAlgorithm:Inside,TARP;
SurfaceConvectionAlgorithm:Outside,DOE-2;
RunPeriod,summer,5,20,2026,8,31,2026,Wednesday,No,No,No,Yes,Yes;
Site:GroundTemperature:BuildingSurface,18,18,18,18,18,18,18,18,18,18,18,18;
GlobalGeometryRules,UpperLeftCorner,Counterclockwise,World;
ScheduleTypeLimits,frac,0,1,Continuous;
Schedule:Constant,on,frac,1;
Schedule:Compact,night_shut,frac,Through: 12/31,For: AllDays,Until: 05:00,0,Until: 21:00,1,Until: 24:00,0;
Material,conc_wall,MediumRough,0.15,1.6,2300,880,0.9,0.6,0.6;
Material,conc_ceil,MediumRough,0.15,1.6,{2300*sl:.0f},880,0.9,0.6,0.6;
Material,conc_floor,MediumRough,0.10,1.6,{2300*sl:.0f},880,0.9,0.6,0.6;
Material,ins_wall,MediumRough,{max(c['ins_wall'][i],.005):.3f},0.04,30,1400,0.9,0.6,0.6;
Material,ins_ceil,MediumRough,{max(c['ins_roof'][i],.005):.3f},0.04,30,1400,0.9,0.6,0.6;
Material:NoMass,light,MediumRough,1.0,0.9,0.6,0.6;
WindowMaterial:SimpleGlazingSystem,glass,{c['uw'][i]:.2f},{.7*.6*sh:.3f};
Construction,ext_wall,conc_wall,ins_wall;
Construction,ceiling,conc_ceil,ins_ceil;
Construction,floor,conc_floor;
Construction,partition,light;
Construction,window,glass;
Zone,room,0,0,0,0,1,1,autocalculate,{af*2.5:.2f},{af:.2f};
ZoneCapacitanceMultiplier:ResearchSpecial,furniture,room,{(2.5*1.2*1005+12000)/(2.5*1.2*1005):.3f},1,1,1;
OtherEquipment,gains,None,room,on,EquipmentLevel,{4*af:.1f},,,0,0,0;
ZoneInfiltration:DesignFlowRate,base,room,on,AirChanges/Hour,,,,0.5,1,0,0,0;
Output:Variable,*,Zone Mean Air Temperature,Timestep;
Output:Variable,*,Site Outdoor Air Drybulb Temperature,Timestep;
Output:Variable,*,Zone Ventilation Mass Flow Rate,Timestep;
Output:Variable,*,Zone Ventilation Current Density Volume Flow Rate,Timestep;
Output:Variable,*,Zone Ventilation Standard Density Volume Flow Rate,Timestep;
OutputControl:Table:Style,Comma;
'''
    if fq: s+=f"ScheduleTypeLimits,any;\nSchedule:File,flow,any,../../flow/{nm[:-1]}.csv,{i+1},1,8760,Comma,No,10,No;\nZoneVentilation:DesignFlowRate,vent,room,flow,Flow/Zone,1,,,,Natural,0,1,1,0,0,0,-100,,100,,-100,,-100,,100,,40;\n"
    surf=lambda name,typ,con,bc,sun,pts:f"BuildingSurface:Detailed,{name},{typ},{con},room,,{bc},,{sun},4,"+','.join(f'{x:.3f},{y:.3f},{z:.3f}' for x,y,z in pts)+';\n'
    s+=surf('floor','Floor','floor','Adiabatic','NoSun,NoWind,0',[(0,0,Z0),(0,Fy,Z0),(Lx,Fy,Z0),(Lx,0,Z0)])+surf('ceiling','Ceiling','ceiling','Adiabatic','NoSun,NoWind,0',[(0,Fy,Z1),(0,0,Z1),(Lx,0,Z1),(Lx,Fy,Z1)])
    # each side: exterior part (width = window area x 3 / 2.5; opaque part twice the window area) and the remaining adiabatic part
    W_=dict(N=(lambda a,b:[(b,Ly,Z1),(b,Ly,Z0),(a,Ly,Z0),(a,Ly,Z1)],Lx,0),E=(lambda a,b:[(Lx,a,Z1),(Lx,a,Z0),(Lx,b,Z0),(Lx,b,Z1)],Ly,90),S=(lambda a,b:[(a,0,Z1),(a,0,Z0),(b,0,Z0),(b,0,Z1)],Lx,180),W=(lambda a,b:[(0,b,Z1),(0,b,Z0),(0,a,Z0),(0,a,Z1)],Ly,270))
    for q,(o,(fn,Lq,az)) in enumerate(W_.items()):
        e=need[q]
        if e>0:
            s+=surf('ext_'+o,'Wall','ext_wall','Outdoors','SunExposed,WindExposed,autocalculate',fn(0,e)); zb=Z0+.9; zt=zb+wq[q]/(.9*e); wp=[p for p in fn(.05*e,.95*e)]; wp=[(x,y,zt if z==Z1 else zb) for x,y,z in wp]
            s+=f"FenestrationSurface:Detailed,win_{o},Window,window,ext_{o},,autocalculate,,1,4,"+','.join(f'{x:.3f},{y:.3f},{z:.3f}' for x,y,z in wp)+';\n'
            if not fq: s+=f"ZoneVentilation:WindandStackOpenArea,vent_{o},room,{fo*wq[q]:.4f},{'night_shut' if nm.startswith('shut') else 'on'},autocalculate,{az},0.3,autocalculate,22,,100,,0,,-100,,100,,40;\n"
        if Lq-e>.02: s+=surf('int_'+o,'Wall','partition','Adiabatic','NoSun,NoWind,0',fn(e,Lq))
    open(f'{O}/idf/d{i:02d}_{nm}.idf','w',newline='\n').write(s)
for i in range(len(D)):
    for nm in T: idf(i,nm)
print('idf files',len(T)*len(D))
os.makedirs(O+'/flow',exist_ok=True); i0=int((cl['t'][0]-pd.Timedelta('5min')-pd.Timestamp('2026-01-01'))/pd.Timedelta('10min'))
for nm in QC: Y=np.zeros((52560,len(D))); Y[i0:i0+len(FL[nm])]=FL[nm]; np.savetxt(f'{O}/flow/{nm}.csv',Y,fmt='%.4g',delimiter=',',header=','.join(R.case),comments='',newline='\n'); R['model_ach_'+nm]=3600*FL[nm][night&hw].mean(0)/(c['floor']*2.5)
R.round(4).to_csv(O+'/model_results.csv',index=False)
ix=cl['t']; N=[]
for nm in T:
    if nm.endswith('q'): continue
    Z=pd.DataFrame(T[nm],index=ix,columns=R.case); o=pd.Series(cl['ta'],index=ix); h=lambda q,a,b:q[a:b].mean()
    for d in pd.date_range('2026-06-01','2026-08-30'):
        e=lambda x:d+pd.Timedelta(x); N.append(pd.DataFrame(dict(run=nm,case=R.case,night=d.strftime('%Y-%m-%d'),t23=h(Z,e('20h30min'),e('21h30min')).values,t7=h(Z,e('28h30min'),e('29h30min')).values,out=h(o,e('21h'),e('29h')))))
pd.concat(N).round(3).to_csv(O+'/../model_nights.csv',index=False); print(R.filter(like='model_ach').mean().round(2).to_dict())
