"""Cause of the difference from EnergyPlus: the heat balance of our calculation is kept and only the equation for ventilation through windows is replaced by ZoneVentilation:WindandStackOpenArea of EnergyPlus.
EnergyPlus: for each window Q = sqrt((Cw A v)^2 + (Cd A sqrt(2 g dH dT/T))^2), Cw = 0.55-0.30 (linear in the angle between wind and window, 0-180 degrees), Cd = 0.40+0.0045 dT, dH = 0.3 m. The air flows of the windows are added.
Our calculation: single-sided ventilation of De Gids and Phaff and cross-flow between windows on two sides.
usage: flow_swap.py kitdir run1dir outdir  (kitdir contains lyon_2026.epw and model_results.csv)"""
import os,sys,numpy as np,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import rooms as r
K,E1,O=sys.argv[1:4]; f0,s0,k0,q0=r.faces,r.solve,r.climate,r.single_sided_flow; cap={}; r.faces=lambda cl,city,bg,top,shadow=True:f0(cl,city,bg,top,False)
dd=np.array([float(l.split(',')[20]) for l in open(K+'/lyon_2026.epw').read().splitlines()[8:]]); M=pd.read_csv(K+'/model_results.csv'); w=M[['win_N','win_E','win_S','win_W']].values; share=w/w.sum(1,keepdims=True); st={}
def climate(*a): cl,i=k0(*a); cap['cl']=cl; return cl,i
def eflow(area,h,wind,dt):
    t=st['t']; st['t']+=1; dr=dd[min(t//6,len(dd)-1)]; g=np.abs((np.array([0,90,180,270.])-dr+180)%360-180); cw=.55-.25*g/180; d=np.abs(dt); cd=.40+.0045*d; stack=cd*np.sqrt(2*9.81*.3*d/299.); return area*(share*np.hypot(cw[None]*wind,stack[:,None])).sum(1)
def solve(ta,tsky,wind,q,sw,sr,A,cr,c,ac=None):
    st['t']=0
    if cap['eq']=='eplus': r.single_sided_flow=eflow; cr=[0.]*len(ta)
    else: r.single_sided_flow=q0
    o=s0(ta,tsky,wind,q,sw,sr,A,cr,c,ac); cap['T']=o[0]; P=np.vstack([np.full((1,o[0].shape[1]),ta[:144].mean()),o[0][:-1]]); st['t']=0; F=np.zeros_like(P)
    for t in range(len(ta)): dt=P[t]-ta[t]; F[t]=((A[t]>0)&(dt>0)&(P[t]>22.))*np.hypot(r.single_sided_flow(A[t],1.2,wind[t],dt),cr[t]*wind[t])
    cap['F']=F; return o
r.climate,r.solve=climate,solve; R=M[['case','floor']].copy()
for eq in ('own','eplus'):
    cap['eq']=eq
    for v,l in (('f0.05','005'),('f1','1')):
        for sc in ('shut','open'):
            r.run('lyon',len(M),3,v,(sc,)); loc=cap['cl']['loc']; h=loc.hour.values; m=((h>=23)|(h<7))&(loc>='2026-06-17 12:00')&(loc<'2026-07-03 12:00'); R[f'{eq}_{sc}{l}']=cap['T'][m].mean(0); R[f'{eq}_ach_{sc}{l}']=3600*cap['F'][m].mean(0)/(M.floor.values*2.5)
E=pd.read_csv(E1+'/comparison.csv'); assert (E.case==R.case).all(); S=[]
for l in ('005','1'):
    for k in ('shut','open'): S.append(dict(quantity=k+l,own=R[f'own_{k}{l}'].mean(),own_with_eplus_flow=R[f'eplus_{k}{l}'].mean(),eplus=E[f'eplus_hw_{k}{l}'].mean(),corr=np.corrcoef(R[f'eplus_{k}{l}'],E[f'eplus_hw_{k}{l}'])[0,1]))
    f=lambda a,b:R[f'{a}_shut{l}']-R[f'{a}_open{l}']; e=E[f'eplus_hw_shut{l}']-E[f'eplus_hw_open{l}']; S.append(dict(quantity='loss'+l,own=f('own',0).mean(),own_with_eplus_flow=f('eplus',0).mean(),eplus=e.mean(),corr=np.corrcoef(f('eplus',0),e)[0,1])); S.append(dict(quantity='ach open'+l,own=R[f'own_ach_open{l}'].mean(),own_with_eplus_flow=R[f'eplus_ach_open{l}'].mean()))
S=pd.DataFrame(S).round(3); S.to_csv(O+'/flow_swap.csv',index=False); print(S.to_string())
