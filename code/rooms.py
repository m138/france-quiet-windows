"""Room temperature every 10 minutes in summer 2026 for real dwellings (window area by orientation and floor area). Includes shadows of surrounding buildings, the angular response of the glazing, limits on window opening due to noise, and cooling.
Walls, roof and floor are solved with an implicit finite-difference scheme (one zone, 15 nodes). Only the ventilation through windows changes with time, so the inverse is computed once and corrected with a rank-one update.
usage: rooms.py CITY n seed variant[,variant] outdir"""
import sys,os,glob,numpy as np,pandas as pd,pyproj
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import room
from room import CONCRETE,layers,single_sided_flow
V=['surface_vitree_nord','surface_vitree_est','surface_vitree_sud','surface_vitree_ouest']; ST=600; DEP=dict(lille=['59'],paris=['75','92','94'],strasbourg=['67'],rennes=['35'],lyon=['69'],toulouse=['31'],marseille=['13'])
def gang(ct,p=2,qc=4):
    """Ratio of the solar heat gain coefficient by angle of incidence (Karlsson & Roos 2000; double glazing p=2, uncoated qc=4). 1 at normal incidence, 0 at 90 degrees."""
    z=np.degrees(np.arccos(np.clip(ct,0,1)))/90; a,b=8,.25/qc; return np.clip(1-a*z**(5.2+.7*qc)-b*z**2-(1-a-b)*z**((5.26+.06*p)+(.73+.04*p)*qc),0,1)
def solve(ta,tsky,wind,qsun,swall,sroof,Aop,cross,c,ac=None,accum=None):
    """qsun [t,n] solar gain through windows W; swall [t,n] mean radiation on the outer walls W/m2; Aop [t] -> opening m2 [2,n]; ac [t] cooling allowed. c: dictionary of arrays"""
    n=len(c['floor']); HI,HO=8.,20.; rw,cw=layers(c['concrete'],c['ins_wall'],n); rr,cr=layers(c['concrete'],c['ins_roof'],n); m=6; N=15; af=c['floor']; A=np.zeros((n,N,N)); C=np.zeros((n,N)); C[:,0]=af*2.5*1.2*1005+c['furn']*af
    def link(i,j,g): A[:,i,i]+=g; A[:,j,j]+=g; A[:,i,j]-=g; A[:,j,i]-=g
    ext=[]
    for s,r,k_,ar,on in ((1,rw,cw,c['wall'],1.),(1+m,rr,cr,af,c['top'])):
        for k in range(m): C[:,s+k]=k_[k]*ar*(1 if s==1 else c['slab'])
        for k in range(m-1): link(s+k,s+k+1,ar/r[k+1])
        link(s+m-1,0,ar/(r[m]+1/HI)); ge=on*ar/(r[0]+1/HO); A[:,s,s]+=ge; ext.append(ge)
    s=1+2*m; C[:,s:s+2]=(.05*CONCRETE[1]*af*c['slab'])[:,None]; link(0,s,af/(1/HI+.025/CONCRETE[0])); link(s,s+1,af/(.05/CONCRETE[0]))
    gw=c['win']*c['uw']; A[:,0,0]+=gw; M=A.copy(); i=np.arange(N); M[:,i,i]+=C/ST; I=np.linalg.inv(M); I0=I[:,:,0]; I00=I[:,0,0]; C/=ST
    T=np.full((n,N),ta[:144].mean()); out=np.empty((len(ta),n),'f4'); Q=np.zeros((len(ta),n),'f4') if ac is not None else None; vb=c['ach']*af*2.5/3600
    for t in range(len(ta)):
        dt=T[:,0]-ta[t]; a=Aop[t]; op=(a>0)&(dt>0)&(T[:,0]>22.); f=single_sided_flow(a,1.2,wind[t],dt); f=np.hypot(f,cross[t]*wind[t]); gv=(vb+op*f)*1206.
        lw=.9*4*room.SIGMA*(ta[t]+273.15)**3*(ta[t]-tsky[t]); b=C*T; b[:,0]+=(gv+gw)*ta[t]+4.*af+.3*qsun[t]; b[:,s]+=.7*qsun[t]
        b[:,1]+=ext[0]*(ta[t]+(.6*swall[t]-.3*lw)/HO); b[:,1+m]+=ext[1]*(ta[t]+(.7*sroof[t]-lw)/HO)
        T=np.einsum('nij,nj->ni',I,b); d=1+gv*I00; T-=I0*(gv*T[:,0]/d)[:,None]
        if ac is not None and ac[t]: q=np.maximum(0,T[:,0]-c['set'])*d/I00; T-=I0*(q/d)[:,None]; Q[t]=q
        out[t]=T[:,0]
    return out,Q
def weather(city,lon,lat):
    W=pd.concat([pd.read_parquet(f'data/wxh/{d}.parquet') for d in DEP[city]]); W['G']=W.GLO.fillna(W.GLO2)/.36; n=W.groupby('NUM_POSTE')[['T','TD','FF','G']].count(); P=W.drop_duplicates('NUM_POSTE').set_index('NUM_POSTE'); D=np.hypot((P.LAT-lat)*111.2,(P.LON-lon)*111.2*np.cos(np.radians(lat)))
    s=D[n.index[(n[['T','TD','FF']]>2300).all(axis=1)]].idxmin(); g=D[n.index[n.G>2300]].idxmin(); H=pd.date_range('2026-05-20 01:00','2026-09-01 00:00',freq='h'); f=lambda k,c:W[W.NUM_POSTE==k].assign(t=lambda x:pd.to_datetime(x.AAAAMMJJHH.astype(str),format='%Y%m%d%H')).set_index('t')[c].reindex(H)
    miss={}; o={}
    for c,k in (('T',s),('TD',s),('FF',s),('G',g)): x=f(k,c); miss[c]=round(100*x.isna().mean(),1); o[c]=x.interpolate(limit_direction='both')
    N=f(s,'N'); o['N']=N.fillna(4).clip(0,8); info=dict(station=P.NOM_USUEL[s],km=round(D[s],1),sun_station=P.NOM_USUEL[g],sun_km=round(D[g],1),missing_pct=miss,cloud_missing=round(100*N.isna().mean())); return pd.DataFrame(o),info
def climate(city,lon,lat):
    W,info=weather(city,lon,lat); t=pd.date_range('2026-05-20 00:05','2026-08-31 23:55',freq='10min'); h=np.r_[W.index.asi8]; ip=lambda x:np.interp(t.asi8,h,x); ta,td,ff,cl=(ip(W[c].values) for c in ('T','TD','FF','N'))
    k=((t-pd.Timestamp('2026-05-20'))//pd.Timedelta('1h')).values; G=W.G.values[k]; doy=t.dayofyear.values; g=2*np.pi/365*(doy-1); dec=.006918-.399912*np.cos(g)+.070257*np.sin(g)-.006758*np.cos(2*g)+.000907*np.sin(2*g); eq=229.18*(.000075+.001868*np.cos(g)-.032077*np.sin(g)-.014615*np.cos(2*g)-.040849*np.sin(2*g))
    sol=(t.hour+t.minute/60).values+lon/15+eq/60; ha=np.radians(15*(sol-12)); la=np.radians(lat); sn=np.sin(la)*np.sin(dec)+np.cos(la)*np.cos(dec)*np.cos(ha); al=np.arcsin(sn); az=np.arctan2(np.sin(ha),np.cos(ha)*np.sin(la)-np.tan(dec)*np.cos(la))+np.pi
    sh=pd.Series(sn.clip(0)).groupby(k).transform('mean').values; e0=1361*(1+.033*np.cos(2*np.pi*doy/365)); kt=np.clip(G/np.maximum(e0*sh,30),0,1); fd=np.where(kt<=.22,1-.09*kt,np.where(kt<=.8,.9511-.1604*kt+4.388*kt**2-16.638*kt**3+12.336*kt**4,.165)); up=sn>np.sin(np.radians(1)); dn=np.where(up,np.minimum(G*(1-fd)/np.maximum(sh,.03),e0*.8),0)
    dif=np.where(sn>0,np.maximum(G*fd,0),0); ep=.711+.0056*td+.000073*td**2; ep=ep+(1-ep)*.8*(cl/8); sky=(ta+273.15)*ep**.25-273.15; loc=t+pd.Timedelta('2h'); return dict(t=t,loc=loc,ta=ta,sky=sky,ff=ff,G=np.where(sn>0,G,0),dn=dn,dif=dif,al=al,az=az,sol=sol%24,doy=doy),info
def faces(cl,city,bg,top,shadow=True):
    """Direct radiation by building x orientation [t,nb,4] (sunlit fraction, before radiation and angular factor are applied) and the visible sky fraction."""
    S=pd.read_parquet(f'data/shade/{city}_shade.parquet'); S=S[S.top==top].set_index(['bg','q']); ix=pd.MultiIndex.from_product([bg,range(4)]); S=S.reindex(ix); svf=S.svf.values.reshape(-1,4); L=np.full((3,32,len(bg),4),np.nan,'f4')
    for i in range(3):
        for j in range(32):
            if f'L{i}_{j}' in S: L[i,j]=S[f'L{i}_{j}'].values.reshape(-1,4)
    L=np.nan_to_num(L); x=np.clip((cl['sol']-4.25)/.5,0,30.999); j=x.astype(int); fj=(x-j)[:,None,None]; d=np.interp(cl['doy'],[172,202,233],[0,1,2]).clip(0,1.999); i=d.astype(int); fi=(d-i)[:,None,None]
    lit=(1-fi)*((1-fj)*L[i,j]+fj*L[i,j+1])+fi*((1-fj)*L[i+1,j]+fj*L[i+1,j+1]); return (lit,svf) if shadow else (np.ones_like(lit),np.where(np.isnan(svf),svf,1.))
def cases(D,top,var):
    a=D.annee_construction_dpe.fillna(1960).values; e=np.digitize(a,[1975,1990,2006]); f=D.surface_habitable_logement.values.astype(float); w=D[V].values.sum(1); q=lambda *v:np.array(v,float)[e]; one=np.ones(len(D)); sl=D.classe_inertie.map({'Légère':.4,'Moyenne':.7,'Lourde':1.,'Très Lourde':1.3}).fillna(.7).values
    return dict(floor=f,win=w,wall=2*w,uw=q(2.7,2.5,2.2,1.5),ins_wall=q(.02,.05,.08,.12),ins_roof=q(.05,.08,.15,.2),concrete=.15*one,slab=sl,furn=12000.*one,ach=(1. if var=='ach1' else .5)*one,top=top*one,set=26.*one)
def run(city,n,seed,var,only=None):
    Z=pd.read_parquet('data/noisy_hot_records.parquet'); Z=Z[Z.city==city]; D=pd.read_parquet(f'data/out/{city}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); D=D.loc[Z.index]; assert (D.bg.values==Z.bg.values).all(); D[['qmin','mx','nside','noac','noshut']]=Z[['q','mx','nside','noac','noshut']].values
    F=pd.read_parquet(f'data/out/{city}_pts.parquet',columns=['x','y']); lon,lat=pyproj.Transformer.from_crs(2154,4326,always_xy=True).transform(F.x.mean(),F.y.mean()); cl,info=climate(city,lon,lat)
    from window_model import panel
    P=panel(city).pivot(index='bg',columns='q',values='n').reindex(columns=range(4)); D=D.sample(min(n,len(D)),random_state=seed).reset_index(drop=True); bg=D.bg.unique(); bi=pd.Index(bg).get_indexer(D.bg); top=1 if var=='top' else 0; lit,svf=faces(cl,city,bg,top,var!='noshadow'); w=D[V].values.astype(float); has=w>0
    ok=~(has&np.isnan(svf[bi])).any(1); D,w,has,bi=D[ok].reset_index(drop=True),w[ok],has[ok],bi[ok]; N=P.reindex(D.bg).values; naz=np.radians(np.array([0,90,180,270.])); ct=np.cos(cl['al'])[:,None]*np.cos(cl['az'][:,None]-naz); ct=ct.clip(0); ga=np.ones_like(ct) if var=='noangle' else gang(ct); gd=1. if var=='noangle' else .86
    sf=np.nan_to_num(svf); beam=lit*(cl['dn'][:,None]*ct)[:,None,:]; dfu=cl['dif'][:,None,None]*.5*sf[None]+.1*cl['G'][:,None,None]*np.maximum(sf[None],.3); inc=beam*ga[:,None,:]+dfu*gd; tot=beam+dfu
    shut=~D.noshut.values.astype(bool); sh=np.where(shut,{'shutopen':.6,'shutclosed':.15}.get(var,.35),.6); wn=w/w.sum(1,keepdims=True); qs=np.stack([(inc[:,bi[k:k+500]]*w[None,k:k+500]).sum(2) for k in range(0,len(D),500)],0) if False else np.concatenate([np.einsum('tnq,nq->tn',inc[:,bi[k:k+500]],w[k:k+500]) for k in range(0,len(D),500)],1)
    qs=qs*(.7*.6*sh)[None]; sw=np.concatenate([np.einsum('tnq,nq->tn',tot[:,bi[k:k+500]],wn[k:k+500]) for k in range(0,len(D),500)],1); c=cases(D,top,var); ta=cl['ta'].copy(); hr=cl['loc'].hour.values
    if var=='uhi': ta+=np.where((hr>=21)|(hr<8),2.,0.)
    night=(hr>=23)|(hr<7); fo=.25*(float(var[1:]) if var[0]=='f' and var[1:2].isdigit() else {'half':.5,'double':2.}.get(var,1.))   # e.g. f0.1: a tenth of the basic opening
   
    def openings(mask):
        a=fo*w*mask; A=a.sum(1); s=np.sort(a,1)[:,::-1]; x=s[:,0]*s[:,1]/np.maximum(np.hypot(s[:,0],s[:,1]),1e-9); return A,.6*.4*np.sqrt(.5)*x
    AL=openings(has); QU=openings(has&(N<50)); NO=openings(has*(.1 if var=='ajar' else 0.))   # ajar: a tenth of the opening stays open instead of closing
    sc={'open':(AL,None),'quiet':(QU,None),'shut':(NO,None),'ac':(NO,(hr>=18)|(hr<8))}; hw=(cl['loc']>='2026-06-17 12:00')&(cl['loc']<'2026-07-03 12:00'); su=(cl['loc']>='2026-06-01')&(cl['loc']<'2026-09-01'); R=[]
    for k in (only or sc):
        o,ac=sc[k]; Aop=[o[0] if x else AL[0] for x in night]; cr=[o[1] if x else AL[1] for x in night]; T,Q=solve(ta,cl['sky'],cl['ff'],qs,sw,cl['G'],Aop,cr,c,ac); r=D[['bg','qmin','mx','nside','noac','noshut','surface_habitable_logement','annee_construction_dpe']+V].copy(); r['city'],r['var'],r['sc']=city,var,k
        for p,m in (('hw',hw),('su',su)): x=T[night&m]; r[p+'_mean'],r[p+'_h26'],r[p+'_h28']=x.mean(0),(x>26).mean(0),(x>28).mean(0)
        if Q is not None: r['hw_cool_kwh']=Q[hw].sum(0)*ST/3.6e6; r['su_cool_kwh']=Q[su].sum(0)*ST/3.6e6
        R.append(r)
    info.update(out_night_hw=round(ta[night&hw].mean(),1),out_max=round(ta.max(),1),n=len(D),dropped=int((~ok).sum())); return pd.concat(R),info
if __name__=='__main__':
    city,n,seed,vs,od=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4].split(','),sys.argv[5]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); 
    for v in vs: R,i=run(city,n,seed,v,None if v=='base' else ('open','shut')); R.to_parquet(f'{od}/{city}_{v}.parquet'); print(city,v,i,R.groupby('sc')[['hw_mean','hw_h26','hw_h28','su_h26']].mean().round(2).to_dict('index'),flush=True)
