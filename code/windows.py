"""Dwellings whose building has a quiet façade, cross-ventilation with quiet windows, window area on quiet sides, and effect of a noise reduction by building conditions. usage: windows.py outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
O=sys.argv[1]; ad=ademe(); X,Qd,Bd=[],[],[]
def opp(M): return (M[:,0]&M[:,2])|(M[:,1]&M[:,3])
def go(c,mode,cuts):
    D,A,N,W=load(c,mode); g=A>0; tr=pd.to_numeric(ad.logement_traversant.reindex(D.identifiant_dpe),errors='coerce').values==1; cf=ad.indicateur_confort_ete.reindex(D.identifiant_dpe).values; s=A.sum(1); fl=D.surface_habitable_logement.values; q0=quietest(A,N)>=50; bq=np.nanmin(N,1)<50
    for lab,m in (('traversant',tr),('traversant and good',tr&(cf=='bon')),('opposite windows in record',opp(g)),('traversant, 2+ sides in record',tr&(g.sum(1)>1))):
        for d in cuts:
            z=g&(N-d<50); a3=~z[m].any(1); a1=opp(z[m]); two=z[m].sum(1)>1; e=boot(D.bg[m],a1); X.append(dict(city=c,map=mode,group=lab,cut=d,n=int(m.sum()),quiet_opposite=100*a1.mean(),lo=100*np.percentile(e,2.5),hi=100*np.percentile(e,97.5),quiet_window_only=100*(~a1&~a3).mean(),none=100*a3.mean(),two_quiet_sides_any=100*two.mean(),geom_opposite=100*opp(g[m]).mean(),geom_two=100*(g[m].sum(1)>1).mean()))
    for d in cuts:
        z=g&(N-d<50); Q=(A*z).sum(1)/s; R=100*(A*z).sum(1)/fl; Qd.append(dict(city=c,map=mode,cut=d,n=len(D),q0=100*(Q==0).mean(),q0_25=100*((Q>0)&(Q<.25)).mean(),q25_50=100*((Q>=.25)&(Q<.5)).mean(),q50_100=100*((Q>=.5)&(Q<1)).mean(),q100=100*(Q==1).mean(),**{f'R_below{t}':100*(R<t).mean() for t in (1,2,5)},**{f'glass_below{t}':100*(100*s/fl<t).mean() for t in (1,2,5)}))
        q=quietest(A,N)-d>=50
        for lab,m in (('building has quiet side',q0&bq),('building has no quiet side',q0&~bq)):
            e=boot(D.bg[m],~q[m]); Bd.append(dict(city=c,map=mode,cut=d,group=lab,share_of_all=100*m.mean(),n=int(m.sum()),improved=100*(~q[m]).mean(),lo=100*np.percentile(e,2.5),hi=100*np.percentile(e,97.5),improved_pt=100*(~q&m).mean()))
for c in C: go(c,'band',(0,5,10))
go('lyon','cont',(0,1,2,3,5,10)); pd.set_option('display.width',260); pd.set_option('display.max_columns',30)
for T,k,f in ((X,['map','group','cut'],'cross_ventilation'),(Qd,['map','cut'],'quiet_window_area'),(Bd,['map','group','cut'],'building_type_effect')):
    T=pd.DataFrame(T); M=T[T['map']=='band'].groupby(k,sort=False).mean(numeric_only=True).reset_index(); M.insert(0,'city','mean of 6'); T=pd.concat([T,M]).round(1); T.to_csv(f'{O}/{f}.csv',index=False); print(T[(T.city=='mean of 6')|((T['map']=='cont'))|((T.cut==0)&(T.get('group',T.city)!='traversant and good')&(f!='cross_ventilation'))].to_string(index=False))
