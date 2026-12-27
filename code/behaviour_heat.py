"""Share of window opening determined by both outdoor temperature and noise, and the effect by hour (dwellings without a window on a quiet side, 16 heatwave nights, mean of the cities).
Outdoor temperature: Campagna et al. (Building and Environment, 2026), Table 6 "night", logit P = -2.05+0.15T-0.001T^2 (76 French dwellings, continuous measurements in summer 2023). T is the outdoor temperature at bedtime (23:00).
Noise: the curve S(L) of behaviour_measured.py. Combination (assumption): logit P(L,T) = logit P_France(T) + logit S(L) - logit S(45 dB). 45 dB is used as the reference because 57% of the measured French dwellings were described as quiet at night; 50 dB is also calculated.
P differs between nights, but the effect of the previous night on the heat stored in the building is not included. Opening VAR: f0.05 = fitted to the bedroom measurements (CNL1), f0.2, f1 = 25% of the window area. usage: behaviour_heat.py outdir"""
import sys,os,io,contextlib; H=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; S_=open(H+'/behaviour_measured.py').read().split("MOD=dict(")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(S_)
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; lg=lambda p:np.log(p/(1-p)); ex=lambda x:1/(1+np.exp(-x)); FR=lambda T:-2.05+.15*T-.001*T*T
rows=[]; hrs=[]; bt={}; ach=[]
for v in ('f0.05','f0.2','f1'):
    for c in C:
        D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0); z=np.load(f'data/night/{c}_{v}.npz',allow_pickle=True); L=z['L']; qm=z['qmin']; k=np.digitize(qm,BN[c])-1; sf=np.bincount(k,minlength=len(pp))/len(k); w=(pp/np.where(sf>0,sf,1))[k]; a=qm>=50; W=w[a]; LL=L[a]; ok=LL<900; NT=z['N'][:,:,a]; HT=z['H'][:,:,a]; av=lambda x:np.average(x,weights=W,axis=-1)
        cn=NT[1][None]-NT[2:]; full=NT[1]-NT[0]; T23=z['out23']; dk=lambda g:np.concatenate([g[...,:4]-g[...,1:]],-1)
        def cool(P): g=np.concatenate([np.where(ok[None],P,0.),np.zeros((16,len(LL),1))],-1); g=g[...,:4]-g[...,1:]; return (g.transpose(2,0,1)*cn).sum(0).mean(0),g.sum(-1).mean(0)
        def pr(kind,d,t,ref=45.):
            Ld=np.where(ok,LL-d,0.); 
            if kind=='step': return np.repeat((Ld<50)[None]*1.,16,0)
            if kind=='sweden': return np.repeat(f(Ld,t)[None],16,0)
            return ex(FR(T23)[:,None,None]+lg(f(Ld,t))[None]-lg(f(np.array([ref]),t))[0])
        for kind,ref in (('step',0),('sweden',0),('both',45.),('both',50.)):
            x0,o0=cool(pr(kind,0,t3,ref)); x5,o5=cool(pr(kind,5,t3,ref)); x9,_=cool(pr(kind,60,t3,ref)); rows.append(dict(var=v,city=c,model=kind+(str(int(ref)) if ref else ''),full=av(full.mean(0)),shut=av(NT[1].mean(0)),open_now=100*av(o0),open_5=100*av(o5),lost=av(x9-x0),gain5=av(x5-x0),regain=100*av(x5-x0)/av(x9-x0)))
            if v=='f0.05' and ref==45. or v=='f0.2' and ref==45.:
                b=pd.factorize(z['bg'][a])[0]; nb=b.max()+1; r=[]
                for j,t in enumerate(T3[:150]):
                    i=np.random.default_rng(j).integers(0,nb,nb); m=np.bincount(i,minlength=nb)[b]*W; y0,p0=cool(pr(kind,0,t,ref)); y5,p5=cool(pr(kind,5,t,ref)); y9,_=cool(pr(kind,60,t,ref)); r.append([np.average(y5-y0,weights=m),np.average(y9-y0,weights=m),100*np.average(p0,weights=m)])
                bt[v,c]=np.array(r)
        g0=np.where(ok,LL,0.); step5=np.where(ok,LL-5<50,False); n5=step5.sum(1); K5=np.where(n5==0,1,n5+1); T5=np.take_along_axis(HT,K5[None,None],0)[0]
        for j,h in enumerate((23,0,1,2,3,4,5,6)): hrs.append(dict(var=v,city=c,h=h,out=z['outh'][j],room_shut=av(HT[1,j]),room_open=av(HT[0,j]),slab_shut=av(z['S'][1,j][a]),slab_open=av(z['S'][0,j][a]),room_n5=av(T5[j])))
        ach.append(dict(var=v,city=c,ach_window_open=av(z['A'][0][a]),median=np.median(z['A'][0][a]),out23=T23.mean(),out_night=z['outn'].mean(),P23=100*ex(FR(T23)).mean()))
R=pd.DataFrame(rows); M=R.groupby(['var','model'],sort=False).mean(numeric_only=True); M['regain']=100*M.gain5/M.lost; pd.set_option('display.width',220); print(M.round(2).to_string())
for v in ('f0.05','f0.2'): q=np.percentile(np.mean([bt[v,c] for c in C],0),[2.5,97.5],0); print(v,'both45 95%: gain5',q[:,0].round(2),'lost',q[:,1].round(2),'open now',q[:,2].round(0)); M.loc[(v,'both45'),['gain5_lo','gain5_hi','lost_lo','lost_hi']]=[*q[:,0],*q[:,1]]
M.reset_index().round(3).to_csv(O+'/behaviour_heat.csv',index=False); U=pd.DataFrame(hrs); m=U.groupby(['var','h'],sort=False).mean(numeric_only=True); m['effect_open']=m.room_shut-m.room_open; m['gap_shut']=m.room_shut-m.out; m['effect_5dB']=m.room_shut-m.room_n5; print(m.round(2).to_string()); m.reset_index().round(3).to_csv(O+'/hourly_effect.csv',index=False)
Q=pd.DataFrame(ach); print(Q.groupby('var',sort=False).mean(numeric_only=True).round(2)); print(Q[Q['var']=='f0.05'].round(1).to_string()); Q.round(2).to_csv(O+'/window_ach.csv',index=False)
G=[]
import glob
for p in [p for p in glob.glob('data/hour/*_hour.csv') if p.split('/')[-1].split('_')[0] in C]: G.append(pd.read_csv(p))
if G: G=pd.concat(G); G['h']=G.h; g=G[G.h.isin([23,0,1,2,3,4,5,6])].pivot_table(index=['var','city'],columns='sc',values=['room','slab'],aggfunc='mean').groupby('var').mean(); g['effect']=g[('room','shut')]-g[('room','open')]; print(g.round(2)); d=G[G.sc=='shut'].groupby(['var','h'])[['room','slab','out']].mean().loc['ref']; print(d.round(1).T.to_string()); G.to_csv(O+'/hourly_mass_sun.csv',index=False)
