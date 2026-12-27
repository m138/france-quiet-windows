"""Fall in room temperature with a 5 dB reduction when the assumptions of the behavior model are changed (dwellings without a window on a quiet side, 16 heatwave nights, opening of the main calculation). The same calculation as behaviour_heat.py.
sweden: noise curve only. ref40, ref45, ref50: noise level at which the outdoor temperature curve applies. half_noise: half the effect of noise (logit). heat_override: the effect of noise approaches 0 as the outdoor temperature at 23:00 rises from 20 to 30 °C.
freq75: people who open windows do so on 75% of nights. no_c: curve without people who keep windows closed regardless of noise. usage: behaviour_sens.py outdir"""
import sys,os,io,contextlib; H=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; S_=open(H+'/behaviour_measured.py').read().split("MOD=dict(")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(S_)
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; lg=lambda p:np.log(p/(1-p)); ex=lambda x:1/(1+np.exp(-x)); FR=lambda T:-2.05+.15*T-.001*T*T; rows=[]
def PR(kind,Ld,T23):
    sw=f(Ld,t3)[None]; T=T23[:,None,None]; one=np.ones((16,1,1))
    if kind=='sweden': return sw*one
    if kind=='no_c': return f(Ld,t2)[None]*one
    if kind=='freq75': return .75*sw*one
    if kind.startswith('ref'): return ex(FR(T)+lg(sw)-lg(f(np.array([float(kind[3:])]),t3))[0])
    k=.5 if kind=='half_noise' else np.clip(1-(T-20)/10,0,1); return ex(FR(T)+k*(lg(sw)-lg(f(np.array([45.]),t3))[0]))
for c in C:
    D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0); z=np.load(f'data/night/{c}_f0.05.npz',allow_pickle=True); k=np.digitize(z['qmin'],BN[c])-1; sf=np.bincount(k,minlength=len(pp))/len(k); w=(pp/np.where(sf>0,sf,1))[k]; a=z['qmin']>=50; W=w[a]; LL=z['L'][a]; ok=LL<900; NT=z['N'][:,:,a]; cn=NT[1][None]-NT[2:]; T23=z['out23']; av=lambda x:np.average(x,weights=W)
    def cool(P): g=np.concatenate([np.where(ok[None],P,0.),np.zeros((16,len(LL),1))],-1); g=g[...,:4]-g[...,1:]; return (g.transpose(2,0,1)*cn).sum(0).mean(0),np.where(ok[None],P,0.)[...,0].mean(0)
    for kind in ('sweden','ref40','ref45','ref50','half_noise','heat_override','freq75','no_c'):
        x0,o0=cool(PR(kind,np.where(ok,LL,0.),T23)); x5,o5=cool(PR(kind,np.where(ok,LL-5,0.),T23)); x9,_=cool(PR(kind,np.where(ok,LL-60,0.),T23)); rows.append(dict(city=c,model=kind,open_now=100*av(o0),open_5=100*av(o5),lost=av(x9-x0),gain5=av(x5-x0)))
R=pd.DataFrame(rows); M=R.groupby('model',sort=False).mean(numeric_only=True); M['regain']=100*M.gain5/M.lost; M['gain5_city_min']=R.groupby('model',sort=False).gain5.min(); M['gain5_city_max']=R.groupby('model',sort=False).gain5.max(); M.reset_index().round(3).to_csv(O+'/behaviour_sensitivity.csv',index=False); print(M.round(3).to_string())
