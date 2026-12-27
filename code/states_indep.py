"""Change of window state when the noise tolerance threshold θ is the same before and after treatment (main calculation, as in states.py) and when it is independent.
Independent: for each type of dwelling u, P(i->j)=P0_u(i) Pd_u(j)/(1-c) (dwellings where windows are closed regardless of noise, share c, stay the same).
usage (SURVEY=160 for the curve of the other survey): states_indep.py out.csv"""
import sys,os,io,contextlib; H=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; S_=open(H+'/behaviour_measured.py').read().split("MOD=dict(")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(S_)
TH=np.arange(15.,100.,.25)
def dens(t): F=f(TH,t); p=-np.diff(np.r_[1-t[0],F]); p[-1]+=F[-1]; return p
def state(Ls,d,thq=50.):
    L=np.where(Ls<900,Ls-d,999.); op=L[:,None,:]<TH[None,:,None]; any_=op.any(2); noisy=(op&(L[:,None,:]>=thq)).any(2); return np.where(~any_,2,np.where(noisy,1,0))
rows=[]; p=dens(t3); c0=t3[0]; print('c',round(c0,3),'sum p',round(p.sum(),3))
for c in ['lille','strasbourg','rennes','lyon','toulouse','marseille']:
    D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); Ls=np.sort(np.where(A>0,N,999.),1)
    if c=='lyon': Ls=np.round(Ls*2)/2
    U,inv,cnt=np.unique(Ls,axis=0,return_inverse=True,return_counts=True); w=cnt/cnt.sum(); S0=state(U,0); S5=state(U,5)
    P0=np.stack([(S0==i)@p for i in range(3)],1); P5=np.stack([(S5==i)@p for i in range(3)],1)
    com=np.array([[(w@((S0==i)&(S5==j)))@p for j in range(3)] for i in range(3)]); ind=np.array([[w@(P0[:,i]*P5[:,j]) for j in range(3)] for i in range(3)])/p.sum()
    for nm,M in (('common',com),('independent',ind)): rows.append(dict(city=c,theta=nm,BtoA=100*M[1,0],CtoA=100*M[2,0],AtoB=100*M[0,1],AtoC=100*M[0,2],A0=100*M[0].sum(),A5=100*M[:,0].sum(),B0=100*M[1].sum(),B5=100*M[:,1].sum()))
R=pd.DataFrame(rows); m=R.groupby('theta').mean(numeric_only=True).reset_index(); m.insert(0,'city','mean of 6'); R=pd.concat([R,m]); R['inflow']=R.BtoA+R.CtoA; R['share_from_B']=100*R.BtoA/R.inflow; R['B_to_A_of_B0']=100*R.BtoA/R.B0
R.round(2).to_csv(O,index=False); pd.set_option('display.width',250); print(R[R.city=='mean of 6'].round(2).to_string(index=False))
