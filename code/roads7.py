"""Road rankings in Lyon that count all sides with windows (uses the first part of roads5.py).
allwin = weights from the share of window area by orientation of each dwelling, all window sides at 50-55 dB counted (window records needed).
allwin_eq = equal weights for the sides with windows. regain = only the side of the quietest window. uniform = no window records, equal division among the façades.
usage: roads7.py outdir"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); s5=open(H+'/roads5.py').read().split('"""',2)[2]; __file__=H+'/roads5.py'
s5=s5.split("M=['step_hw_dh28'")[0]; s5='\n'.join(l for l in s5.split('\n') if not l.startswith('for j in range(20)'))
add='''
NOWL=np.where(g,np.nan_to_num(N,nan=999),999.); ash=np.where(g,np.nan_to_num(A),0.); ash=ash/np.maximum(ash.sum(1,keepdims=True),1e-9); geq=g/np.maximum(g.sum(1,keepdims=True),1); mk=g&~np.isnan(fi)&(NOWL>=50)&(NOWL<55)
ndA=np.bincount(fi[mk].astype(int),(wt[:,None]*ash)[mk],minlength=nf); ndE=np.bincount(fi[mk].astype(int),(wt[:,None]*geq)[mk],minlength=nf)
SEL['allwin']=lt(restore_nd(ndA)); SEL['allwinEq']=lt(restore_nd(ndE)); C0=has_opp&opp(NOWL); CR={}
print('dwellings counted (weighted share %): regain',100*wt[(q0>=50)&(q0<55)].sum()/wt.sum(),'allwin',100*ndA.sum()/wt.sum(),'any window 50-55',100*wt[mk.any(1)].sum()/wt.sum(),'of which quietest <50',100*wt[mk.any(1)&(q0<50)].sum()/wt.sum())
'''
s5=s5.replace("nm=list(SEL); print('scenarios'",add+"nm=list(SEL); print('scenarios'").replace("RG[k_]=(q0>=50)&(NN.min(1)<50)","RG[k_]=(q0>=50)&(NN.min(1)<50); CR[k_]=(has_opp&opp(NN)).astype(float)-C0")
exec(s5); O=sys.argv[1]
M=['step_hw_dh28','beh_hw_dh28','noisy_open']; bb=pd.factorize(X0.bg)[0]; nb=bb.max()+1; NB=1000
XS={k_:{m_:np.bincount(bb,w*(B0[m_]-BB[k_][m_]),nb) for m_ in M} for k_ in nm}; XA={k_:{'noisy_open_all_records':np.bincount(bc,wt*QB[k_]),'regain_all_records':np.bincount(bc,wt*RG[k_]),'cross_all_records':np.bincount(bc,wt*CR[k_])} for k_ in nm}
r=[]; pc=lambda v:np.percentile(v,[2.5,97.5])
for X_,ms,nn in ((XS,M,nb),(XA,['regain_all_records','cross_all_records','noisy_open_all_records'],len(bu))):
    ix=[np.random.default_rng(j).integers(0,nn,nn) for j in range(NB)]
    for m_ in ms:
        fu=X_['all'][m_]; sh={k_:100*X_[k_][m_].sum()/fu.sum() for k_ in nm}; bs={k_:np.array([100*X_[k_][m_][i].sum()/fu[i].sum() for i in ix]) for k_ in sh}
        for k_ in sh:
            d=dict(metric=m_,rank=k_,share=sh[k_]); d['lo'],d['hi']=pc(bs[k_])
            for ref in ('along','regain','uniform','allwin'): d['minus_'+ref]=sh[k_]-sh[ref]; d[ref+'_lo'],d[ref+'_hi']=pc(bs[k_]-bs[ref])
            r.append(d)
T=pd.DataFrame(r).round(1); T.to_csv(O+'/roads_D_all_windows.csv',index=False); pd.set_option('display.width',250); print(T.to_string(index=False))
ov=lambda a,b:100*Ls[SEL[a]&SEL[b]].sum()/Ls[SEL[a]].sum(); print('overlap of selected length %',{f'{a}/{b}':round(ov(a,b),1) for a,b in (('allwin','regain'),('allwin','uniform'),('uniform','regain'),('allwinEq','allwin'),('allwin','along'),('uniform','along'),('regain','along'),('beh','regain'),('beh','along'))})
