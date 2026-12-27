"""Comparison of the five assumptions on daytime window opening (dwellings without a window on a quiet side, 16 heatwave nights, mean of six cities). shut = mean room temperature with loud windows closed at night, open_ = with all windows open, lost = lost cooling, step5 = fall with a 5 dB reduction, regain = fraction recovered.
usage: day_summary.py outdir"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *; O=sys.argv[1]; o=[]
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}
P={}
for c in C:
    D,A,N,_=load(c,'cont' if c=='lyon' else 'band'); q=quietest(A,N); P[c]=np.histogram(q,BN[c])[0]/len(q)
for lab,f in [('main','data/night/{}_f0.05.npz')]+[(d,'data/daytime/{}_f0.05_'+d+'.npz') for d in ('cool','camp','away','closed','noise')]:
    if not all(os.path.exists(f.format(c)) for c in C): print('missing',lab); continue
    for c in C:
        z=np.load(f.format(c),allow_pickle=True); pp=P[c]; k=np.digitize(z['qmin'],BN[c])-1; s=np.bincount(k,minlength=len(pp))/len(k); a=z['qmin']>=50; w=(pp/np.where(s>0,s,1))[k][a]; L=z['L'][a]; T=z['N'].mean(1)[:,a]; H=z['H'][:,:,a]
        n5=((L-5<50)&(L<900)).sum(1); i=np.arange(len(L)); g=T[1]-np.where(n5>0,T[1+n5,i],T[1]); av=lambda x:np.average(x,weights=w)
        o.append(dict(case=lab,city=c,n=int(a.sum()),shut=av(T[1]),shut23=av(H[1][0]),open_=av(T[0]),lost=av(T[1]-T[0]),step5=av(g)))
T=pd.DataFrame(o); T.round(3).to_csv(O+'/daytime_by_city.csv',index=False); m=T.groupby('case',sort=False).mean(numeric_only=True).drop(columns='n'); m['regain']=100*m.step5/m.lost; m.round(3).to_csv(O+'/daytime_summary.csv'); print(m.round(2).to_string())
