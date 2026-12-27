"""95% confidence intervals of the simple mean of the cities (300 resamplings of buildings within each city). usage: ci.py outdir"""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from base import *
ad=ademe(); S={}; P={}
def add(k,c,bg,num,den=None): S.setdefault(k,[]).append(boot(bg,num,den,300,C.index(c)+1)); P.setdefault(k,[]).append(np.sum(num)/(len(num) if den is None else np.sum(den)))
opp=lambda M:(M[:,0]&M[:,2])|(M[:,1]&M[:,3])
for c in C:
    D,A,N,W=load(c); g=A>0; q=quietest(A,N); a=q>=50; b=np.nanmin(N,1)<50; x=ad.reindex(D.identifiant_dpe); cf=x.indicateur_confort_ete.values; tr=pd.to_numeric(x.logement_traversant,errors='coerce').values==1; one=g.sum(1)==1
    add('no quiet window',c,D.bg,a); add('no quiet window 55',c,D.bg,q>=55); add('cut10',c,D.bg,q>=60); add('good',c,D.bg[cf=='bon'],a[cf=='bon']); add('traversant none',c,D.bg[tr],a[tr])
    for d in (0,5,10): z=g&(N-d<50); add(f'traversant, opposite quiet, cut{d}',c,D.bg[tr],opp(z[tr])); o=opp(g); add(f'opposite windows, both quiet, cut{d}',c,D.bg[o],opp(z[o]))
    z=g&(N<50); add('traversant, quiet window but no opposite pair',c,D.bg[tr],(z.any(1)&~opp(z))[tr]); add('traversant, 2 quiet sides',c,D.bg[tr],(z.sum(1)>1)[tr]); add('traversant, no opposite windows in record',c,D.bg[tr],~opp(g)[tr])
    add('building has quiet side',c,D.bg,a&b); add('building has none',c,D.bg,a&~b); add('one side',c,D.bg[one],a[one]); add('2+ sides',c,D.bg[~one],a[~one]); Q=(A*z).sum(1)/A.sum(1); add('quiet share 0-50%',c,D.bg,(Q>0)&(Q<.5)); add('quiet share <50%',c,D.bg,Q<.5); add('all quiet',c,D.bg,Q==1); add('relative cut5',c,D.bg,a&(q<55),a.astype(float))
    add('regain cut5 | bldg quiet',c,D.bg,a&b&(q<55),(a&b)*1.); add('regain cut5 | bldg none',c,D.bg,a&~b&(q<55),(a&~b)*1.)
T=pd.DataFrame([dict(item=k,mean=100*np.mean(P[k]),lo=100*np.percentile(np.mean(S[k],0),2.5),hi=100*np.percentile(np.mean(S[k],0),97.5),min=100*min(P[k]),max=100*max(P[k])) for k in S]).round(1); T.to_csv(sys.argv[1]+'/ci.csv',index=False); print(T.to_string(index=False))
