"""Supplementary Fig. S2: result of block_data.py drawn on two copies of the same 3D model: left = direct solar radiation on a clear summer day, right = nighttime noise. The first part is also used by fig1_block_en.py.
usage: figS2_sun_noise_en.py block_corr.pkl out.png [camera azimuth, degrees clockwise from north] [elevation]"""
import sys,pickle,numpy as np,shapely,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm,ListedColormap,Normalize,LinearSegmentedColormap; from matplotlib import font_manager as fm
from scipy.spatial import cKDTree
D=pickle.load(open(sys.argv[1],'rb')); OUT=sys.argv[2]; CA=float(sys.argv[3]) if len(sys.argv)>3 else 215.; EL=float(sys.argv[4]) if len(sys.argv)>4 else 42.
W=D['W']; G=[shapely.from_wkb(g) for g in D['G']]; H=D['H']; cx,cy,half=D['c']; S=6.   # 1 m = S px
a=np.radians(CA); e=np.radians(EL); r_=np.array([-np.cos(a),np.sin(a),0.]); f=-np.array([np.sin(a)*np.cos(e),np.cos(a)*np.cos(e),np.sin(e)]); up=np.cross(r_,f); up=up if up[2]>0 else -up
def proj(P): P=np.asarray(P,float)-[cx,cy,0]; return P@r_*S,P@up*S,P@f*S
sunmap=LinearSegmentedColormap.from_list('s',['#4a4e69','#9a6f6b','#e08e45','#ffc93c','#fff3b0']); sn=Normalize(0,3.2)
nb=[30,40,45,50,55,60,65]; ncm=ListedColormap(['#1b4f8a','#4f8fc4','#a9cde6','#f6c39b','#e07b4f','#a8261d']); nn=BoundaryNorm(nb,6)
T=[];C1=[];C2=[];ID=[]
def add(tri,c1,c2,i): T.append(tri);C1.append(c1);C2.append(c2);ID.append(i)
g0=half+12; q=[[cx-g0,cy-g0,0],[cx+g0,cy-g0,0],[cx+g0,cy+g0,0],[cx-g0,cy+g0,0]]; gc=(.93,.93,.92); add([q[0],q[1],q[2]],gc,gc,0); add([q[0],q[2],q[3]],gc,gc,0)
roof=(.985,.985,.98); grey=(.80,.80,.80); side={}
for k,(g,h) in enumerate(zip(G,H)):
    s=shapely.simplify(g,.5); 
    for p in shapely.get_parts(s):
        if p.geom_type!='Polygon' or p.is_empty: continue
        for t in shapely.get_parts(shapely.constrained_delaunay_triangles(p)): c=np.asarray(t.exterior.coords)[:3]; add(np.c_[c,np.full(3,h)],roof,roof,1+k)
        p=shapely.geometry.polygon.orient(p,1.)
        for ring in [p.exterior,*p.interiors]:   # walls that were not calculated (adjoining walls, edges shorter than 2 m) are gray
            c=np.asarray(ring.coords)
            for u,v in zip(c[:-1],c[1:]): z=h-.02; add([[*u,0],[*v,0],[*v,z]],grey,grey,1+k); add([[*u,0],[*v,z],[*u,z]],grey,grey,1+k)
bid=np.unique(W.b.values,return_inverse=True)[1]; EPS=.12
for b,x,y,nx,ny,w,z0,z1,su,l in zip(bid,W.x,W.y,W.nx,W.ny,W.w,W.z0,W.z1,W.sun,W.ln):
    if nx*np.sin(a)+ny*np.cos(a)<=0: continue
    t=np.array([-ny,nx])*w/2; c=np.array([x,y])+EPS*np.array([nx,ny]); u,v=c-t,c+t; c1=sunmap(sn(su))[:3]; c2=grey if np.isnan(l) else ncm(nn(l))[:3]
    P=[[*u,z0],[*v,z0],[*v,z1],[*u,z1]]; add([P[0],P[1],P[2]],c1,c2,-1); add([P[0],P[2],P[3]],c1,c2,-1)
T=np.array(T,float); u,v,d=proj(T.reshape(-1,3)); u-=u.min()-8; v=v.max()-v+8; WD,HT=int(u.max())+10,int(v.max())+10; u,v,d=(q.reshape(-1,3) for q in (u,v,d))
Zb=np.full((HT,WD),1e9,'f4'); K=np.full((HT,WD),-1,int)
for i in range(len(T)):
    (x0,x1,x2),(y0,y1,y2)=u[i],v[i]; ar=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
    if abs(ar)<1e-6: continue
    X0,X1,Y0,Y1=int(min(u[i])),int(max(u[i]))+2,int(min(v[i])),int(max(v[i]))+2; xx,yy=np.meshgrid(np.arange(X0,min(X1,WD))+.5,np.arange(Y0,min(Y1,HT))+.5)
    b1=((xx-x0)*(y2-y0)-(x2-x0)*(yy-y0))/ar; b2=((x1-x0)*(yy-y0)-(xx-x0)*(y1-y0))/ar; ok=(b1>=0)&(b2>=0)&(b1+b2<=1); dz=d[i,0]+b1*(d[i,1]-d[i,0])+b2*(d[i,2]-d[i,0]); s=(slice(Y0,Y0+xx.shape[0]),slice(X0,X0+xx.shape[1])); ok&=dz<Zb[s]; Zb[s]=np.where(ok,dz,Zb[s]); K[s]=np.where(ok,i,K[s])
C1,C2=np.array(C1),np.array(C2); bg=K<0
lap=np.zeros((HT,WD)); lap[1:-1,1:-1]=np.maximum(abs(Zb[1:-1,2:]+Zb[1:-1,:-2]-2*Zb[1:-1,1:-1]),abs(Zb[2:,1:-1]+Zb[:-2,1:-1]-2*Zb[1:-1,1:-1])); edge=(lap>1.2)&~bg
def img(C):
    I=np.where(bg[...,None],1.,C[K.clip(0)]); I[edge]=I[edge]*.45; h,w=HT//2*2,WD//2*2; return I[:h,:w].reshape(h//2,2,w//2,2,3).mean((1,3))
import os; FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'; plt.rcParams['font.family']=FONT; plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': FONT, 'mathtext.it': FONT + ':italic', 'mathtext.bf': FONT + ':bold'})
rat=(HT/WD); fig,ax=plt.subplots(1,2,figsize=(7.2,3.6*rat+.62),dpi=400,gridspec_kw=dict(wspace=.02,left=.005,right=.995,top=1-.24/(3.6*rat+.62),bottom=.42/(3.6*rat+.62)))
for x,C,l,t in zip(ax,(C1,C2),'ab',('Direct solar radiation on a clear summer day','Nighttime road noise')): x.imshow(img(C)); x.set_axis_off(); x.annotate(l,(0,1),xycoords='axes fraction',xytext=(0,3),textcoords='offset points',fontsize=10,fontweight='bold',va='bottom'); x.annotate(t,(0,1),xycoords='axes fraction',xytext=(13,3),textcoords='offset points',fontsize=8.5,va='bottom')
def bar(x,cm,n,lab,**k):
    p=x.get_position(); cax=fig.add_axes([p.x0+p.width*.17,.30/fig.get_figheight(),p.width*.66,.075/fig.get_figheight()]); cb=fig.colorbar(plt.cm.ScalarMappable(n,cm),cax=cax,orientation='horizontal',**k); cb.outline.set_linewidth(.4); cb.ax.tick_params(labelsize=7,length=2,width=.5,pad=1.5); cb.set_label(lab,fontsize=7,labelpad=1.5); return cb
bar(ax[0],sunmap,sn,'Direct solar radiation on walls (kWh m$^{-2}$ day$^{-1}$)',ticks=[0,1,2,3]); cb=bar(ax[1],ncm,nn,'$\\mathit{L}_{\\mathrm{night}}$ (dB, 22:00–06:00)'); cb.set_ticks([40,45,50,55,60])
# north arrow and scale (left panel)
o=np.array([cx,cy,0.])
def px(P): uu,vv,_=proj(np.atleast_2d(P)); return (uu-U0)/2,(V1-vv)/2
uu,vv,_=proj(T.reshape(-1,3)); U0=uu.min()-8; V1=vv.max()+8
for x in ax[:1]:
    A=np.array([cx+g0*np.sign(np.sin(a))*.0,cy,0.]); hh,ww=HT/2,WD/2; n=np.array([0,1,0])@r_*S/2,-(np.array([0,1,0])@up)*S/2; L=22; x.annotate('',xy=(ww*.075+n[0]*L,hh*.10+n[1]*L),xytext=(ww*.075,hh*.10),arrowprops=dict(arrowstyle='-|>',lw=.8,color='#333',mutation_scale=7)); x.text(ww*.075+n[0]*L*1.35,hh*.10+n[1]*L*1.35,'N',fontsize=7,ha='center',va='center',color='#333')
fig.savefig(OUT); print('saved',WD,HT,fig.get_size_inches(),'min pt 7')
