"""Roads selected in Lyon: 10% of the public road length by the loudest-road, roadside-dwelling and equal-allocation rankings. Uses the first part of roads5.py. usage: roads8_map.py outdir"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); s5=open(H+'/roads5.py').read().split('"""',2)[2]; __file__=H+'/roads5.py'
s5=s5.split("nm=list(SEL); print('scenarios'")[0]; s5='\n'.join(l for l in s5.split('\n') if not l.startswith('for j in range(20)')); exec(s5); O=sys.argv[1]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, shapely
from matplotlib.collections import PolyCollection
def polys(g): p=shapely.get_parts(g); p=p[shapely.get_type_id(p)==3]; return [np.asarray(q.exterior.coords) for q in p]
from matplotlib import font_manager as fm
fp=[f for f in fm.findSystemFonts() if 'wqy-zenhei' in f.lower() or 'NotoSansCJK' in f]; 
if fp: fm.fontManager.addfont(fp[0]); plt.rcParams['font.family']=fm.FontProperties(fname=fp[0]).get_name()
GG=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); kk=~shapely.is_missing(GG); kk&=shapely.intersects(GG,shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350)); GG=shapely.force_2d(GG[kk]); assert len(GG)==len(R)
pd.DataFrame({k:SEL[k] for k in ('loudest','along','regain','uniform')}).assign(public=pub,km=Ls).to_csv(O+'/roads_selected_segments.csv',index=False)
cx,cy=np.average(P0.x),np.average(P0.y); half=4500; names=[('loudest','Loudest-road ranking'),('along','Roadside-dwelling ranking'),('uniform','Equal-allocation ranking')]
fig,ax=plt.subplots(1,3,figsize=(15,5.6),dpi=200)
for a,(k,t) in zip(ax,names):
    a.add_collection(PolyCollection(polys(GG[pub&~SEL[k]]),facecolors='#c4c4c4',edgecolors='#c4c4c4',linewidths=0.35)); a.add_collection(PolyCollection(polys(shapely.buffer(GG[SEL[k]],4)),facecolors='#1f6fd0',edgecolors='#1f6fd0',linewidths=0.5,zorder=3))
    a.set_xlim(cx-half,cx+half); a.set_ylim(cy-half,cy+half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); a.set_title(f'{t} ({Ls[SEL[k]].sum():.0f} km)',fontsize=13)
    for s in a.spines.values(): s.set_color('#999999')
a=ax[0]; a.plot([cx-half+400,cx-half+2400],[cy-half+400]*2,color='k',lw=2); a.text(cx-half+1400,cy-half+550,'2 km',ha='center',fontsize=11)
fig.tight_layout(); fig.savefig(O+'/lyon_selected_roads.png'); print('saved',{k:round(Ls[SEL[k]].sum(),1) for k,_ in names},'centre',cx,cy)
