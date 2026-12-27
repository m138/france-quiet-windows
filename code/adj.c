/* The same propagation as rays.c (height of 4 m only). If w is given, the receptor weights G are propagated back to the sources and added to B; otherwise the receptor energy E is returned.
   gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC adj.c -o adj.so -lm */
#include <math.h>
#include <stdint.h>
static inline double dif(double d,double cap){ double o; if(d>=1) o=20+10*log10(d); else if(d>=0) o=5+17*asinh(pow(d,.414)); else return 0; return o<cap?o:cap; }
void adj(const uint8_t*dsm,int nx,int ny,double x0,double ytop,int nr,const double*rx,const double*ry,double H,const double*sx,const double*sy,const double*sw,int nc,double hs,
         const int*cell0,const int*cellidx,int gx,int gy,double gx0,double gy0,double gs,double R,double cap,double*E,const double*G,double*B){
 /* sw is the source strength for nc scenarios [s*nc+k], E is [i*nc+k] */
 #pragma omp parallel for schedule(dynamic,64)
 for(int i=0;i<nr;i++){ if(G&&G[i]<=0) continue;
  int ci=(int)((rx[i]-gx0)/gs), cj=(int)((ry[i]-gy0)/gs), k=(int)ceil(R/gs);
  for(int a=ci-k;a<=ci+k;a++) for(int b=cj-k;b<=cj+k;b++){
   if(a<0||b<0||a>=gx||b>=gy) continue; int c=b*gx+a;
   for(int q=cell0[c];q<cell0[c+1];q++){ int s=cellidx[q]; double dx=rx[i]-sx[s],dy=ry[i]-sy[s],d=sqrt(dx*dx+dy*dy); if(d>R) continue; if(d<1) d=1;
    float mx=-1,d3=sqrtf(d*d+(H-hs)*(H-hs)); double ux=dx/d,uy=dy/d;
    for(double t=2;t<d-1.4;t+=2){ int px=(int)(sx[s]+ux*t-x0), py=(int)(ytop-sy[s]-uy*t); if(px<0||py<0||px>=nx||py>=ny) continue; uint8_t v=dsm[(int64_t)py*nx+px]; if(v<3) continue;
     float h=v*.5f-hs,A=sqrtf(t*t+h*h),r=(float)(d-t),f=(float)(t/d),g=(float)(H-hs),de=A+sqrtf(r*r+(h-g)*(h-g))-d3; de=h>g*f?de:-1.f; mx=de>mx?de:mx; }
    double e=1/(d3*d3); if(mx>=0) e*=pow(10,-dif(mx,cap)/10);
    if(G){ double z=e*sw[(int64_t)s*nc]*G[i];
     #pragma omp atomic
     B[s]+=z; }
    else for(int j=0;j<nc;j++) E[(int64_t)i*nc+j]+=sw[(int64_t)s*nc+j]*e; }}
 }}
