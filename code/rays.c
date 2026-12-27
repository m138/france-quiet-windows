/* Road traffic noise at each receptor and height. Follows the line of sight from point source to receptor in steps of 2 m and subtracts the diffraction at the single most effective building edge (equation of ASJ RTN-Model 2018).
   gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC rays.c -o rays.so -lm */
#include <math.h>
#include <stdint.h>
#define NHMAX 16
static inline double dif(double d,double cap){ double o; if(d>=1) o=20+10*log10(d); else if(d>=0) o=5+17*asinh(pow(d,.414)); else return 0; return o<cap?o:cap; }
void rays(const uint8_t*dsm,int nx,int ny,double x0,double ytop,
          int nr,const double*rx,const double*ry,int nh,const double*H,
          const double*sx,const double*sy,const double*sw,double hs,
          const int*cell0,const int*cellidx,int gx,int gy,double gx0,double gy0,double gs,double R,double cap,double*E){
 #pragma omp parallel for schedule(dynamic,64)
 for(int i=0;i<nr;i++){
  int ci=(int)((rx[i]-gx0)/gs), cj=(int)((ry[i]-gy0)/gs), k=(int)ceil(R/gs);
  for(int a=ci-k;a<=ci+k;a++) for(int b=cj-k;b<=cj+k;b++){
   if(a<0||b<0||a>=gx||b>=gy) continue; int c=b*gx+a;
   for(int q=cell0[c];q<cell0[c+1];q++){ int s=cellidx[q]; double dx=rx[i]-sx[s],dy=ry[i]-sy[s],d=sqrt(dx*dx+dy*dy); if(d>R) continue; if(d<1) d=1;
    float mx[NHMAX],d3[NHMAX]; for(int j=0;j<nh;j++){mx[j]=-1; d3[j]=sqrtf(d*d+(H[j]-hs)*(H[j]-hs));}
    double ux=dx/d,uy=dy/d;
    for(double t=2;t<d-1.4;t+=2){ int px=(int)(sx[s]+ux*t-x0), py=(int)(ytop-sy[s]-uy*t); if(px<0||py<0||px>=nx||py>=ny) continue; uint8_t v=dsm[(int64_t)py*nx+px]; if(v<3) continue;
     float h=v*.5f-hs, A=sqrtf(t*t+h*h), r=(float)(d-t), f=(float)(t/d);
     for(int j=0;j<nh;j++){ float g=(float)(H[j]-hs); float de=A+sqrtf(r*r+(h-g)*(h-g))-d3[j]; de = h>g*f ? de : -1.f; mx[j]= de>mx[j]?de:mx[j]; } }
    for(int j=0;j<nh;j++){ double e=sw[s]/(d3[j]*d3[j]); E[(int64_t)i*nh+j]+= mx[j]<0?e:e*pow(10,-dif(mx[j],cap)/10); }
   }}
 }}
