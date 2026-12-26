// Independent planar gravitational drift-kick-drift integration, AU/yr/solar mass.
// 0,1 binary, 2 exterior, 3 reference, 4,5 free, 6..9 renormalized tracers.
#include <math.h>
#include <string.h>
#define N 10
typedef struct{double x,y,u,v;} State;
static const double mu=39.478417604357434475;
static inline double invcube(double x,double y){
 double s=x*x+y*y;
 return 1./(s*sqrt(s));
}
static inline void drift(State *p,double dt){
 for(int i=0;i<N;i++){p[i].x+=dt*p[i].u;p[i].y+=dt*p[i].v;}
}
static inline void pair(State *p,int i,int j,double h,double a,double b){
 double x=p[j].x-p[i].x,y=p[j].y-p[i].y,k=mu*h*invcube(x,y);
 p[i].u+=b*k*x;p[i].v+=b*k*y;
 p[j].u-=a*k*x;p[j].v-=a*k*y;
}
static inline void grav(State *p,double h,int kep){
 if(kep){
  for(int i=3;i<N;i++){
   double x=p[i].x,y=p[i].y,g=mu*h*invcube(x,y);
   p[i].u-=g*x;p[i].v-=g*y;
  }
  return;
 }
 pair(p,0,1,h,.5,.5);pair(p,0,2,h,.5,.03);pair(p,1,2,h,.5,.03);
 for(int j=0;j<3;j++){
  double w=mu*h*(j==2?.03:.5);
  for(int i=3;i<N;i++){
   double x=p[j].x-p[i].x,y=p[j].y-p[i].y,g=w*invcube(x,y);
   p[i].u+=g*x;p[i].v+=g*y;
  }
 }
}
int block(State *p,double dt,int n,int ns,int kep,State *out){
 const double a=.78451361047755726382,b=.23557321335935813368,c=-1.17767998417887100695;
 const double w[7]={a,b,c,1.-2.*(a+b+c),c,b,a};
 int step=n/ns;
 for(int k=0;k<n;k++){
  drift(p,dt*.5*w[0]);
  for(int j=0;j<7;j++){
   grav(p,dt*w[j],kep);
   drift(p,dt*.5*(w[j]+(j==6?0:w[j+1])));
  }
  if((k+1)%step==0){
   memcpy(out+6*(k/step),p,6*sizeof(State));
   for(int i=3;i<N;i++){
    double x=p[i].x-.5*(p[0].x+p[1].x),y=p[i].y-.5*(p[0].y+p[1].y);
    if(!isfinite(x+y+p[i].u+p[i].v)||x*x+y*y>4.)return i+100;
    for(int j=0;j<(kep?1:2);j++){
     x=p[i].x-p[j].x;y=p[i].y-p[j].y;
     if(x*x+y*y<.0009)return i+200;
    }
   }
  }
 }
 return 0;
}
