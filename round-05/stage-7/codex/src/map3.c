// Independent planar gravitational drift-kick-drift integration, AU/yr/solar mass.
// 0,1 binary, 2 exterior, 3 reference, 4,5 free, 6..9 renormalized tracers.
#include <math.h>
#include <string.h>
#define N 15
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

#include "table.h"
// Positive coefficient of -Phi/(mu/a). x=e^2, h=(separation/(2a))^2.
double envelope(double x,double h,double *dx,double *dh){
    double s=0,sx=0,sh=0;
    for(int j=9;j>=0;j--){
        double p=tab[j][16],q=0;
        for(int m=15;m>=0;m--){q=q*x+p;p=p*x+tab[j][m];}
        sh=sh*h+s; sx=sx*h+q; s=s*h+p;
    }
    double f=sqrt(x)*x*x*x*x;
    *dx=f*h*(sx+4.5*s/x); *dh=f*(s+h*sh);
    return f*h*s;
}
// Cartesian Hamiltonian field including dH/dp. State relative to the stellar barycenter.
double field(State p,double sep2,double beta,int k,State *w){
    double x=p.x,y=p.y,u=p.u,v=p.v;
    double r=sqrt(x*x+y*y),a=1./(2./r-(u*u+v*v)/mu),L=sqrt(mu*a);
    double t=1-r/a,b=(x*u+y*v)/L,z=t*t+b*b,h=sep2*.25/(a*a);
    if(!(z<=.45*.45 && h<=.21*.21 && a>0 && x*v>y*u))return NAN;
    if(z<1e-14){*w=(State){0,0,0,0};return 0;}
    double s=sqrt(1-z),P=t-z,Q=s*b,den=z*(1-t)*(1-t);
    double ft=(-P*b*t/s-Q*(1-2*t))/den, fb=(P*(s-b*b/s)+2*b*Q)/den;
    double angle=k*(atan2(b,t)-b)+2*(atan2(y,x)-atan2(Q,P)-beta);
    double Bz,Bh,B=envelope(z,h,&Bz,&Bh),c=mu/a*cos(angle),ss=-mu/a*sin(angle)*B;
    double Kt=2*t*c*Bz+ss*(-k*b/z-2*ft),Kb=2*b*c*Bz+ss*(k*(t/z-1)-2*fb);
    double Ka=-(B+2*h*Bh)*c+Kt*(1-t)-.5*Kb*b;
    double rgrad=2*a*Ka/(r*r*r)-Kt/(a*r), vgrad=2*a*Ka/mu, mix=Kb/L, rot=2*ss/(r*r);
    *w=(State){vgrad*u+mix*x,vgrad*v+mix*y,-rgrad*x-mix*u+rot*y,-rgrad*y-mix*v-rot*x};
    return c*B;
}
static inline State axpy(State x,double h,State y){
   return (State){x.x+h*y.x,x.y+h*y.y,x.u+h*y.u,x.v+h*y.v};
}
static inline double dist(State a,State b){
   return fabs(a.x-b.x)+fabs(a.y-b.y)+.03*(fabs(a.u-b.u)+fabs(a.v-b.v));
}
static inline int counter(State *p,double h,double *err,int *bad){
    State cm=axpy(p[0],1,p[1]);
    double dx=p[1].x-p[0].x,dy=p[1].y-p[0].y,sep2=dx*dx+dy*dy,beta=atan2(dy,dx);
    for(int j=6;j<N;j++){
       if(bad[j])continue;
       int k=j>=12?10:11;
       double fac=h*(j<9?.5:(j>=12?1.1:1.));
       State q=axpy(p[j],-.5,cm),a=q,b=q,w={0,0,0,0};
       double res=0;
       for(int it=0;it<10;it++){
          if(!isfinite(field(a,sep2,beta,k,&w))){bad[j]=1;break;}
          b=axpy(q,.5*fac,w);res=dist(a,b);a=b;
          if(res<3e-16)break;
       }
       if(bad[j])continue; if(res>1e-13){bad[j]=2;continue;}
       if(res>*err)*err=res;
       p[j]=axpy(p[j],fac,w);
    }
    return 0;
}
// Same drift/kick sequence as the archived dynamics. Apply midpoint intervention
// every four fine steps. No counterterm on massive bodies or direct tracers.
int segment(State *p,double dt,int n,int i,int stride,State *out,double *err,int *bad){
   const double a=.78451361047755726382,b=.23557321335935813368,c=-1.17767998417887100695;
   const double w[7]={a,b,c,1.-2.*(a+b+c),c,b,a};
   for(int j=0;j<n;j++){
      drift(p,dt*.5*w[0]);
      for(int l=0;l<7;l++){
          grav(p,dt*w[l],0);
          drift(p,dt*.5*(w[l]+(l==6?0:w[l+1])));
      }
      if((j+1)%stride==stride/2){
         double u=(i-1230+(j+1.)/n)*.5;
         double weight=u>=1?1.:u*u*(3-2*u);
         int rc=counter(p,weight*stride*dt,err,bad);if(rc)return rc;
      }
      if((j+1)%(n/1600)==0)memcpy(out+N*(j/(n/1600)),p,N*sizeof(State));
   }
   return 0;
}
