#include <stdio.h>
#include "planar15.h"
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
    if(!(z<=.36*.36 && h<=.21*.21 && a>0 && x*v>y*u)){fprintf(stderr,"e=%.14g alpha=%.14g a=%.14g angular=%.14g\n",sqrt(z),sqrt(h),a,x*v-y*u);return NAN;}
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
static inline int counter(State *p,double h,double *err){
    State cm=axpy(p[0],1,p[1]);
    double dx=p[1].x-p[0].x,dy=p[1].y-p[0].y,sep2=dx*dx+dy*dy,beta=atan2(dy,dx);
    for(int j=6;j<15;j++){
       int k=j>=12?10:11;
       double fac=h*(j<9?.5:(j>=12?1.1:1.));
       State q=axpy(p[j],-.5,cm),a=q,b=q,w={0,0,0,0};
       double res=0;
       for(int it=0;it<10;it++){
          if(!isfinite(field(a,sep2,beta,k,&w)))return 100+j;
          b=axpy(q,.5*fac,w);res=dist(a,b);a=b;
          if(res<3e-16)break;
       }
       if(res>1e-13)return 200+j;
       if(res>*err)*err=res;
       p[j]=axpy(p[j],fac,w);
    }
    return 0;
}
// Same drift/kick sequence as the archived dynamics. Apply midpoint intervention
// every four fine steps. No counterterm on bodies 0-5.
int segment(State *p,double dt,int n,int i,int stride,State *out,double *err){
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
         int rc=counter(p,weight*stride*dt,err);if(rc)return rc;
      }
      if((j+1)%(n/1600)==0)memcpy(out+N*(j/(n/1600)),p,N*sizeof(State));
   }
   return 0;
}
