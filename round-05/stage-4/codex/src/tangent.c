// Post hoc derivative of the discrete reference map, with the same base integrator.
// Slots 4 and 5 represent different reset cadences, not particles.
#include "planar.c"
static inline void tidal(State *p,int j,double weight){
 double x=p[3].x-(j<0?0:p[j].x), y=p[3].y-(j<0?0:p[j].y);
 double g=weight*invcube(x,y);
 for(int i=4;i<6;i++){
   double dot=3*(p[i].x*x+p[i].y*y)/(x*x+y*y);
   p[i].u+=g*(dot*x-p[i].x);
   p[i].v+=g*(dot*y-p[i].y);
 }
}
int tblock(State *p,double dt,int n,int kep){
 const double a=.78451361047755726382,b=.23557321335935813368,c=-1.17767998417887100695;
 const double w[7]={a,b,c,1.-2.*(a+b+c),c,b,a};
 for(int k=0;k<n;k++){
  drift(p,dt*.5*w[0]);
  for(int j=0;j<7;j++){
   double h=dt*w[j];
   if(kep)tidal(p,-1,mu*h);
   else for(int l=0;l<3;l++)tidal(p,l,mu*h*(l==2?.03:.5));
   State t[2]={p[4],p[5]};
   p[4]=p[5]=p[3];
   grav(p,h,kep);
   p[4]=t[0];p[5]=t[1];
   drift(p,dt*.5*(w[j]+(j==6?0:w[j+1])));
  }
  if((k+1)%20==0){
    double x=p[3].x-.5*(p[0].x+p[1].x),y=p[3].y-.5*(p[0].y+p[1].y);
    if(!isfinite(x+y+p[3].u+p[3].v)||x*x+y*y>4.)return 1;
    for(int j=0;j<(kep?1:2);j++){
      x=p[3].x-p[j].x;y=p[3].y-p[j].y;
      if(x*x+y*y<.0009)return 2;
    }
  }
 }
 return 0;
}
