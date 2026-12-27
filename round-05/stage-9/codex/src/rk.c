// DOP853 main 12-stage formula at fixed steps. All tracers share the same driver.
#define ARMS 5
#include "map.c"
static int rhs(const State *q,State *k,int control){
  for(int j=0;j<N;j++)k[j]=(State){q[j].u,q[j].v,0.,0.};
  const double mass[3]={.5,.5,.03};
  for(int j=0;j<N;j++) for(int l=0;l<3;l++)if(j!=l){
      double dx=q[l].x-q[j].x,dy=q[l].y-q[j].y;
      double inv=1./sqrt(dx*dx+dy*dy),f=mu*mass[l]*inv*inv*inv;
      k[j].u+=dx*f;k[j].v+=dy*f;
  }
  if(control)return 0;
  State cm=axpy(q[0],1.,q[1]);double x=q[1].x-q[0].x,y=q[1].y-q[0].y;
  const int term[]={0,11,11,10,12};
  for(int j=1;j<5;j++){
    State s=axpy(q[j+3],-.5,cm),corr;
    if(!isfinite(field(s,x*x+y*y,atan2(y,x),term[j],20,&corr)))return j;
    k[j+3]=axpy(k[j+3],j==2?.5:1.,corr);
  }
  return 0;
}
int stepper(State *q,int n,double h,const double a[12][12],const double b[12],State *out,int control){
  State f[12][N],tmp[N];
  for(int i=0;i<n;i++){
    for(int j=0;j<=12;j++){
      const double *w=j==12?b:a[j];
      for(int t=0;t<N;t++){
        State s={0};
        for(int l=0;l<j;l++)s=axpy(s,w[l],f[l][t]);
        tmp[t]=axpy(q[t],h,s);
      }
      if(j<12&&rhs(tmp,f[j],control))return i+1;
    }
    memcpy(q,tmp,sizeof(tmp));memcpy(out+N*i,tmp,sizeof(tmp));
  }
  return 0;
}
