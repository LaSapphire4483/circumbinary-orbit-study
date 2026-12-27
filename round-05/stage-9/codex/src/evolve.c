// Fixed DOP853. Only the test particles feel the specified canonical perturbation.
#define ARMS 8
#include "map.c"
#define TWOPI 6.2831853071795864769
static inline double ramp(double u){return u>=1. ? 1. : .5*(1.-cos(.5*TWOPI*u));}
static inline int active10(int j){return j==1||j==3||j==4||j==6;}
static inline int active11(int j){return j==2||j==3||j==5||j==6;}
static inline double factor(int j,double u){return (j>=4&&j<=6)?ramp(u):1.;}
// u in segments from intervention, omegaH is the magnitude of a negative sham frequency shift times H
static int rhs9(const State *q,State *k,double u,double omegaH,int *bad){
  const double mass[3]={.5,.5,.03};
  for(int j=0;j<N;j++){
    k[j]=(State){q[j].u,q[j].v,0.,0.};
    if(j>=3&&bad[j-3]){k[j]=(State){0};continue;}
    for(int l=0;l<3;l++)if(j!=l){
      double dx=q[l].x-q[j].x,dy=q[l].y-q[j].y;
      double inv=1./sqrt(dx*dx+dy*dy),f=mu*mass[l]*inv*inv*inv;
      k[j].u+=dx*f;k[j].v+=dy*f;
    }
  }
  State cm=axpy(q[0],1.,q[1]);double x=q[1].x-q[0].x,y=q[1].y-q[0].y;
  double beta=atan2(y,x),sep=x*x+y*y;
  for(int j=1;j<8;j++)if(!bad[j]){
    State s=axpy(q[j+3],-.5,cm),corr;
    double mult=factor(j,u);
    for(int m=10;m<=11;m++){
      if(m==10?(!active10(j)&&j!=7):!active11(j))continue;
      if(!isfinite(field(s,sep,beta+(j==7?.5*omegaH*u:0.),m,20,&corr))){
        bad[j]=1;k[j+3]=(State){0};break;
      }
      k[j+3]=axpy(k[j+3],m==10?mult:.5*mult,corr);
    }
  }
  return 0;
}
int solve(State *q,int n,double h,const double a[12][12],const double b[12],const double c[12],
          State *out,int *bad,int *when,int seg,double omegaH,int sub){
  State f[12][N],tmp[N];
  for(int i=0;i<n;i++){
    for(int j=0;j<=12;j++){
      const double *w=j==12?b:a[j];
      for(int t=0;t<N;t++){
        State s={0};
        for(int l=0;l<j;l++)s=axpy(s,w[l],f[l][t]);
        tmp[t]=axpy(q[t],h,s);
      }
      if(j<12)rhs9(tmp,f[j],seg+(i+c[j])/n,omegaH,bad);
    }
    for(int j=0;j<8;j++)if(bad[j]&&!when[j])when[j]=i+1;
    memcpy(q,tmp,sizeof(tmp));
    if((i+1)%(n/sub)==0)memcpy(out+N*((i+1)/(n/sub)-1),tmp,sizeof(tmp));
  }
  return 0;
}
// M is the state saved for each segment and branch. Each pair tracks a maximum,
// count above 1, prefix, suffix, longest run, simultaneous nominal occupancy,
// highest bare index, and cumulative sum. Full removal excludes the pair.
#define M 24
void metrics(const State *out,int sub,int seg,int *bad,int *when,int n,double (*res)[M]){
  const double centers[3]={pow(5.,2./3.),pow(5.5,2./3.),pow(6.,2./3.)};
  double prev[8]={0};
  for(int i=0;i<=sub;i++){
    const State *p=out+N*i;
    double dx=p[1].x-p[0].x,dy=p[1].y-p[0].y,d=sqrt(dx*dx+dy*dy);
    State sum=axpy(p[0],1.,p[1]);
    double beta=atan2(dy,dx);
    for(int j=0;j<8;j++)if(!bad[j]){
      double *z=res[j]; State v=axpy(p[j+3],-.5,sum);
      double r=hypot(v.x,v.y),a=1./(2./r-(v.u*v.u+v.v*v.v)/mu);
      double b=(v.x*v.u+v.y*v.v)/sqrt(mu*a),t=1.-r/a,e2=b*b+t*t,e=sqrt(e2),h2=.25*d*d/(a*a);
      if(!(a>0&&a<5&&e<=.44&&h2<=.21*.21&&v.x*v.v>v.y*v.u)){
          bad[j]=2;when[j]=i*(n/sub);continue;
      }
      double psi=11.*(atan2(b,t)-b)+2.*(atan2(v.y,v.x)-atan2(sqrt(1.-e2)*b,t-e2)-beta);
      if(i){
        double jump=remainder(psi-prev[j],TWOPI);
        z[0]+=jump;z[1]=fmax(z[1],fabs(jump));z[2]=fmin(z[2],z[0]);z[3]=fmax(z[3],z[0]);
      }
      prev[j]=psi;
      z[4]=fmax(z[4],e);z[5]+=i?a:0;
      if(i==0)continue;
      double frac=factor(j,seg+(double)i/sub);
      double w[3]={active10(j)?1.-frac:1.,active11(j)?1.-.5*frac:1.,1.};
      double width[3],bare[3],x,y;
      for(int l=0;l<3;l++){
        bare[l]=a*sqrt(16./3.*fabs(envelope(e2,h2,&x,&y,l+10,20)));
        width[l]=sqrt(w[l])*bare[l];
      }
      for(int k=0;k<2;k++){
        int l=2*k;double *m=z+6+k*8,sep=d*fabs(centers[l]-centers[1]);
        double ratio=(width[l]+width[1])/sep;
        m[6]=fmax(m[6],(bare[l]+bare[1])/sep);
        if(!w[l]||!w[1]){m[3]=0;continue;}
        m[0]=fmax(m[0],ratio);m[7]+=ratio;z[22+k]++;
        if(ratio>1){
            m[1]++;if(m[2]==i-1)m[2]++;m[3]++;m[4]=fmax(m[4],m[3]);
        }else m[3]=0;
        if(fabs(a-d*centers[l])<width[l]&&fabs(a-d*centers[1])<width[1])m[5]++;
      }
    }
  }
}
