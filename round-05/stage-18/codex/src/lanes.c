/* Same operation order within each of four independent binary64 trajectories.
   The scalar implementation remains compiled separately for controls. */
#include "stage.c"
#include <immintrin.h>
typedef double V4 __attribute__((vector_size(32)));
typedef struct {V4 x,y,u,v;} Four;
static inline V4 vv(double a){return (V4){a,a,a,a};}
static inline V4 root(V4 a){return _mm256_sqrt_pd(a);}
static inline V4 bearing(V4 y,V4 x){
    V4 p;
    for(int k=0;k<4;k++)p[k]=atan2(y[k],x[k]);
    return p;
}
static inline Four plus(Four a,double h,Four b){
    return (Four){a.x+h*b.x,a.y+h*b.y,a.u+h*b.u,a.v+h*b.v};
}
/* Reorder independent polynomials, keeping every Horner chain in its original order. */
static inline V4 amp(V4 x,V4 h,V4 *dx,V4 *dh,int k){
    const double (*tab)[17]=tbl[k-10];
    V4 p[10],q[10];
    for(int j=0;j<10;j++){p[j]=vv(tab[j][16]);q[j]=vv(0);}
    for(int m=15;m>=0;m--){
        #pragma GCC unroll 10
        for(int j=0;j<10;j++){q[j]=q[j]*x+p[j];p[j]=p[j]*x+tab[j][m];}
    }
    V4 s=vv(0),sx=vv(0),sh=vv(0);
    for(int j=9;j>=0;j--){
        sh=sh*h+s;sx=sx*h+q[j];s=s*h+p[j];
    }
    V4 f=(k==11?root(x):vv(1.))*x*x*x*x;
    *dx=f*h*(sx+(.5*(double)k-1.)*s/x);*dh=f*(s+h*sh);
    return f*h*s;
}
static Four corr(Four p,double sep2,double beta,int k){
    V4 x=p.x,y=p.y,u=p.u,v=p.v;
    V4 r=root(x*x+y*y),a=1./(2./r-(u*u+v*v)/mu),L=root(mu*a);
    V4 t=1.-r/a,b=(x*u+y*v)/L,z=t*t+b*b,h=sep2*.25/(a*a);
    V4 s=root(1.-z),P=t-z,Q=s*b,den=z*(1.-t)*(1.-t);
    V4 ft=(-P*b*t/s-Q*(1.-2.*t))/den, fb=(P*(s-b*b/s)+2.*b*Q)/den;
    V4 angle=(double)k*(bearing(b,t)-b)+2.*(bearing(y,x)-bearing(Q,P)-beta);
    V4 Bz,Bh,B=amp(z,h,&Bz,&Bh,k),c,ss;
    for(int i=0;i<4;i++){
        c[i]=mu/a[i]*cos(angle[i]);ss[i]=-mu/a[i]*sin(angle[i])*B[i];
    }
    V4 Kt=2.*t*c*Bz+ss*(-(double)k*b/z-2.*ft),Kb=2.*b*c*Bz+ss*((double)k*(t/z-1.)-2.*fb);
    V4 Ka=-(B+2.*h*Bh)*c+Kt*(1.-t)-.5*Kb*b;
    V4 rgrad=2.*a*Ka/(r*r*r)-Kt/(a*r),vgrad=2.*a*Ka/mu,mix=Kb/L,rot=2.*ss/(r*r);
    Four res={vgrad*u+mix*x,vgrad*v+mix*y,-rgrad*x-mix*u+rot*y,-rgrad*y-mix*v-rot*x};
    for(int i=0;i<4;i++)if(z[i]<1.e-14)res.x[i]=res.y[i]=res.u[i]=res.v[i]=0.;
    return res;
}
static inline Four bary(Four p,const State *b){
    return (Four){p.x+(-.5)*(b[0].x+1.*b[1].x),p.y+(-.5)*(b[0].y+1.*b[1].y),
            p.u+(-.5)*(b[0].u+1.*b[1].u),p.v+(-.5)*(b[0].v+1.*b[1].v)};
}
static inline void guard4(Four s,double sep2,V4 *peak,int *bad,int *steps,int i,int j){
    V4 r=root(s.x*s.x+s.y*s.y),a=1./(2./r-(s.u*s.u+s.v*s.v)/mu);
    V4 t=1.-r/a,k=(s.x*s.u+s.y*s.v)/root(mu*a);
    V4 e2=t*t+k*k,h=.25*sep2/(a*a),am=s.x*s.v-s.y*s.u;
    *peak=_mm256_max_pd(*peak,e2);
    for(int h0=0;h0<4;h0++){
        int reason=(!(a[h0]>0 && a[h0]<5)) + 2*(!(e2[h0]<=.44*.44)) + 4*(!(h[h0]<=.21*.21)) + 8*(!(am[h0]>0));
        if(reason&&!bad[h0]){bad[h0]=reason*100+j;steps[h0]=i;}
    }
}
static inline Four advance(Four p,const State *b,int mask,V4 *pk,int *bad,int *steps,int i,int j){
    Four r=bary(p,b),z={p.u,p.v,vv(0),vv(0)};
    double dx=b[1].x-b[0].x,dy=b[1].y-b[0].y,sep2=dx*dx+dy*dy;
    guard4(r,sep2,pk,bad,steps,i,j);
    for(int l=0;l<3;l++){
        V4 x=b[l].x-p.x,y=b[l].y-p.y;
        V4 inv=1./root(x*x+y*y),g=mu*(l==2?.03:.5)*inv*inv*inv;
        z.u+=x*g;z.v+=y*g;
    }
    double beta=atan2(dy,dx);
    if(mask&1)z=plus(z,1.,corr(r,sep2,beta,10));
    if(mask&2)z=plus(z,1.,corr(r,sep2,beta,11));
    return z;
}
static inline void add4(V4 *v,V4 d,V4 *err){
    V4 y=d-*err,t=*v+y;
    *err=(t-*v)-y;*v=t;
}
static inline void save4(Four q,State *out){
    for(int j=0;j<4;j++)out[j]=(State){q.x[j],q.y[j],q.u[j],q.v[j]};
}
int segment16(const Cell *cells,int n,int mask,int cadence,const double *a,const double *w,const double *c,State *state,
            State *snap,double *peaks,int *bad,int *steps){
    if(n<=0||cadence<=0||n%cadence||mask<2||mask>3)return -1;
    Four q,err={0},k[12];V4 pk=vv(0);
    for(int h=0;h<4;h++){q.x[h]=state[h].x;q.y[h]=state[h].y;q.u[h]=state[h].u;q.v[h]=state[h].v;steps[h]=n;bad[h]=0;}
    double dt=ep_H.hi/n;
    int stride=n/cadence;
    for(int i=0;i<n;i++){
        for(int j=0;j<12;j++){
            State b[3];bg(cells,i,c[j],n,b);
            Four r={0};
            for(int l=0;l<j;l++)r=plus(r,a[j*12+l],k[l]);
            k[j]=advance(plus(q,dt,r),b,mask,&pk,bad,steps,i,j+1);
        }
        Four r={0};
        for(int l=0;l<12;l++)r=plus(r,w[l],k[l]);
        add4(&q.x,dt*r.x,&err.x);add4(&q.y,dt*r.y,&err.y);
        add4(&q.u,dt*r.u,&err.u);add4(&q.v,dt*r.v,&err.v);
        if((i+1)%stride==0)save4(q,snap+4*((i+1)/stride-1));
    }
    State b[3];bg(cells,n-1,1.,n,b);double dx=b[1].x-b[0].x,dy=b[1].y-b[0].y;
    guard4(bary(q,b),dx*dx+dy*dy,&pk,bad,steps,n,13);
    save4(q,state);for(int h=0;h<4;h++)peaks[h]=pk[h];return 0;
}
