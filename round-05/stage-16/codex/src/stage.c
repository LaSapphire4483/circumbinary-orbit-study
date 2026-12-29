/* DOP853 on the prescribed binary64 time-dependent background. */
#include "ephem.h"
#include <string.h>
#include <float.h>
#define ARMS 1
typedef double Real;
// Once the Stage 14 ramp is complete, all selected fractions are exactly one.
#define TRACKS 1
#include "map.c"
static inline int safe(State p,const State *b,double *peak){
    State s=axpy(p,-.5,axpy(b[0],1.,b[1]));
    Real x=b[1].x-b[0].x,y=b[1].y-b[0].y;
    Real r=sqrt(s.x*s.x+s.y*s.y),a=1./(2./r-(s.u*s.u+s.v*s.v)/mu);
    Real t=1.-r/a,k=(s.x*s.u+s.y*s.v)/sqrt(mu*a);
    Real e2=t*t+k*k,h=.25*(x*x+y*y)/(a*a);
    if(!(a>0 && a<5 && e2<=.44*.44 && h<=.21*.21 && s.x*s.v>s.y*s.u))return 0;
    if(e2>*peak)*peak=(double)e2;
    return 1;
}
static inline int force(State p,State *out,const State *b, Real f, double *peak, int mask){
    State z={p.u,p.v,0.,0.};
    if(!safe(p,b,peak))return 0;
    for(int l=0;l<3;l++){
        Real x=b[l].x-p.x,y=b[l].y-p.y;
        Real inv=1./sqrt(x*x+y*y),g=mu*(l==2?.03:.5)*inv*inv*inv;
        z.u+=x*g;z.v+=y*g;
    }
    if(f!=0. && mask){
        State w,r=axpy(p,-.5,axpy(b[0],1.,b[1]));
        Real x=b[1].x-b[0].x,y=b[1].y-b[0].y;
        // Both Hamiltonian corrections use exactly the same unmodified stage state.
        if(mask&1){
            if(!isfinite(field(r,x*x+y*y,atan2(y,x),10,20,&w)))return 0;
            z=axpy(z,f,w);
        }
        if(mask&2){
            if(!isfinite(field(r,x*x+y*y,atan2(y,x),11,20,&w)))return 0;
            z=axpy(z,f,w);
        }
    }
    *out=z;return 1;
}
static inline void bump(Real *v,Real delta,Real *err){
    Real y=delta-*err,t=*v+y;
    *err=(t-*v)-y;*v=t;
}
static inline void bg(const Cell *g,int i,double c,int n,State *b){
    double a[12];ep_double(g,i,c,n,a);
    for(int l=0;l<3;l++)b[l]=(State){a[4*l],a[4*l+1],a[4*l+2],a[4*l+3]};
}
int segment15(const Cell *cells, int n, int mask,int cadence,const double *a,const double *w,const double *c,State *q,
              State *snap,double *peaks,int *bad,int *steps){
    State k[TRACKS][12],err[TRACKS]={{0}};
    Real dt=(Real)ep_H.hi/n;
    if(mask<0||mask>3||cadence<1)return -1;
    if(n%cadence)return -1;
    for(int i=0;i<n;i++){
        for(int j=0;j<12;j++){
            State b[3];bg(cells,i,c[j],n,b);
            for(int h=0;h<TRACKS;h++)if(!bad[h]){
                State r={0};
                for(int l=0;l<j;l++)r=axpy(r,a[j*12+l],k[h][l]);
                State s=axpy(q[h],dt,r);
                if(!force(s,&k[h][j],b,1.,&peaks[h],mask))bad[h]=j+1;
            }
        }
        for(int h=0;h<TRACKS;h++)if(!bad[h]){
            State r={0};
            for(int l=0;l<12;l++)r=axpy(r,w[l],k[h][l]);
            {
                bump(&q[h].x,dt*r.x,&err[h].x);bump(&q[h].y,dt*r.y,&err[h].y);
                bump(&q[h].u,dt*r.u,&err[h].u);bump(&q[h].v,dt*r.v,&err[h].v);
            }
            steps[h]=i+1;
            if((i+1)%(n/cadence)==0)snap[((i+1)/(n/cadence)-1)*TRACKS+h]=q[h];
        }
    }
    State b[3];bg(cells,n-1,1.,n,b);
    for(int h=0;h<TRACKS;h++)if(!bad[h]&&!safe(q[h],b,&peaks[h]))bad[h]=13;
    return 0;
}
int bytes12(void){return sizeof(State);}
void probe12(const Cell *g,int i,double c,int n,double *out){
    State b[3];bg(g,i,c,n,b);
    for(int h=0;h<3;h++){out[4*h]=b[h].x;out[4*h+1]=b[h].y;out[4*h+2]=b[h].u;out[4*h+3]=b[h].v;}
}

// For local unit checks only.
int stage14_rhs(const State *p,const State *b,double frac,int mask,State *y){
    double peak=0;
    return force(*p,y,b,frac,&peak,mask);
}

// Observations at interior times. Python fills the official next boundary.
void interior15(const Cell *g,int cadence,double *out) {
    for(int j=1;j<cadence;++j)ep_double(g,j,0.,cadence,out+12*(j-1));
}
// Apply velocity corrections on the saved canonical trajectory, never update the state here.
int velocity15(const State *q,const State *bg3,int mask,int count,State *out){
    for(int i=0;i<count;i++){
        State b;double peak=0;
        if(!force(q[i],&b,bg3+3*i,1.,&peak,mask))return 1+i;
        out[i]=(State){q[i].x,q[i].y,b.x,b.y};
    }
    return 0;
}
