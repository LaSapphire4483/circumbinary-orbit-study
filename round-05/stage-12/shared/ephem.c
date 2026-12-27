/* Power-series solution of the full three-mass problem, no planet. Build with IEEE operations, no fast math. */
#include "ephem.h"
#include <string.h>
#include <assert.h>
static inline dd num(double x){return (dd){x,0.};}
static inline dd norm(double h,double t){double s=h+t;return (dd){s,t-(s-h)};}
static inline dd add(dd a,dd b){
    double s=a.hi+b.hi,d=s-a.hi,e=(a.hi-(s-d))+(b.hi-d);
    return norm(s,e+(a.lo+b.lo));
}
static inline dd sub(dd a,dd b){return add(a,(dd){-b.hi,-b.lo});}
static inline dd times(dd a,dd b){
    double s=a.hi*b.hi;
    return norm(s,fma(a.hi,b.hi,-s)+(a.hi*b.lo+a.lo*b.hi));
}
static inline dd scale(dd a,double b){
    double s=a.hi*b;
    return norm(s,fma(a.hi,b,-s)+a.lo*b);
}
static inline dd divide(dd a,dd b){
    double q=a.hi/b.hi;dd r=sub(a,scale(b,q));
    return norm(q,(r.hi+r.lo)/b.hi);
}
static inline dd invsqrt3(dd a){
    double x=1./sqrt(a.hi);
    dd y=norm(x,.5*x*sub(num(1.),scale(scale(a,x),x)).hi);
    return times(times(y,y),y);
}
static dd h,ih,fac[ORDER+1],mass[3];
void ep_build(void){
    h=divide(ep_H,num(CELLS));ih=divide(num(1.),h);
    for(int n=2;n<=ORDER;n++)fac[n]=divide(times(ep_mu,times(h,h)),num(n*(n-1)));
    mass[0]=mass[1]=num(.5);mass[2]=ep_m;
}
void ep_contract(Anchor *p){
    for(int l=0;l<4;l++){
        dd mid=scale(add(p->q[l],p->q[l+4]),.5);
        dd half=times(scale(sub(p->q[l+4],p->q[l]),.5),l<2?ep_kx:ep_kv);
        p->q[l]=sub(mid,half);p->q[l+4]=add(mid,half);
    }
}
typedef struct {dd x[ORDER],y[ORDER],r[ORDER],g[ORDER],inv;} Pair;
static inline void advance(Anchor *p,Cell *c){
    Pair v[3];
    for(int a=0;a<6;a++){
        int j=4*(a/2)+(a%2); c->x[0][a]=p->q[j];c->x[1][a]=times(h,p->q[j+2]);
    }
    for(int n=0;n<ORDER-1;n++){
        dd acc[6]={{0}};
        int pair=0;
        for(int a=0;a<2;a++)for(int b=a+1;b<3;b++){
            Pair *z=v+pair++;
            z->x[n]=sub(c->x[n][2*b],c->x[n][2*a]);z->y[n]=sub(c->x[n][2*b+1],c->x[n][2*a+1]);
            dd s=num(0);
            for(int j=0;j<(n+1)/2;j++)
                s=add(s,add(times(z->x[j],z->x[n-j]),times(z->y[j],z->y[n-j])));
            s=scale(s,2.);
            if(n%2==0)s=add(s,add(times(z->x[n/2],z->x[n/2]),times(z->y[n/2],z->y[n/2])));
            z->r[n]=s;
            /* r = |d|^2, g = r^(-3/2), r g' = -(3/2) r' g */
            if(!n){z->inv=divide(num(1.),s);z->g[0]=invsqrt3(s);}
            else{
                dd t=num(0);
                for(int j=1;j<=n;j++)t=add(t,scale(times(z->r[j],z->g[n-j]),n+.5*j));
                z->g[n]=divide(times(z->inv,t),num(-n));
            }
            dd x=num(0),y=num(0);
            for(int j=0;j<=n;j++){
                x=add(x,times(z->g[j],z->x[n-j]));y=add(y,times(z->g[j],z->y[n-j]));
            }
            acc[2*a]=add(acc[2*a],times(mass[b],x));acc[2*a+1]=add(acc[2*a+1],times(mass[b],y));
            acc[2*b]=sub(acc[2*b],times(mass[a],x));acc[2*b+1]=sub(acc[2*b+1],times(mass[a],y));
        }
        for(int a=0;a<6;a++)c->x[n+2][a]=times(acc[a],fac[n+2]);
    }
    for(int a=0;a<6;a++){
        dd x=c->x[ORDER][a],d=num(0);
        for(int j=ORDER-1;j>=0;j--){d=add(d,x);x=add(x,c->x[j][a]);}
        int l=4*(a/2)+a%2;
        p->q[l]=x;p->q[l+2]=times(ih,d);
    }
}
void ep_next(const Anchor *in,Leg *leg,Cell *grid,Anchor *end){
    Anchor p=*in;leg->edge=p;ep_contract(&p);
    for(int j=0;j<CELLS;j++){
        if(j%(CELLS/BLOCKS)==0)leg->block[j/(CELLS/BLOCKS)]=p;
        advance(&p,&grid[j]);
    }
    ep_contract(&p);*end=p;
}
void ep_expand(const Leg *in,Cell *grid,Anchor *end){
    Anchor p=in->edge;ep_contract(&p);
    for(int j=0;j<CELLS;j++){
        if(j%(CELLS/BLOCKS)==0){
            const Anchor *b=in->block+j/(CELLS/BLOCKS);
            assert(!memcmp(&p,b,sizeof p));
            p=*b;
        }
        advance(&p,&grid[j]);
    }
    ep_contract(&p);*end=p;
}
