// Stage 19. Time and prescribed ephemeris are constants for every tangent.
// Rows 0..3 are the physical state, then five contiguous physical columns.
// The first four columns differentiate with respect to normalized initial data.
#include <cmath>
#include <cstring>
#include <algorithm>
#define _Static_assert static_assert
#include "ephem.h"
#include "table.h"
using Vec=double __attribute__((vector_size(32)));
struct D {
    double v; Vec d;
    D(double a=0):v(a),d{0,0,0,0}{}
    D(double a,Vec b):v(a),d(b){}
};
inline D operator+(D a,D b){return D(a.v+b.v,a.d+b.d);}
inline D operator-(D a,D b){return D(a.v-b.v,a.d-b.d);}
inline D operator-(D a){return D(-a.v,-a.d);}
inline D operator*(D a,D b){return D(a.v*b.v,a.v*b.d+b.v*a.d);}
inline D operator/(D a,D b){double q=a.v/b.v;return D(q,(a.d-q*b.d)/b.v);}
inline D root(D a){double r=sqrt(a.v);return D(r,a.d*(.5/r));}
inline D arg(D y,D x){return D(atan2(y.v,x.v),(x.v*y.d-y.v*x.d)/(x.v*x.v+y.v*y.v));}
inline D cosd(D a){return D(cos(a.v),-sin(a.v)*a.d);}
inline D sind(D a){return D(sin(a.v), cos(a.v)*a.d);}
static constexpr double mu=39.478417604357434475;
static inline D amp(D x,D h,int k,D &zx,D &hh){
    // Evaluate the polynomial and its first two derivatives analytically.
    // Keep the Horner order of Stage 18 for all primal terms.
    double p[10],q[10]={},r[10]={};
    auto table=tbl[k-10];
    for(int i=0;i<10;i++)p[i]=table[i][16];
    for(int j=15;j>=0;--j){
        #pragma GCC unroll 10
        for(int i=0;i<10;i++){
            r[i]=r[i]*x.v+2*q[i];q[i]=q[i]*x.v+p[i];p[i]=p[i]*x.v+table[i][j];
        }
    }
    double s=0,sx=0,sh=0,sxx=0,sxh=0,shh=0;
    for(int i=9;i>=0;i--){
        sxx=sxx*h.v+r[i];sxh=sxh*h.v+sx;shh=shh*h.v+2*sh;
        sh=sh*h.v+s;sx=sx*h.v+q[i];s=s*h.v+p[i];
    }
    D a(s,sx*x.d+sh*h.d),b(sx,sxx*x.d+sxh*h.d),c(sh,sxh*x.d+shh*h.d);
    D f=(k==11?root(x):D(1.))*x*x*x*x;
    zx=f*h*(b+(.5*k-1.)*a/x);hh=f*(a+h*c);
    return f*h*a;
}
static inline void corr(D* z,double kappa,D x,D y,D u,D v,D rr,D a,D L,D t,D b,D e2,D h,double beta,int k){
    if(kappa==0 || e2.v<1.e-14)return;
    D s=root(1.-e2),P=t-e2,Q=s*b,den=e2*(1.-t)*(1.-t);
    D ft=(-P*b*t/s-Q*(1.-2.*t))/den,fb=(P*(s-b*b/s)+2.*b*Q)/den;
    D angle=(double)k*(arg(b,t)-b)+2.*(arg(y,x)-arg(Q,P)-beta);
    D Bz,Bh,B=amp(e2,h,k,Bz,Bh),c=mu/a*cosd(angle),ss=-mu/a*sind(angle)*B;
    D Kt=2.*t*c*Bz+ss*(-(double)k*b/e2-2.*ft),Kb=2.*b*c*Bz+ss*((double)k*(t/e2-1.)-2.*fb);
    D Ka=-(B+2.*h*Bh)*c+Kt*(1.-t)-.5*Kb*b;
    D gr=2.*a*Ka/(rr*rr*rr)-Kt/(a*rr),gv=2.*a*Ka/mu,mix=Kb/L,rot=2.*ss/(rr*rr);
    z[0]=z[0]+kappa*(gv*u+mix*x);z[1]=z[1]+kappa*(gv*v+mix*y);
    z[2]=z[2]+kappa*(-gr*x-mix*u+rot*y);z[3]=z[3]+kappa*(-gr*y-mix*v-rot*x);
}
static inline int flow(const double* p,const double* bg,int mode,double rem,double *out,double *audit){
    D b[4];for(int i=0;i<4;i++){b[i].v=p[i];b[i].d[i]=1.;}
    D z[4]={b[2],b[3],D(0),D(0)};
    if(mode==0){
        D inv=1./root(b[0]*b[0]+b[1]*b[1]),g=mu*inv*inv*inv;
        z[2]=-b[0]*g;z[3]=-b[1]*g;
    }else{
        D r[4];for(int i=0;i<4;i++)r[i]=b[i]-.5*(bg[i]+bg[4+i]);
        D x=r[0],y=r[1],u=r[2],v=r[3];
        double dx=bg[4]-bg[0],dy=bg[5]-bg[1],beta=atan2(dy,dx);
        D rr=root(x*x+y*y),a=1./(2./rr-(u*u+v*v)/mu),L=root(mu*a);
        D t=1.-rr/a,l=(x*u+y*v)/L,e2=t*t+l*l,h=(dx*dx+dy*dy)*.25/(a*a);
        if(!(a.v>0 && a.v<5 && e2.v<=.44*.44 && h.v<=.21*.21 && x.v*v.v>y.v*u.v))return 1;
        audit[0]=std::max(e2.v,audit[0]);audit[1]=std::max(h.v,audit[1]);
        audit[2]=std::min(a.v,audit[2]);audit[3]=std::max(a.v,audit[3]);
        for(int j=0;j<3;j++){
            D X=bg[j*4]-b[0],Y=bg[j*4+1]-b[1],iv=1./root(X*X+Y*Y);
            D g=mu*(j==2?.03:.5)*iv*iv*iv;
            z[2]=z[2]+X*g;z[3]=z[3]+Y*g;
        }
        if(mode==2)corr(z,rem,x,y,u,v,rr,a,L,t,l,e2,h,beta,10);
        corr(z,1.,x,y,u,v,rr,a,L,t,l,e2,h,beta,11);
    }
    for(int i=0;i<4;i++){
        out[i]=z[i].v;
        for(int j=4;j<24;j+=4)
            out[j+i]=((z[i].d[0]*p[j]+z[i].d[1]*p[j+1])+z[i].d[2]*p[j+2])+z[i].d[3]*p[j+3];
    }
    return 0;
}
extern "C" {
int sample(const double *p,const double *bg,int mode,double r,double *out){
    double audit[4]={0,0,5,0};return flow(p,bg,mode,r,out,audit);
}
void probe(const Cell*g,int i,double fr,int n,double *out){ep_double(g,i,fr,n,out);}
void anchors(const Cell*g,int m,double *out){for(int i=0;i<m;i++)ep_double(g,i,1.,m,out+12*i);}
int integrate(const Cell*g,int n,int mode,int first,int m,const double *A,const double *B,const double *C,double *q,double *dense,double *audit){
    if(n<=0||m<=0||n%m!=0)return -1;
    double dt=ep_H.hi/n;
    alignas(64) double k[12][24],err[24]={},r[24],p[24];
    double bg[12]={};audit[0]=audit[1]=audit[3]=audit[4]=0;audit[2]=5;
    for(int i=0;i<n;i++){
        for(int j=0;j<12;j++){
            if(mode)ep_double(g,i,C[j],n,bg);
            double rem=1.;
            if(mode==2 && first){
                double u=(i+C[j])/n;
                rem=u<=.45?0.:u>=.55?1.:.5*(1.-cos(M_PI*((u-.45)/.10)));
            }
            std::fill(r,r+24,0.);
            for(int a=0;a<j;a++)for(int l=0;l<24;l++)r[l]+=A[12*j+a]*k[a][l];
            for(int l=0;l<24;l++)p[l]=q[l]+dt*r[l];
            if(flow(p,bg,mode,rem,k[j],audit))return 1+j;
        }
        std::fill(r,r+24,0.);
        for(int a=0;a<12;a++)for(int l=0;l<24;l++)r[l]+=B[a]*k[a][l];
        for(int l=0;l<24;l++){
            double d=dt*r[l]-err[l],next=q[l]+d;
            err[l]=(next-q[l])-d;q[l]=next;
            if(!std::isfinite(next))return 13;
        }
        audit[4]=i+1;
        if((i+1)%(n/m)==0)memcpy(dense+24*((i+1)/(n/m)-1),q,24*sizeof(double));
    }
    if(mode)ep_double(g,n-1,1.,n,bg);
    return flow(q,bg,mode,1.,p,audit)?14:0;
}
}
