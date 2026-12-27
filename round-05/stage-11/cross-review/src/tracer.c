// One tracer. Work in canonical state, remove only k=10. Segment contraction is outside this kernel.
#define ARMS 1
#include "map.c"
static inline double weight(int i, double c, int left, int span) {
    if(left<0 || i<left) return 0.;
    if(i>=left+span) return 1.;
    return .5*(1.-cos(3.141592653589793*((i-left+c)/span)));
}
double factor(int i,double c,int left,int span){return weight(i,c,left,span);}
static inline int forces(const State *q,State *k,double f){
    const double mass[3]={.5,.5,.03};
    for(int j=0;j<4;j++){
        k[j]=(State){q[j].u,q[j].v,0.,0.};
        for(int l=0;l<3;l++)if(j!=l){
            double x=q[l].x-q[j].x,y=q[l].y-q[j].y;
            double inv=1./sqrt(x*x+y*y),g=mu*mass[l]*inv*inv*inv;
            k[j].u+=x*g;k[j].v+=y*g;
        }
    }
    if(f==0.)return 0;
    State sum=axpy(q[0],1.,q[1]),corr,r=axpy(q[3],-.5,sum);
    double x=q[1].x-q[0].x,y=q[1].y-q[0].y;
    if(!isfinite(field(r,x*x+y*y,atan2(y,x),10,20,&corr)))return 1;
    k[3]=axpy(k[3],f,corr);
    return 0;
}
// q[0..n], including endpoints. The left-hand limit is used throughout the preceding step.
int run(State *q,int n,double dt,const double a[12][12],const double *b,const double *c,int seg,int left,int span){
    State k[12][4],s[4]; State err[4]={0};
    for(int i=0;i<n;i++,q+=4){
        for(int j=0;j<=12;j++){
            const double *w=j==12?b:a[j];
            for(int t=0;t<4;t++){
                State tmp={0};
                for(int l=0;l<j;l++)tmp=axpy(tmp,w[l],k[l][t]);
                if(j==12 && (t==3)){
double dx=dt*tmp.x-err[t].x; s[t].x=q[t].x+dx; err[t].x=(s[t].x-q[t].x)-dx;
double dy=dt*tmp.y-err[t].y; s[t].y=q[t].y+dy; err[t].y=(s[t].y-q[t].y)-dy;
double du=dt*tmp.u-err[t].u; s[t].u=q[t].u+du; err[t].u=(s[t].u-q[t].u)-du;
double dv=dt*tmp.v-err[t].v; s[t].v=q[t].v+dv; err[t].v=(s[t].v-q[t].v)-dv;
}else s[t]=axpy(q[t],dt,tmp);
            }
            if(j<12 && forces(s,k[j],weight(seg*n+i,c[j],left,span)))return i+1;
        }
        memcpy(q+4,s,sizeof(s));
    }
    return 0;
}
// Per-step columns: e, a, angles 10 and 11, S10_11 and S11_12, joint flags.
int obs(const State *q,int n,int seg,int left,int span,int widths,double (*out)[8]){
    for(int i=0;i<=n;i++,q+=4){
        State p=axpy(q[3],-.5,axpy(q[0],1.,q[1]));
        double r=hypot(p.x,p.y),a=1./(2./r-(p.u*p.u+p.v*p.v)/mu);
        double t=1.-r/a,b=(p.x*p.u+p.y*p.v)/sqrt(mu*a),z=t*t+b*b;
        double x=q[1].x-q[0].x,y=q[1].y-q[0].y,d=hypot(x,y),h=.25*d*d/(a*a);
        if(!(a>0&&a<5&&z<=.44*.44&&h<=.21*.21&&p.x*p.v>p.y*p.u))return i+1;
        double M=atan2(b,t)-b, A=2.*(atan2(p.y,p.x)-atan2(sqrt(1.-z)*b,t-z)-atan2(y,x));
        double *v=out[i];
        v[0]=sqrt(z);v[1]=a;v[2]=10*M+A;v[3]=11*M+A;
        if(!widths)continue;
        double w=1.-weight(seg*n+i,0.,left,span),da[3],cent[3];
        for(int j=0;j<3;j++){
            double val=envelope(z,h,&x,&y,j+10,20);
            da[j]=a*sqrt((16./3.)*fabs(val)*(j==0?w:1.));
            cent[j]=d*pow(.5*(j+10),2./3.);
        }
        for(int j=0;j<2;j++){
            int l=2*j;
            v[4+j]=j||w>0?(da[l]+da[1])/fabs(cent[l]-cent[1]):NAN;
            v[6+j]=(fabs(a-cent[1])<da[1]&&fabs(a-cent[l])<da[l]);
        }
    }
    return 0;
}
