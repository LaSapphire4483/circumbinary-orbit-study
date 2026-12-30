// The same primal/Jacobian evaluations as Stage 19. No interpolation of a planetary path.
#include "field20.h"
static constexpr int D20=104;
static inline double dot4(const double* a,const double* b){
    return ((a[0]*b[0]+a[1]*b[1])+a[2]*b[2])+a[3]*b[3];
}
// J[m][k] = J of model m along path k. All components in physical output units.
extern "C" int rhs20(const double* p,const double* bg,double f,const double* w,double* out,double* audit){
    double J[2][2][16],scratch[24];
    if(flow(p,bg,1,0.,out,audit,J[0][0]))return 1;
    if(flow(p+24,bg,2,f,out+24,audit+4,J[1][1]))return 2;
    if(flow(p+48,bg,2,.5*f,out+48,audit+8,nullptr))return 3;
    if(flow(p,bg,2,f,scratch,audit,J[1][0]))return 4;
    if(flow(p+24,bg,1,0.,scratch,audit+4,J[0][1]))return 5;
    for(int r=0;r<2;r++){
        int s=1-r;
        for(int h=0;h<2;h++){
            double U[4];
            const double* M=p+24*r+4;
            for(int l=0;l<4;l++)
                U[l]=((M[l]*w[h*4]+M[4+l]*w[h*4+1])+M[8+l]*w[h*4+2])+M[12+l]*w[h*4+3];
            int e=72+16*r+8*h;
            for(int l=0;l<4;l++){
                double E[4],P[4];
                for(int m=0;m<4;m++){
                    int k=l*4+m;
                    E[m]=J[1][r][k]-J[0][r][k];
                    P[m]=J[s][1][k]-J[s][0][k];
                }
                out[e+l]=dot4(J[s][s]+4*l,p+e)+dot4(E,U);
                out[e+4+l]=dot4(J[s][s]+4*l,p+e+4)+dot4(P,U);
            }
        }
    }
    for(int i=0;i<D20;i++)if(!std::isfinite(out[i]))return 6;
    return 0;
}
extern "C" int paired(const Cell*g,int n,int first,int m,int zero,const double *A,const double *B,const double *C,const double *w,double *q,double *dense,double *audit){
    if(n<=0||m<=0||n%m!=0)return -1;
    double dt=ep_H.hi/n;
    alignas(64) double k[12][D20],err[D20]={},r[D20],p[D20];
    double bg[12]={};
    for(int i=0;i<3;i++){
        audit[i*4]=audit[i*4+1]=audit[i*4+3]=0.;audit[i*4+2]=5.;
    }
    audit[12]=0;
    for(int i=0;i<n;i++){
        for(int j=0;j<12;j++){
            ep_double(g,i,C[j],n,bg);
            double f=1.;
            if(first){
                double u=(i+C[j])/n;
                f=u<=.45?0.:u>=.55?1.:.5*(1.-cos(M_PI*((u-.45)/.10)));
            }
            std::fill(r,r+D20,0.);
            for(int a=0;a<j;a++)for(int l=0;l<D20;l++)r[l]+=A[12*j+a]*k[a][l];
            for(int l=0;l<D20;l++)p[l]=q[l]+dt*r[l];
            int rc=rhs20(p,bg,zero?0.:f,w,k[j],audit);
            if(rc)return rc*100+j;
        }
        std::fill(r,r+D20,0.);
        for(int a=0;a<12;a++)for(int l=0;l<D20;l++)r[l]+=B[a]*k[a][l];
        for(int l=0;l<D20;l++){
            double d=dt*r[l]-err[l],next=q[l]+d;
            err[l]=(next-q[l])-d;q[l]=next;
            if(!std::isfinite(next))return 700+l;
        }
        audit[12]=i+1;
        if((i+1)%(n/m)==0)memcpy(dense+D20*((i+1)/(n/m)-1),q,D20*sizeof(double));
    }
    ep_double(g,n-1,1.,n,bg);
    return rhs20(q,bg,zero?0.:1.,w,p,audit)?900:0;
}
