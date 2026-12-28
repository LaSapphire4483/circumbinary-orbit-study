/* Separate one-leg checker for the binary64 paths. Reuse the sealed four-body RHS, replacing the massive states at every RK node. */
#include "ephem.h"
#include "flow.c"
int replay12(const Cell *grid,int n,int target,const double *matrix,const double *weights,const double *nodes,State *out){
    const double dt=ep_H.hi/n;
    State ks[12],p=*out;
    double error[4]={0};
    for(int i=0;i<n;i++){
        for(int j=0;j<=12;j++){
            const double *a=j==12?weights:matrix+12*j;
            State u={0};
            for(int l=0;l<j;l++)u=axpy(u,a[l],ks[l]);
            if(j==12){
                if(target==2){
                    double old[4],inc[4];
                    memcpy(old,&p,sizeof p);memcpy(inc,&u,sizeof u);
                    for(int r=0;r<4;r++){
                        const double m=dt*inc[r]-error[r],v=old[r]+m;
                        error[r]=(v-old[r])-m;old[r]=v;
                    }
                    memcpy(&p,old,sizeof p);
                }else p=axpy(p,dt,u);
                break;
            }
            State q[4],k[4];double b[12];ep_double(grid,i,nodes[j],n,b);
            memcpy(q,b,sizeof b);q[3]=axpy(p,dt,u);
            if(forces(q,k,target==0?0.:factor(i,nodes[j],9*n/20,n/10)))return 1;
            ks[j]=k[3];
        }
        if((i+1)%(n/64)==0)out[(i+1)/(n/64)]=p;
    }
    return 0;
}
