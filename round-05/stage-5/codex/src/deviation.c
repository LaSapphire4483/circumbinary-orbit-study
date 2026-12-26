// Shared deterministic forcing. p[3] reference, p[4:6] free, p[6:10] naive.
// d[0:2] tangents. d[2:10] true differences integrated in deviation coordinates.
#include "planar.c"
static inline void change(State *d,int m,double x,double y,double w){
    double s=x*x+y*y, is=1./s,g=w*invcube(x,y);
    for(int i=0;i<2;i++){
        double dx=d[i].x,dy=d[i].y,coef=3*(x*dx+y*dy)*is;
        d[i].u+=g*(coef*x-dx);d[i].v+=g*(coef*y-dy);
    }
    for(int i=2;i<m;i++){
        double dx=d[i].x,dy=d[i].y;
        double q=((2*x+dx)*dx+(2*y+dy)*dy)*is;
        double u=sqrt(1+q);
        double beta=q*(1+u+u*u)/((1+u)*u*u*u);
        d[i].u+=g*(beta*(x+dx)-dx);
        d[i].v+=g*(beta*(y+dy)-dy);
    }
}
void force_test(State *d,double x,double y,double w){change(d,10,x,y,w);}
static inline void dstep(State *p,State *d,int m,double h){
    drift(p,h);
    for(int i=0;i<m;i++){d[i].x+=h*d[i].u;d[i].y+=h*d[i].v;}
}
static inline int evolve(State *p,State *d,int n,double dt,int kep,int m,State *out){
    const double a=.78451361047755726382,b=.23557321335935813368,c=-1.17767998417887100695;
    const double w[7]={a,b,c,1.-2.*(a+b+c),c,b,a};
    for(int k=0;k<n;k++){
        dstep(p,d,m,dt*.5*w[0]);
        for(int j=0;j<7;j++){
            double h=dt*w[j];
            if(kep)change(d,m,p[3].x,p[3].y,mu*h);
            else for(int l=0;l<3;l++)change(d,m,p[3].x-p[l].x,p[3].y-p[l].y,mu*h*(l==2?.03:.5));
            grav(p,h,kep);
            dstep(p,d,m,dt*.5*(w[j]+(j==6?0:w[j+1])));
        }
        if((k+1)%(n/1600)==0){
            memcpy(out+6*(k/(n/1600)),p,6*sizeof(State));
            for(int i=3;i<(m==2?6:10)+m;i++){
                int v=i-(m==2?6:10);
                if(v==0||v==1)continue;
                State z=v<0?p[i]:(State){p[3].x+d[v].x,p[3].y+d[v].y,p[3].u+d[v].u,p[3].v+d[v].v};
                double x=z.x-.5*(p[0].x+p[1].x),y=z.y-.5*(p[0].y+p[1].y);
                if(!isfinite(x+y+z.u+z.v)||x*x+y*y>4.)return 100+i;
                for(int l=0;l<(kep?1:2);l++){
                    x=z.x-p[l].x;y=z.y-p[l].y;
                    if(x*x+y*y<.0009)return 200+i;
                }
            }
        }
    }
    return 0;
}
int advance(State *p,State *d,int n,double dt,int kep,int full,State *out){
    return full?evolve(p,d,n,dt,kep,10,out):evolve(p,d,n,dt,kep,2,out);
}
