#ifndef R05_EPHEM_H
#define R05_EPHEM_H
#include <math.h>
#include <stdint.h>
#include <stddef.h>
#ifndef CELLS
#define CELLS 10240
#endif
#ifndef ORDER
#define ORDER 22
#endif
#define BLOCKS 64
#define LEGS 200
typedef struct { double hi,lo; } dd;
typedef struct { dd q[12]; } Anchor;   /* 3 x (x,y,vx,vy) */
typedef struct { dd x[ORDER+1][6]; } Cell; /* coefficient, body, coordinate */
typedef struct { Anchor edge, block[BLOCKS]; } Leg;
typedef struct { Leg leg[LEGS]; Anchor end; } Archive;
_Static_assert(sizeof(dd)==16 && sizeof(Anchor)==192 && CELLS%BLOCKS==0,"unsupported ABI");
#include "model.h"
void ep_build(void);
void ep_expand(const Leg *in, Cell *grid, Anchor *end);
void ep_next(const Anchor *in,Leg *leg,Cell *grid,Anchor *end);
void ep_contract(Anchor *p);
static inline long double ep_ld(dd a){return (long double)a.hi+a.lo;}
/* Step i (zero based) and RK fraction c. Do not add a global epoch. */
static inline const Cell *ep_locate(const Cell *g,int i, long double c,int n,long double *u){
    int64_t j=(int64_t)i*CELLS;
    int b=j/n;
    long double r=((j%n)+c*CELLS)/n;
    int a=(int)r;
    if(a+b>=CELLS){*u=1;return g+CELLS-1;}
    *u=r-a;return g+b+a;
}
#define EP_EVAL(F,T,CAST) \
static inline void F(const Cell *g,int i,long double c,int n,T *out){ \
 long double s;const Cell *p=ep_locate(g,i,c,n,&s);T u=(T)s; \
 for(int a=0;a<6;a++){ \
    T y=CAST(p->x[ORDER][a]),d=0; \
    for(int k=ORDER-1;k>=0;--k){d=d*u+y;y=y*u+CAST(p->x[k][a]);} \
    int b=(a/2)*4+(a%2);out[b]=y;out[b+2]=d*((T)CELLS/CAST(ep_H)); \
 } \
}
#define EP_HI(x) ((x).hi)
EP_EVAL(ep_double,double,EP_HI)
EP_EVAL(ep_extended,long double,ep_ld)
#undef EP_EVAL
#undef EP_HI
#endif
