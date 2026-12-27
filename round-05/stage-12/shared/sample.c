#include "ephem.h"
#include <assert.h>
/* Convenience entry points that can be called from ctypes. */
int ep_size(void){return sizeof(Cell)*CELLS;}
void ep_at(const Cell *g,int i,double c,int n,double out[12]){
    assert(0<=i && i<n && c>=0 && c<=1);ep_double(g,i,c,n,out);
}
void ep_at_ld(const Cell *g,int i,double c,int n,long double out[12]){
    assert(0<=i && i<n && c>=0 && c<=1);ep_extended(g,i,c,n,out);
}
