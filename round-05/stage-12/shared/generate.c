#include "ephem.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include <assert.h>
int main(int argc,char **argv){
    assert(argc==3 && *(unsigned char*)&(int){1}==1);
    int count=atoi(argv[2]);assert(count>0 && count<=LEGS);
    FILE *f=fopen(argv[1],"wbx");assert(f);
    Anchor p;memcpy(p.q,ep_start,sizeof ep_start);
    Cell *grid=malloc(CELLS*sizeof(Cell));assert(grid);ep_build();
    for(int k=0;k<count;k++){
        Leg l;ep_next(&p,&l,grid,&p);
        assert(fwrite(&l,sizeof l,1,f)==1 && isfinite(p.q[0].hi));
        if((k+1)%20==0||k==0||k+1==count){printf("%d %d %d %.3f\n",ORDER,CELLS,k+1,clock()/(double)CLOCKS_PER_SEC);fflush(stdout);}
    }
    assert(fwrite(&p,sizeof p,1,f)==1);assert(!fclose(f));free(grid);
}
