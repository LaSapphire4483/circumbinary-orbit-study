/* Recover the number of whole steps from the recorded binary64 clock.
   Compare one addition of dt or two additions of dt/2 per step.
   No gravitational equations or archived solver code are used. */
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char **argv) {
  if(argc!=3)return 1;
  const double end=strtod(argv[1],0);
  const int halves=atoi(argv[2]);
  long n=0;
  double t=0, dt=0.000125/halves;
  for(int i=1;i<=1500;i++){
    while(t < i*(end/1500.)){
      t+=dt;
      if(halves==2)t+=dt;
      n++;
    }
    if(i%6==0) printf("%d,%ld,%.17g,%.17g\n",i,n,t,n*0.000125);
  }
}
