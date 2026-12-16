#include "../rfpeak.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>
int main(void) {
  float a[77],copy[77]; int cases=0;
  for(int nx=1;nx<=11;nx++) for(int ny=1;ny<=7;ny++) {
    for(int k=0;k<77;k++) {
      for(int i=0;i<77;i++) a[i]=-10;
      a[k]=42; memcpy(copy,a,sizeof a);
      float *b=rfpeak(a,11,7,0,11,0,7,nx,ny,-99);
      assert(b); int found=0;
      for(int j=0;j<ny;j++) for(int i=0;i<nx;i++) {
        int x=k%11,y=k/11;
        int overlap=x*nx<(i+1)*11 && (x+1)*nx>i*11 && y*ny<(j+1)*7 && (y+1)*ny>j*7;
        assert(b[j*nx+i]==(overlap?42:-10)); found+=overlap;
      }
      assert(found && !memcmp(a,copy,sizeof a)); free(b); cases++;
    }
  }
  for(int i=0;i<77;i++) a[i]=i;
  float *b=rfpeak(a,11,7,2,9,1,6,1,1,-99); assert(b && b[0]==63); free(b);
  a[0]=NAN; a[1]=INFINITY; b=rfpeak(a,11,7,0,2,0,1,1,1,-99); assert(b && b[0]==-99); free(b);
  assert(!rfpeak(a,11,7,-1,9,1,6,1,1,-99));
  printf("%d impulse cases + crop, nonfinite and invalid bounds passed\n",cases);
}
