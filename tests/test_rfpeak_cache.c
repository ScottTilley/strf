#include <assert.h>
#include <stdio.h>
#include "../rfpeak.h"
int main(void) {
  enum { W=137,H=93 }; float a[W*H];
  struct rfpeak_cache c={0};
  srand(42);
  for(int i=0;i<W*H;i++) a[i]=i%19==0?NAN:(float)(rand()%10000-5000);
  assert(rfpeak_build(&c,a,W,H));
  for(int n=0;n<20000;n++) {
    int x=rand()%W,y=rand()%H,w=1+rand()%(W-x),h=1+rand()%(H-y);
    int nx=1+rand()%w,ny=1+rand()%h;
    float *p=rfpeak(a,W,H,x,x+w,y,y+h,nx,ny,-9999);
    float *q=rfpeak_resample(&c,a,W,H,x,x+w,y,y+h,nx,ny,-9999);
    assert(p && q);
    for(int i=0;i<nx*ny;i++) assert(p[i]==q[i]);
    free(p);free(q);
  }
  rfpeak_clear(&c); assert(!c.n);
  puts("PASS: 20000 randomized cached vs direct resampling cases");
}
