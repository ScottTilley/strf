#include <assert.h>
#include <stdio.h>
#include <unistd.h>
#include "../rfio.h"
int main(void) {
 char prefix[100],path[128];
 snprintf(prefix,sizeof prefix,"/tmp/strf-auto-%ld",(long)getpid());
 for(int k=0;k<2;k++) {
  snprintf(path,sizeof path,"%s_%06d.bin",prefix,k);
  FILE *f=fopen(path,"wb"); assert(f);
  for(int i=0;i<(k?2:5);i++) {
   char h[256]={0}; float z[2]={k*5+i,k*5+i+10};
   snprintf(h,sizeof h,"HEADER\nUTC_START    2026-01-01T00:00:0%d\nFREQ         100 Hz\nBW           20 Hz\nLENGTH       1 s\nNCHAN        2\nNSUB         5\n",k*5+i);
   fwrite(h,1,256,f); fwrite(z,sizeof(float),2,f);
  } fclose(f);
 }
 int starts[]={0,1,0,0,0,0}, lengths[]={-1,-1,100,3,-1,0}, bins[]={1,1,1,1,2,1}, expected[]={7,2,7,3,4,5};
 for(int i=0;i<6;i++) {
  struct spectrogram s=read_spectrogram(prefix,starts[i],lengths[i],0,0,bins[i],0);
  assert(s.nsub==expected[i]); assert(s.mjd[s.nsub-1]>60000); assert(s.z[0]==(i==1?5:i==4?0.5:0)); free_spectrogram(s);
 }
 for(int k=0;k<2;k++){snprintf(path,sizeof path,"%s_%06d.bin",prefix,k);unlink(path);}
 puts("PASS: six EOF and explicit-length cases");
}
