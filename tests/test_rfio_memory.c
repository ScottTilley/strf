#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include "../rfio.h"
int main(void) {
 char prefix[128], path[160];
 snprintf(prefix,sizeof prefix,"/tmp/strf-memory-%ld",(long)getpid());
 snprintf(path,sizeof path,"%s_000000.bin",prefix);
 FILE *f=fopen(path,"wb"); assert(f);
 for(int i=0;i<5;i++) {
 char h[256]={0}; float z[2]={i,i+10};
 snprintf(h,sizeof h,"HEADER\nUTC_START    2026-01-01T00:00:0%d\nFREQ         100 Hz\nBW           20 Hz\nLENGTH       1 s\nNCHAN        2\nNSUB         5\n",i);
 fwrite(h,1,256,f); fwrite(z,sizeof(float),2,f);
 }
 fclose(f);
 struct spectrogram s=read_spectrogram(prefix,0,5,0,0,2,0);
 assert(s.nsub==3 && s.nchan==2);
 assert(s.length[0]==2 && s.length[1]==2 && s.length[2]==1);
 assert(s.z[0]==0.5 && s.z[1]==2.5 && s.z[2]==4 && s.z[5]==14);
 free_spectrogram(s);
 s=read_spectrogram(prefix,0,5,0,0,0,0); assert(!s.nsub); free_spectrogram(s);
 unlink(path); puts("PASS: partial bin, lengths, power and invalid bin factor");
}
