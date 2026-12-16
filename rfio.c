#define _POSIX_C_SOURCE 200809L
#define _XOPEN_SOURCE 700
#define _FILE_OFFSET_BITS 64
#include "rfio.h"
#include "rftime.h"
#include "zscale.h"
#include <dirent.h>
#include <libgen.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <stdint.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <errno.h>
#include <limits.h>
#include <sys/stat.h>

/* Explicit opt-in until disk-backed loading performance is validated. */
static float *allocate_power(struct spectrogram *s)
{
  size_t bytes=(size_t)s->nchan*s->nsub*sizeof(float);
  const char *mode=getenv("STRF_DISK_BACKED");
  if (!mode || strcmp(mode,"1")!=0) return calloc(1,bytes);
#ifndef __linux__
  fprintf(stderr,"STRF disk-backed storage currently requires Linux\n");
  return NULL;
#else
  const char *dir=getenv("TMPDIR");
  if (!dir || !*dir) dir="/tmp";
  char path[4096];
  int n=snprintf(path,sizeof path,"%s/strf-power-XXXXXX",dir);
  if (n<0 || (size_t)n>=sizeof path) return NULL;
  off_t length=(off_t)bytes;
  if (length<0 || (uintmax_t)length!=(uintmax_t)bytes) return NULL;
  int fd=mkstemp(path);
  if (fd<0) { perror("STRF scratch file"); return NULL; }
  if (unlink(path)!=0) { perror("STRF unlink scratch"); close(fd); return NULL; }
  /* Reserve storage before mapping: avoid SIGBUS from sparse-file ENOSPC. */
  int err=posix_fallocate(fd,0,length);
  if (err) { fprintf(stderr,"STRF scratch allocation: %s\n",strerror(err)); close(fd); return NULL; }
  void *mem=mmap(NULL,bytes,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);
  close(fd);
  if (mem==MAP_FAILED) { perror("STRF mmap"); return NULL; }
  s->mapped_bytes=bytes;
  printf("Disk-backed spectrogram: %.2f MiB in %s\n",bytes/1048576.0,dir);
  return mem;
#endif
}



// Get the first and last bin number matching the prefix. There is no
// guarantee that the range is continous and there is no missing bin in
// the range.
int get_bin_range(char *prefix, int *first_bin, int *last_bin) {
  DIR *dp;
  struct dirent *ep;

  // Both, dirname and basename, don't handle static strings and can modifiy
  // their argument. So make a copy and use a pointer to the result.
  char dir[256];
  char base[256];
  strncpy(dir, prefix, 256);
  strncpy(base, prefix, 256);
  char *dir_p = dirname(dir);
  char *base_p = strcat(basename(base), "_");

  dp = opendir(dir_p);

  if (dp == NULL) {
    printf("Unable to open %s directory\n", dir_p);
    return -1;
  }

  while ((ep = readdir(dp)) != NULL) {
    if (strncmp(base_p, ep->d_name, strlen(base_p)) == 0) {
      int i = strtol(ep->d_name + strlen(base_p), NULL, 10);

      if ((*first_bin < 0) || (i < *first_bin)) {
        *first_bin = i;
      }
      if ((*last_bin < 0) || (i > *last_bin)) {
        *last_bin = i;
      }
    }
  }

  closedir(dp);

  return 0;
}

//
// If estimated bin == initial_bin, return
// If estimated bin == previous bin, return higher bin (in between)

int get_bin_from_time(char *prefix, int initial_bin, int previous_bin,
                      int first_bin, int last_bin, time_t target,
                      int *number_subints_per_file) {
  int status;
  char filename[128], header[256], nfd[32];
  FILE *file;
  int nch;
  double freq;
  double samp_rate;
  float length;
  struct tm mjd_tm = {0};
  time_t mjd;

  sprintf(filename, "%s_%06i.bin", prefix, initial_bin);

  file = fopen(filename, "r");

  if (file == NULL) {
    return -1;
  }

  status = fread(header, sizeof(char), 256, file);

  fclose(file);

  status =
      sscanf(header,
             "HEADER\nUTC_START    %s\nFREQ         %lf Hz\nBW           %lf "
             "Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\n",
             nfd, &freq, &samp_rate, &length, &nch, number_subints_per_file);

  strptime(nfd, "%Y-%m-%dT%T", &mjd_tm);
  mjd = mktime(&mjd_tm);

  int estimated_bin =
      floor(initial_bin +
            difftime(target, mjd) / (length * *number_subints_per_file));

  // Clip to file range
  if (estimated_bin < first_bin) {
    estimated_bin = first_bin;
  }

  if (estimated_bin > last_bin) {
    estimated_bin = last_bin;
  }

  if (estimated_bin == initial_bin) {
    return estimated_bin;
  } else if (estimated_bin == previous_bin) {
    // Prevent infinite ing poin
    // Return higher as the target is in the gap between
    return estimated_bin > initial_bin ? estimated_bin : initial_bin;
  }

  return get_bin_from_time(prefix, estimated_bin, initial_bin, first_bin,
                           last_bin, target, number_subints_per_file);
}

int get_subs_from_datestrings(char *prefix, char *start, char *end,
                              int *start_bin, int *num_integrations) {
  int k, status;
  char filename[128], header[256], nfd[32];
  FILE *file;
  int number_subints_per_file;
  int nch;
  double freq;
  double samp_rate;
  float length;
  int first_bin = -1;
  int last_bin = -1;

  // Get avaiable file range to constrain search
  get_bin_range(prefix, &first_bin, &last_bin);

  if (start != NULL) {
    struct tm tm = {0};
    time_t t;
    strptime(start, "%Y-%m-%dT%T", &tm);
    t = mktime(&tm);

    int s = get_bin_from_time(prefix, first_bin, first_bin, first_bin, last_bin,
                              t, &number_subints_per_file);

    if (s < 0) {
      return -1;
    }

    *start_bin = s;
  }

  if (end != NULL) {
    struct tm tm = {0};
    time_t t;
    strptime(end, "%Y-%m-%dT%T", &tm);
    t = mktime(&tm);

    int s = get_bin_from_time(prefix, first_bin, first_bin, first_bin, last_bin,
                              t, &number_subints_per_file);

    if (s < *start_bin) {
      return -1;
    }

    *num_integrations = (s - *start_bin + 1) * number_subints_per_file;
  }

  return 0;
}

struct spectrogram read_spectrogram(char *prefix,int isub,int nsub,double f0,double df0,int nbin,double foff)
{
  int i,j,k,l,status,msub,ibin,nadd,nbits=-32;
  char filename[128],header[257],nfd[32];
  FILE *file;
  struct spectrogram s={0};
  float *z=NULL,zavg,zstd;
  signed char *cz=NULL;
  int nch,j0,j1;
  double freq,samp_rate;
  float length;
  int nchan,dummy;

  if (nbin<=0 || nsub< -1 || isub<0) goto fail;
  header[256]=0;
  // Open first file to get number of channels
  sprintf(filename,"%s_%06d.bin",prefix,isub);

  // Open file
  file=fopen(filename,"r");
  if (file==NULL) {
    printf("%s does not exist\n",filename);
    s.nsub=0;
    return s;
  }

  // Read header
  status=fread(header,sizeof(char),256,file);
  if (status!=256) { fclose(file); goto fail; }
  if (strstr(header,"NBITS         8")==NULL) {
    status=sscanf(header,"HEADER\nUTC_START    %31s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\n",s.nfd0,&s.freq,&s.samp_rate,&length,&nch,&msub);
  } else {
    status=sscanf(header,"HEADER\nUTC_START    %31s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\nNBITS         8\nMEAN         %f\nRMS          %f",s.nfd0,&s.freq,&s.samp_rate,&length,&nch,&msub,&zavg,&zstd);
    nbits=8;
  }
  if (status!=(nbits==8?8:6) || nch<=0 || msub<=0 || !isfinite(s.samp_rate) || s.samp_rate<=0) { fclose(file); goto fail; }
  s.freq+=foff;

  // Close file
  fclose(file);

  if (!isfinite(f0) || !isfinite(df0)) goto fail;
  // Compute plotting channel
  if (f0>0.0 && df0>0.0) {
    if (df0>s.samp_rate || fabs(f0-s.freq)>s.samp_rate) goto fail;
    s.nchan=(int) (df0/s.samp_rate*(float) nch);

    j0=(int) ((f0-0.5*df0-s.freq+0.5*s.samp_rate)*(float) nch/s.samp_rate);
    j1=(int) ((f0+0.5*df0-s.freq+0.5*s.samp_rate)*(float) nch/s.samp_rate);

    if (j0<0 || j1>nch) {
      fprintf(stderr,"Requested frequency range out of limits\n");
      s.nsub=0;
      s.nchan=0;
      return s;
    }
  } else {
    s.nchan=nch;
    j0=0;
    j1=s.nchan;
  }

  // -1: count complete records in consecutive files before allocating.
  // 0 retains the single-file convention used by rffind.
  if (nsub!=0) {
    uintmax_t record=256+(uintmax_t)nch*(nbits==8?1:sizeof(float));
    uintmax_t total=0;
    for (int index=isub;;index++) {
      struct stat st;
      int len=snprintf(filename,sizeof filename,"%s_%06d.bin",prefix,index);
      if (len<0 || (size_t)len>=sizeof filename) goto fail;
      if (stat(filename,&st)!=0) {
        if (errno==ENOENT) break;
        perror(filename); goto fail;
      }
      if (!S_ISREG(st.st_mode) || st.st_size<0) goto fail;
      uintmax_t count=(uintmax_t)st.st_size/record;
      if (nsub>0 && count>=(uintmax_t)nsub-total) {
        total=nsub; break;
      }
      if ((uintmax_t)st.st_size%record) {
        fprintf(stderr,"Incomplete record in %s\n",filename); goto fail;
      }
      if (count>(uintmax_t)INT_MAX-total) goto fail;
      total+=count;
      if (index==INT_MAX) break;
    }
    nsub=(int)total;
  } else {
    nsub=msub;
  }

  // Number of subints
  s.nsub=nsub/nbin+(nsub%nbin!=0);
  if (s.nsub<=0 || s.nchan<=0 || j0<0 || j0>nch || s.nchan>nch-j0 ||
      (size_t)s.nsub>SIZE_MAX/sizeof(float)/(size_t)s.nchan ||
      (size_t)s.nsub>SIZE_MAX/sizeof(double)) goto fail;
  s.msub=msub;
  s.isub=isub;

  printf("Allocating %.2f MB of memory\n",(4* (float) s.nchan * (float) s.nsub)/(1024 * 1024));

  // Allocate
  s.z=allocate_power(&s);
  s.zavg=(float *) calloc((size_t)s.nsub,sizeof(float));
  s.zstd=(float *) calloc((size_t)s.nsub,sizeof(float));
  z=(float *) malloc(sizeof(float)*nch);
  cz=malloc((size_t)nch);
  s.mjd=(double *) calloc((size_t)s.nsub,sizeof(double));
  s.length=(float *) calloc((size_t)s.nsub,sizeof(float));

  if (!s.z || !s.zavg || !s.zstd || !z || !cz || !s.mjd || !s.length) goto fail;

  // Loop over files
  for (k=0,i=0,l=0,ibin=0,nadd=0;l<nsub;k++) {
    // Generate filename
    sprintf(filename,"%s_%06d.bin",prefix,k+isub);

    // Open file
    file=fopen(filename,"r");
    if (file==NULL) {
      printf("%s does not exist\n",filename);
      break;
    }
    printf("opened %s\n",filename);

    // Loop over contents of file
    for (;l<nsub;l++,ibin++) {
      // Read header
      status=fread(header,sizeof(char),256,file);

      if (status==0)
	break;
      if (status!=256) { fclose(file); goto fail; }
      if (nbits==-32)
	status=sscanf(header,"HEADER\nUTC_START    %31s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\n",nfd,&freq,&samp_rate,&length,&nchan,&msub);
      else if (nbits==8)
	status=sscanf(header,"HEADER\nUTC_START    %31s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\nNBITS         8\nMEAN         %f\nRMS          %f",nfd,&freq,&samp_rate,&length,&nchan,&dummy,&zavg,&zstd);

      if (status!=(nbits==8?8:6) || nchan!=nch) { fclose(file); goto fail; }

      // Read buffer
      if (nbits==-32) {
	status=fread(z,sizeof(float),nch,file);
      } else if (nbits==8) {
	status=fread(cz,sizeof(char),nch,file);
	if (status==nch) for (j=0;j<nch;j++)
	  z[j]=6.0/256.0*(float) cz[j]*zstd+zavg;
      }
      if (status!=nch) { fclose(file); goto fail; }

      s.mjd[i]+=nfd2mjd(nfd)+0.5*length/86400.0;
      s.length[i]+=length;
      nadd++;

      // Copy
      for (j=0;j<s.nchan;j++)
	s.z[i+(size_t)s.nsub*j]+=z[j+j0];

      // Increment
      if (l%nbin==nbin-1) {
	// Scale
	s.mjd[i]/=(float) nadd;

	for (j=0;j<s.nchan;j++)
	  s.z[i+(size_t)s.nsub*j]/=(float) nadd;

	ibin=0;
	nadd=0;
	i++;
      }
    }

    // Close file
    fclose(file);
  }

  // Scale last subint
  if(nadd>0)
  {
    s.mjd[i]/=(float) nadd;

    for (j=0;j<s.nchan;j++)
      s.z[i+(size_t)s.nsub*j]/=(float) nadd;
  }

  if (i+(nadd>0)==0) goto fail;

  // Swap frequency range
  if (f0>0.0 && df0>0.0) {
    s.freq=f0;
    s.samp_rate=df0;
  }

  // Compute averages
  for (i=0;i<s.nsub;i++) {
    s.zavg[i]=0.0;
    for (j=0;j<s.nchan;j++)
      if (!isnan(s.z[i+(size_t)s.nsub*j]) && !isinf(s.z[i+(size_t)s.nsub*j]))
	s.zavg[i]+=s.z[i+(size_t)s.nsub*j];
    s.zavg[i]/=(float) s.nchan;
  }

  // Compute deviations
  for (i=0;i<s.nsub;i++) {
    s.zstd[i]=0.0;
    for (j=0;j<s.nchan;j++)
      if (!isnan(s.z[i+(size_t)s.nsub*j]) && !isinf(s.z[i+(size_t)s.nsub*j]))
	s.zstd[i]+=pow(s.zavg[i]-s.z[i+(size_t)s.nsub*j],2);
    s.zstd[i]=sqrt(s.zstd[i]/(float) s.nchan);
  }

  // Compute limits
  for (i=0;i<s.nsub;i++) {
    if (i==0) {
      s.zmin=s.zavg[i]-1.0*s.zstd[i];
      s.zmax=s.zavg[i]+1.0*s.zstd[i];
    } else {
      if (s.zavg[i]-1.0*s.zstd[i]<s.zmin) s.zmin=s.zavg[i]-1.0*s.zstd[i];
      if (s.zavg[i]+1.0*s.zstd[i]>s.zmax) s.zmax=s.zavg[i]+1.0*s.zstd[i];
    }
  }

  double z1,z2;
  zscale(&s, s.nsub, 0.25,&z1, &z2);
  printf("z1 = %f, z2 = %f\n", z1, z2);
  s.zmin = z1;
  s.zmax = z2;
  // Free
  free(z);
  free(cz);

  return s;

fail:
  fprintf(stderr,"Invalid, incomplete or unallocatable spectrogram\n");
  free(z); free(cz);
  free_spectrogram(s);
  return (struct spectrogram){0};
}

void write_spectrogram(struct spectrogram s,char *prefix)
{
  int i,j;
  FILE *file;
  char header[256]="",filename[256],nfd[32];
  float *z;
  double mjd;

  // Allocate
  z=(float *) malloc(sizeof(float)*s.nchan);

  // Generate filename
  sprintf(filename,"%s_%06d.bin",prefix,0);

  // Open file
  file=fopen(filename,"w");

  // Loop over subints
  for (i=0;i<s.nsub;i++) {
    // Date
    mjd=s.mjd[i]-0.5*s.length[i]/86400.0;
    mjd2nfd(mjd,nfd);

    // Generate header
    sprintf(header,"HEADER\nUTC_START    %s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nEND\n",nfd,s.freq,s.samp_rate,s.length[i],s.nchan);

    // Copy buffer
    for (j=0;j<s.nchan;j++)
      z[j]=s.z[i+(size_t)s.nsub*j];

    // Dump contents
    fwrite(header,sizeof(char),256,file);
    fwrite(z,sizeof(float),s.nchan,file);
  }

  // Close file
  fclose(file);

  // Free
  free(z);

  return;
}

void free_spectrogram(struct spectrogram s)
{
  if (s.mapped_bytes) munmap(s.z,s.mapped_bytes);
  else free(s.z);
  free(s.zavg);
  free(s.zstd);
  free(s.mjd);
  free(s.length);
}
