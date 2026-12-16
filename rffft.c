#include <stdio.h>
#include <math.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <fftw3.h>
#include <getopt.h>
#include <time.h>
#include <sys/time.h>
#include "rftime.h"

#include <sox.h>

#include "rffft_internal.h"

void usage(void)
{
  printf("rffft: FFT RF observations\n\n");
  printf("-i <file>       Input file (can be fifo) [stdin]\n");
  printf("-p <path>       Output path, directory into which to puth the files\n");
  printf("-o <output>     Output filename [default: YYYY-MM-DDTHH:MM:SS.sss_XXXXXX.bin]\n");
  printf("-f <frequency>  Center frequency (Hz)\n");
  printf("-s <samprate>   Sample rate (Hz)\n");
  printf("-c <chansize>   Channel size [100Hz]\n");
  printf("-t <tint>       Integration time [1s]\n");
  printf("-n <nsub>       Number of integrations per file [60]\n");
  printf("-m <use>        Use every mth integration [1]\n");
  printf("-F <format>     Input format char, int, float, wav [int]\n");
  printf("-T <start time> YYYY-MM-DDTHH:MM:SSS.sss\n");
  printf("-R <fmin,fmax>  Frequency range to store (Hz)\n");
  printf("-S <index>      Starting index [int]\n");
  printf("-2              Square signal before processing (to detect BPSK signals\n");
  printf("-4              Square-square signal before processing (to detect QPSK signals\n");  
  printf("-I              Invert frequencies\n");
  printf("-b              Digitize output to bytes [off]\n");
  printf("-q              Quiet mode, no output [off]\n");
  printf("-P              Parse frequency, samplerate, format and start time from filename\n");
  printf("-h              This help\n");

  return;
}

int main(int argc,char *argv[])
{
  int i,j,k,l,nchan,m=0,nint=1,arg=0,nbytes,nsub=60,flag,nuse=1,realtime=1,quiet=0,imin,imax,partial=0,useoutput=0;
  fftwf_complex *c,*d,ct;
  fftwf_plan fft;
  FILE *infile,*outfile;
  char infname[128]="",outfname[128]="",path[64]=".",prefix[32]="",output[128]="";
  char informat='i',outformat='f';
  int16_t *ibuf;
  char *cbuf;
  float *fbuf;
  int32_t *wbuf;
  float *z,length,fchan=100.0,tint=1.0,zavg,zstd,*zw;
  char *cz;
  double freq=NAN,samp_rate=NAN,mjd,freqmin=-1,freqmax=-1;
  struct timeval start,end;
  char tbuf[30],nfd[32],header[256]="";
  int sign=1;
  int parse_params_from_filename = 0;
  sox_format_t * wav_reader = NULL;
  int flag_x2=0,flag_x4=0,fac=1;
  int nin, bin;
  double df, out_freq, out_bw, first_freq;
  fftwf_complex *iq=NULL, *spec=NULL;
  fftwf_plan interp_forward=NULL, interp_inverse=NULL;

  // Read arguments
  if (argc>1) {
    while ((arg=getopt(argc,argv,"i:f:s:c:t:p:n:hm:F:T:bqR:o:IS:P24"))!=-1) {
      switch(arg) {
	
      case 'i':
	strcpy(infname,optarg);
	break;
	
      case 'p':
	strcpy(path,optarg);
	break;
	
      case 'o':
	strcpy(output,optarg);
	useoutput=1;
	break;

      case 'f':
	freq=(double) atof(optarg);
	break;
	
      case 's':
	samp_rate=(double) atof(optarg);
	break;
	
      case 'c':
	fchan=atof(optarg);
	break;
	
      case 'F':
	if (strcmp(optarg,"char")==0)
	  informat='c';
	else if (strcmp(optarg,"int")==0)
	  informat='i';
	else if (strcmp(optarg,"float")==0)
	  informat='f';
	else if (strcmp(optarg, "wav") == 0)
	  informat='w';
	break;

      case 'R':
	sscanf(optarg,"%lf,%lf",&freqmin,&freqmax);
	break;
	
      case 'b':
	outformat='c';
	break;

      case 'n':
	nsub=atoi(optarg);
	break;

      case 'S':
	m=atoi(optarg);
	break;

      case 'q':
	quiet=1;
	break;

      case '2':
	flag_x2=1;
	flag_x4=0;
	fac=2;
	break;

      case '4':
	flag_x4=1;
	flag_x2=0;
	fac=4;
	break;

      case 'm':
	nuse=atoi(optarg);
	break;
	
      case 't':
	tint=atof(optarg);
	break;
	
      case 'T':
	strcpy(nfd,optarg);
	realtime=0;
	break;

      case 'I':
	sign=-1;
	break;

      case 'P':
        parse_params_from_filename = 1;
        realtime=0;
        break;

      case 'h':
	usage();
	return 0;

      default:
	usage();
	return 0;
      }
    }
  } else {
    usage();
    return 0;
  }

  if (parse_params_from_filename != 0) {
    if (rffft_params_from_filename(infname, &samp_rate, &freq, &informat, nfd) != 0) {
      fprintf(stderr, "Error parsing parameters from filename\n");
      exit(-1);
    };
  }

  if (informat == 'w') {
    if (sox_init() != SOX_SUCCESS) {
      fprintf(stderr, "Error initalizing sox");
      exit(-1);
    }
    if (sox_format_init() != SOX_SUCCESS) {
      fprintf(stderr, "Error initalizing sox");
      exit(-1);
    }

    wav_reader = sox_open_read(infname, NULL, NULL, NULL);

    if (wav_reader == NULL) {
      fprintf(stderr, "Error opening file %s", infname);
      exit(-1);
    }

    if (wav_reader->signal.channels != 2) {
      fprintf(stderr, "Error: Only wav files with 2 channels supported.");
      exit(-1);
    }

    samp_rate = wav_reader->signal.rate;
  }

  // Keep the original input block duration. Interpolation increases only
  // the internal FFT length, not the number of input samples consumed.
  if (!isfinite(freq) || !isfinite(samp_rate) || samp_rate<=0 ||
      !isfinite(fchan) || fchan<=0 || !isfinite(tint) || tint<=0 ||
      samp_rate/fchan<2 || samp_rate/fchan>INT_MAX/fac || nuse<1 || nsub<1) {
    fprintf(stderr,"Invalid frequency, sample rate, channel size or integration settings\n");
    return 1;
  }
  tint=ceil(fchan*tint)/fchan;
  nin=(int)(samp_rate/fchan);
  nchan=fac*nin;
  nint=(int)(tint*samp_rate/nin+1e-6);
  if (nint<1) nint=1;
  tint=(double)nint*nin/samp_rate;

  // Frequency coordinates in original RF units, not multiplied offsets.
  // STRF readers define bin j as FREQ - BW/2 + j*BW/NCHAN.
  df=samp_rate/nchan;
  first_freq=freq-(nchan/2)*df;
  imin=0;
  imax=nchan;
  if (freqmin>0.0 || freqmax>0.0) {
    if (freqmax<=freqmin || freqmin<first_freq ||
        freqmax>first_freq+samp_rate) {
      fprintf(stderr,"Output frequency range incompatible with input bandwidth\n");
      return 1;
    }
    imin=(int)ceil((freqmin-first_freq)/df-1e-8);
    imax=(int)ceil((freqmax-first_freq)/df-1e-8);
    if (imin<0 || imax>nchan || imax<=imin) {
      fprintf(stderr,"Empty or invalid output frequency range\n");
      return 1;
    }
    partial=1;
  }
  out_bw=(imax-imin)*df;
  out_freq=first_freq+imin*df+0.5*out_bw;

  // Dump statistics
  printf("Filename: %s\n", (strlen(infname) ? infname : "stdin"));
  printf("Frequency: %f MHz\n",freq*1e-6);
  printf("Bandwidth: %f MHz\n",out_bw*1e-6);
  printf("Internal sample rate: %f Hz (interpolation x%d)\n",samp_rate*fac,fac);
  printf("Sampling time: %f us\n",1e6/samp_rate);
  printf("Number of channels: %d\n",imax-imin);
  printf("Channel size: %f Hz\n",samp_rate/(float) nchan);
  printf("Integration time: %f s\n",tint);
  printf("Number of averaged spectra: %d\n",nint);
  printf("Number of subints per file: %d\n",nsub);
  printf("Starting index: %d\n",m);

  // Allocate
  c=fftwf_malloc(sizeof(fftwf_complex)*nchan);
  d=fftwf_malloc(sizeof(fftwf_complex)*nchan);
  ibuf=(int16_t *) malloc(sizeof(int16_t)*2*nin);
  cbuf=(char *) malloc(sizeof(char)*2*nin);
  fbuf=(float *) malloc(sizeof(float)*2*nin);
  wbuf = (int32_t *)malloc(sizeof(int32_t) * 2 * nin);
  z=(float *) malloc(sizeof(float)*nchan);
  cz=(char *) malloc(sizeof(char)*nchan);
  zw=(float *) malloc(sizeof(float)*nchan);

  if (fac>1) {
    iq=fftwf_malloc(sizeof(fftwf_complex)*nin);
    spec=fftwf_malloc(sizeof(fftwf_complex)*nin);
  }
  if (!c || !d || !ibuf || !cbuf || !fbuf || !wbuf || !z || !cz || !zw ||
      (fac>1 && (!iq || !spec))) {
    fprintf(stderr,"Cannot allocate FFT buffers\n");
    return 1;
  }

  // Compute window
  for (i=0;i<nchan;i++)
    zw[i]=0.54-0.46*cos(2.0*M_PI*i/(nchan-1));
  

  // Plan
  fft=fftwf_plan_dft_1d(nchan,c,d,FFTW_FORWARD,FFTW_ESTIMATE);

  if (fac>1) {
    interp_forward=fftwf_plan_dft_1d(nin,iq,spec,FFTW_FORWARD,FFTW_ESTIMATE);
    interp_inverse=fftwf_plan_dft_1d(nchan,d,c,FFTW_BACKWARD,FFTW_ESTIMATE);
  }
  if (!fft || (fac>1 && (!interp_forward || !interp_inverse))) {
    fprintf(stderr,"Cannot create FFT plans\n");
    return 1;
  }

  // Create prefix
  if (realtime==1) {
    gettimeofday(&start,0);
    strftime(prefix,30,"%Y-%m-%dT%T",gmtime(&start.tv_sec));
  } else {
    sprintf(prefix,"%.19s",nfd);
    mjd=nfd2mjd(nfd);
  }

  // Open file
  if (informat != 'w') {
    if (strlen(infname)) {
        infile = fopen(infname, "r");
    } else {
        infile = stdin;
    }
  }

  // Forever loop
  for (;;m++) {
    // File name
    if (useoutput==0) {
      sprintf(outfname,"%s/%s_%06d.bin",path,prefix,m);
    } else {
      sprintf(outfname,"%s/%s_%06d.bin",path,output,m);
    }
    outfile=fopen(outfname,"w");

    // Loop over subints to dump
    for (k=0;k<nsub;k++) {
      // Initialize
      for (i=0;i<nchan;i++) 
	z[i]=0.0;
      
      // Log start time
      gettimeofday(&start,0);
      
      // Integrate
      for (j=0;j<nint;j++) {
        // Read original-rate complex IQ samples.
        if (informat=='i')
          nbytes=fread(ibuf,sizeof(int16_t),2*nin,infile);
        else if (informat=='c')
          nbytes=fread(cbuf,sizeof(char),2*nin,infile);
        else if (informat=='f')
          nbytes=fread(fbuf,sizeof(float),2*nin,infile);
        else
          nbytes=sox_read(wav_reader,wbuf,2*nin);

        // Do not transform a short block containing stale samples.
        if (nbytes!=2*nin) {
          nbytes=0;
          break;
        }
        if (j%nuse!=0) continue;

        // In normal mode retain the original windowed FFT path.
        // In PSK modes reconstruct complex IQ before applying any window.
        fftwf_complex *input=fac>1 ? iq : c;
        for (i=0;i<nin;i++) {
          float re,im,w=fac>1 ? 1.0f : zw[i];
          if (informat=='i') {
            re=ibuf[2*i]/32768.0f; im=ibuf[2*i+1]/32768.0f;
          } else if (informat=='c') {
            re=cbuf[2*i]/256.0f; im=cbuf[2*i+1]/256.0f;
          } else if (informat=='f') {
            re=fbuf[2*i]; im=fbuf[2*i+1];
          } else {
            re=wbuf[2*i]/2147483648.0f; im=wbuf[2*i+1]/2147483648.0f;
          }
          input[i][0]=re*w;
          input[i][1]=im*w*sign;
        }

        if (fac>1) {
          // Complex band-limited block interpolation: zero-pad the middle
          // of the unshifted spectrum, retaining positive and negative bins.
          // FFTW backward transforms are unnormalized.
          fftwf_execute(interp_forward);
          memset(d,0,sizeof(fftwf_complex)*nchan);
          for (i=0;i<nin;i++) {
            bin=(i<(nin+1)/2) ? i : i+nchan-nin;
            d[bin][0]=spec[i][0]/nin;
            d[bin][1]=spec[i][1]/nin;
          }
          fftwf_execute(interp_inverse);
        }

	// Square once
	if (flag_x2 || flag_x4) {
	  for (i = 0; i < nchan; i++) {
	    ct[0] = c[i][0] * c[i][0] - c[i][1] * c[i][1];
	    ct[1] = 2 * c[i][0] * c[i][1];
	    c[i][0] = ct[0];
	    c[i][1] = ct[1];
	  }
	}

	// Square twice
	if (flag_x4) {
	  for (i = 0; i < nchan; i++) {
	    ct[0] = c[i][0] * c[i][0] - c[i][1] * c[i][1];
	    ct[1] = 2 * c[i][0] * c[i][1];
	    c[i][0] = ct[0];
	    c[i][1] = ct[1];
	  }
	}
	
        // Window the recovered carrier, rather than raising the window
        // itself to the second or fourth power.
        if (fac>1) {
          for (i=0;i<nchan;i++) {
            c[i][0]*=zw[i];
            c[i][1]*=zw[i];
          }
        }

	// Execute
	fftwf_execute(fft);
	
	// Add
	for (i=0;i<nchan;i++) {
	  l=(i+nchan/2)%nchan;
	  
	  //z[l]+=sqrt(d[i][0]*d[i][0]+d[i][1]*d[i][1]);
	  z[l]+=d[i][0]*d[i][0]+d[i][1]*d[i][1];
	}
      }

      if (j==0 && nbytes==0) break;

      // Log end time
      gettimeofday(&end,0);

      // Time stats
      length=(end.tv_sec-start.tv_sec)+(end.tv_usec-start.tv_usec)*1e-6;
      
      // Scale
      for (i=0;i<nchan;i++) 
	z[i]*=(float) nuse/(float) nchan;
      
      // Scale to bytes
      if (outformat=='c') {
	// Compute average
	for (i=0,zavg=0.0;i<nchan;i++)
	  zavg+=z[i];
	zavg/=(float) nchan;
	
      // Compute standard deviation
	for (i=0,zstd=0.0;i<nchan;i++)
	  zstd+=pow(z[i]-zavg,2);
	zstd=sqrt(zstd/(float) nchan);

	// Convert
	for (i=0;i<nchan;i++) {
	  z[i]=256.0/6.0*(z[i]-zavg)/zstd;
	  if (z[i]<-128.0)
	    z[i]=-128.0;
	  if (z[i]>127.0)
	    z[i]=127.0;
	  cz[i]=(char) z[i];
	}
      }

      // Format start time
      if (realtime==1) {
	strftime(tbuf,30,"%Y-%m-%dT%T",gmtime(&start.tv_sec));
	sprintf(nfd,"%s.%03ld",tbuf,start.tv_usec/1000);
      } else {
	mjd2nfd(mjd+(m*nsub+k)*tint/86400.0,nfd); 
	length=tint;
      }

      // Header
      if (partial==0) {
	if (outformat=='f') 
	  sprintf(header,"HEADER\nUTC_START    %s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\nEND\n",nfd,out_freq,out_bw,length,nchan,nsub);
	else if (outformat=='c')
	  sprintf(header,"HEADER\nUTC_START    %s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\nNBITS         8\nMEAN         %e\nRMS          %e\nEND\n",nfd,out_freq,out_bw,length,nchan,nsub,zavg,zstd);
      } else if (partial==1) {
	if (outformat=='f') 
	  sprintf(header,"HEADER\nUTC_START    %s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\nEND\n",nfd,out_freq,out_bw,length,imax-imin,nsub);
	else if (outformat=='c')
	  sprintf(header,"HEADER\nUTC_START    %s\nFREQ         %lf Hz\nBW           %lf Hz\nLENGTH       %f s\nNCHAN        %d\nNSUB         %d\nNBITS         8\nMEAN         %e\nRMS          %e\nEND\n",nfd,out_freq,out_bw,length,imax-imin,nsub,zavg,zstd);
      }
      // Limit output
      if (!quiet)
	printf("%s %s %f %d\n",outfname,nfd,length,j);
      
      // Dump file
      fwrite(header,sizeof(char),256,outfile);
      if (partial==0) {
	if (outformat=='f')
	  fwrite(z,sizeof(float),nchan,outfile);
	else if (outformat=='c')
	  fwrite(cz,sizeof(char),nchan,outfile);
      } else if (partial==1) {
	if (outformat=='f')
	  fwrite(&z[imin],sizeof(float),imax-imin,outfile);
	else if (outformat=='c')
	  fwrite(&cz[imin],sizeof(char),imax-imin,outfile);
      }
      // Break;
      if (nbytes==0)
	break;
    }

    // Break;
    fclose(outfile);
    if (nbytes==0)
      break;
  }

  if (informat != 'w') {
    fclose(infile);
  }

  if (informat == 'w') {
    sox_close(wav_reader);
    sox_format_quit();
    sox_quit();
  }

  // Destroy plan
  fftwf_destroy_plan(fft);
  if (interp_forward) fftwf_destroy_plan(interp_forward);
  if (interp_inverse) fftwf_destroy_plan(interp_inverse);
  if (iq) fftwf_free(iq);
  if (spec) fftwf_free(spec);

  // Deallocate
  free(ibuf);
  free(cbuf);
  free(fbuf);
  free(wbuf);
  fftwf_free(c);
  fftwf_free(d);
  free(z);
  free(cz);
  free(zw);
  
  return 0;
}

