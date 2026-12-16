#ifndef RFPEAK_H
#define RFPEAK_H
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* Exact rectangular maximum queries using aligned square tiles.
 * Base tiles are 8x8; each higher level combines four children. */
#define RFPEAK_LEVELS 28
struct rfpeak_cache {
  const float *src;
  int sx,sy,n;
  float *v[RFPEAK_LEVELS];
  int w[RFPEAK_LEVELS],h[RFPEAK_LEVELS];
};
static inline void rfpeak_clear(struct rfpeak_cache *c)
{
  for (int k=0;k<c->n;k++) free(c->v[k]);
  *c=(struct rfpeak_cache){0};
}
static inline float rfpeak_max(float a,float b)
{ return isfinite(b) && b>a ? b:a; }
static inline int rfpeak_build(struct rfpeak_cache *c,const float *src,int sx,int sy)
{
  rfpeak_clear(c);
  if (!src || sx<1 || sy<1 || (size_t)sx>SIZE_MAX/sizeof(float)/(size_t)sy) return 0;
  c->src=src; c->sx=sx; c->sy=sy;
  int w=sx,h=sy;
  for (int k=0;k<RFPEAK_LEVELS;k++) {
    int step=k?2:8;
    int nw=w/step,nh=h/step;
    if (!nw || !nh) break;
    float *v=malloc((size_t)nw*nh*sizeof(float));
    if (!v) break;
    const float *in=k?c->v[k-1]:src;
    for (int y=0;y<nh;y++) for (int x=0;x<nw;x++) {
      float m=-INFINITY;
      for (int j=0;j<step;j++) for (int i=0;i<step;i++)
        m=rfpeak_max(m,in[(size_t)(y*step+j)*w+x*step+i]);
      v[(size_t)y*nw+x]=m;
    }
    c->v[k]=v; c->w[k]=nw; c->h[k]=nh; c->n++;
    w=nw; h=nh;
  }
  return c->n>0;
}
/* Partition a query into a tiled interior and exact raw boundary strips. */
static inline float rfpeak_query(const struct rfpeak_cache *c,int xa,int xb,int ya,int yb,int k)
{
  float m=-INFINITY;
  if (xa>=xb || ya>=yb) return m;
  if (k<0) {
    for (int y=ya;y<yb;y++) for (int x=xa;x<xb;x++)
      m=rfpeak_max(m,c->src[(size_t)y*c->sx+x]);
    return m;
  }
  while (k>=0 && ((8<<k)>xb-xa || (8<<k)>yb-ya)) k--;
  if (k<0) return rfpeak_query(c,xa,xb,ya,yb,-1);
  int t=8<<k;
  int l=xa/t+(xa%t!=0),r=xb/t,b=ya/t+(ya%t!=0),u=yb/t;
  if (l>=r || b>=u) return rfpeak_query(c,xa,xb,ya,yb,k-1);
  for (int y=b;y<u;y++) for (int x=l;x<r;x++)
    m=rfpeak_max(m,c->v[k][(size_t)y*c->w[k]+x]);
  m=rfpeak_max(m,rfpeak_query(c,xa,xb,ya,b*t,k-1));
  m=rfpeak_max(m,rfpeak_query(c,xa,xb,u*t,yb,k-1));
  m=rfpeak_max(m,rfpeak_query(c,xa,l*t,b*t,u*t,k-1));
  return rfpeak_max(m,rfpeak_query(c,r*t,xb,b*t,u*t,k-1));
}

/* Source cells have edges at integer world coordinates. Output cells
 * cover the same extent; include every source cell with positive overlap. */
static inline float *rfpeak_resample(const struct rfpeak_cache *cache,const float *src, int sx, int sy,
                            int x0, int x1, int y0, int y1,
                            int nx, int ny, float missing)
{
  if (!src || sx<1 || sy<1 || x0<0 || y0<0 || x1>sx || y1>sy ||
      x1<=x0 || y1<=y0 || nx<1 || ny<1 || nx>x1-x0 || ny>y1-y0 ||
      (size_t)sx>SIZE_MAX/sizeof(float)/(size_t)sy ||
      (size_t)nx>SIZE_MAX/sizeof(float)/(size_t)ny) return NULL;
  float *out=malloc((size_t)nx*ny*sizeof(float));
  if (!out) return NULL;
  int w=x1-x0,h=y1-y0;
  for (int j=0;j<ny;j++) {
    int ya=y0+(int)((int64_t)j*h/ny);
    int yb=y0+(int)(((int64_t)(j+1)*h+ny-1)/ny);
    for (int i=0;i<nx;i++) {
      int xa=x0+(int)((int64_t)i*w/nx);
      int xb=x0+(int)(((int64_t)(i+1)*w+nx-1)/nx);
      float peak=-INFINITY;
      if (cache && cache->src==src && cache->sx==sx && cache->sy==sy)
        peak=rfpeak_query(cache,xa,xb,ya,yb,cache->n-1);
      else
        for (int y=ya;y<yb;y++)
          for (int x=xa;x<xb;x++)
            peak=rfpeak_max(peak,src[(size_t)y*sx+x]);
      out[(size_t)j*nx+i]=isfinite(peak)?peak:missing;
    }
  }
  return out;
}
static inline float *rfpeak(const float *src,int sx,int sy,int x0,int x1,int y0,int y1,int nx,int ny,float missing)
{ return rfpeak_resample(NULL,src,sx,sy,x0,x1,y0,y1,nx,ny,missing); }
#endif
