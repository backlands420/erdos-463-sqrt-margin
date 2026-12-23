// Greedy semiprime cover certifying, for every n in [N0,X]:
//  mode F (#385/#430): exists primes r<=s, m=r*s<n, m+r-n >= c*sqrt(n)   => F(n)-n >= c*sqrt(n)
//  mode A (#463):      exists primes r<=s, m=r*s, c*sqrt(n) <= m-n <= r-1 => A(n) >= c*sqrt(n)
// c = ca/cb rational. Exact integer arithmetic (__int128) for all certificate inequalities.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 ca,cb; static char mode; static u64 *pr; static long npr; static uint8_t *bm; static u64 SMAX;
static int isp(u64 s){ if(s<2) return 0; if(s==2) return 1; if(!(s&1)) return 0; return (bm[s>>4]>>((s>>1)&7))&1; }
static u64 isq(u64 x){u64 r=(u64)sqrtl((long double)x); while((u128)r*r>x) r--; while((u128)(r+1)*(r+1)<=x) r++; return r;}
// c*sqrt(y) <= T  <=>  ca^2*y <= cb^2*T^2
static int okmargin(u64 y,u64 T){ return (u128)ca*ca*y <= (u128)cb*cb*(u128)T*T; }
// largest y with y + c*sqrt(y) <= S, i.e. c*sqrt(y) <= S-y
static u64 ymax(u64 S){ double c=(double)ca/cb; double t=(-c+sqrt(c*c+4.0*(double)S))/2.0; u64 y=(u64)(t*t); 
  while(y>0 && !(y<=S && okmargin(y,S-y))) y--; while(y+1<=S && okmargin(y+1,S-(y+1))) y++; return y; }
static long upper_idx(u64 v){ long lo=0,hi=npr; while(lo<hi){long mid=(lo+hi)/2; if(pr[mid]<=v) lo=mid+1; else hi=mid;} return lo-1; } // last idx with pr<=v
typedef struct{u64 a,b; long steps,fails,fullscans; u64 hash; u64 firstfail,lastfail; long maxscan; double minadv;} job;
static int K=64;
static void* run(void*vp){ job*J=vp; u64 x=J->a; J->hash=1469598103934665603ULL; J->minadv=1e300;
  while(x<=J->b){ u64 sx=isq(x-1); long i=upper_idx(sx); u64 best=0,br=0,bs=0; long scanned=0; int full=0;
    for(;;){ for(; i>=0; i--){ u64 r=pr[i]; if((u128)ca*ca*x >= (u128)cb*cb*(u128)r*r) { i=-1; break; } // r <= c sqrt(x): useless
        scanned++; u64 s,m,S;
        if(mode=='F'){ s=(x-1)/r; m=r*s; S=m+r; } else { s=(x+r-1)/r; m=r*s; S=m; if(m<x){ continue; } }
        if(s<r || !isp(s)) { if(!full && scanned>=K && best) break; continue; }
        if(S>x && okmargin(x,S-x) && S>best){best=S;br=r;bs=s;}
        if(!full && scanned>=K && best) break; }
      if(best) break; if(full) break; full=1; J->fullscans++; i=upper_idx(sx); }
    if(scanned>J->maxscan) J->maxscan=scanned;
    u64 y = best? ymax(best):0;
    if(!best || y<x){ J->fails++; if(!J->firstfail) J->firstfail=x; J->lastfail=x; x++; continue; }
    // independent re-check of the certificate at both ends of the covered block [x,y]
    { u64 m=br*bs; if(mode=='F'){ if(!(m<x && m+br>y && okmargin(y,m+br-y))) {fprintf(stderr,"BUG F\n");exit(2);} }
      else { if(!(m-br+1<=x && m>y && okmargin(y,m-y) && m-x<=br-1)) {fprintf(stderr,"BUG A\n");exit(2);} } }
    double adv=(double)(y-x+1)/sqrt((double)x); if(adv<J->minadv) J->minadv=adv;
    J->hash=(J->hash^br)*1099511628211ULL; J->hash=(J->hash^bs)*1099511628211ULL;
    J->steps++; x=y+1; }
  return 0; }
static job*G_J; static int G_CH; static int G_next=0, G_done=0; static pthread_mutex_t G_mu=PTHREAD_MUTEX_INITIALIZER;
static void* worker(void*u){ (void)u; for(;;){ pthread_mutex_lock(&G_mu); int i=G_next++; pthread_mutex_unlock(&G_mu); if(i>=G_CH) return 0; run(&G_J[i]);
  pthread_mutex_lock(&G_mu); G_done++; fprintf(stderr,"chunks %d/%d (chunk %d: steps=%ld fails=%ld hash=%016llx)\n",G_done,G_CH,i,G_J[i].steps,G_J[i].fails,(unsigned long long)G_J[i].hash); pthread_mutex_unlock(&G_mu);} }
int main(int argc,char**argv){ mode=argv[1][0]; ca=strtoull(argv[2],0,10); cb=strtoull(argv[3],0,10); u64 N0=strtoull(argv[4],0,10), X=strtoull(argv[5],0,10); int T=atoi(argv[6]); int CH=atoi(argv[7]); if(argc>8) K=atoi(argv[8]);
  SMAX = (u64)((double)cb/ca*sqrt((double)X))+1000; u64 RMAX=isq(X)+10;
  bm=calloc(SMAX/16+2,1); // odd-only bitmap, bit set = prime
  memset(bm,0xff,SMAX/16+2); bm[0]&=~1; // 1 not prime
  for(u64 p=3;p*p<=SMAX;p+=2) if((bm[p>>4]>>((p>>1)&7))&1) for(u64 q=p*p;q<=SMAX;q+=2*p) bm[q>>4]&=~(1<<((q>>1)&7));
  pr=malloc(sizeof(u64)*(RMAX/2+100)); pr[npr++]=2; for(u64 p=3;p<=RMAX;p+=2) if(isp(p)) pr[npr++]=p;
  job*J=calloc(CH,sizeof(job)); for(int i=0;i<CH;i++){ J[i].a=N0+(u64)((long double)(X-N0)*i/CH); J[i].b=(i==CH-1)?X:N0+(u64)((long double)(X-N0)*(i+1)/CH)-1; }
  pthread_t th[64]; G_J=J; G_CH=CH; for(int k=0;k<T;k++) pthread_create(&th[k],0,worker,0); for(int k=0;k<T;k++) pthread_join(th[k],0);
  long st=0,fa=0,fs=0,ms=0; u64 ff=0,lf=0,h=1469598103934665603ULL; double ma=1e300;
  for(int i=0;i<CH;i++){ st+=J[i].steps; fa+=J[i].fails; fs+=J[i].fullscans; if(J[i].maxscan>ms) ms=J[i].maxscan; if(J[i].firstfail&&(!ff||J[i].firstfail<ff)) ff=J[i].firstfail; h=(h^J[i].hash)*1099511628211ULL; if(J[i].minadv<ma) ma=J[i].minadv; if(J[i].lastfail>lf) lf=J[i].lastfail; }
  printf("mode=%c c=%llu/%llu range=[%llu,%llu] chunks=%d K=%d\nsteps=%ld fails=%ld firstfail=%llu lastfail=%llu fullscans=%ld maxscan=%ld minadv/sqrt=%.4f hash=%016llx\n",mode,(unsigned long long)ca,(unsigned long long)cb,(unsigned long long)N0,(unsigned long long)X,CH,K,st,fa,(unsigned long long)ff,(unsigned long long)lf,fs,ms,ma,(unsigned long long)h);
  return fa?1:0; }
