/* Independent re-verification (written separately from cover.c).
   Statement checked, for every integer n in [N0, X], with c = P/Q:
     F-mode: there are primes r <= s with r*s < n and r*s + r - n >= c*sqrt(n)    (so F(n) - n >= c sqrt n)
     A-mode: there are primes r <= s with c*sqrt(n) <= r*s - n <= r - 1           (so A(n) >= c sqrt n)
   Differences from cover.c: own sieve (byte array over odd numbers), r scanned in decreasing
   order taking the FIRST admissible r (no "best of K"), coverage computed by binary search on
   the exact integer inequality, and every 4096th certificate re-tested with deterministic
   Miller-Rabin (64-bit bases) instead of the sieve. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>
typedef unsigned long long U; typedef unsigned __int128 W;
static U P,Q; static int MODE; static unsigned char *comp; static U LIM; static U *rp; static long nr;
static int prime_s(U v){ if(v<2) return 0; if(v%2==0) return v==2; return !comp[v>>1]; }
static U mulm(U a,U b,U m){ return (W)a*b%m; }
static U powm(U a,U e,U m){ U r=1; a%=m; while(e){ if(e&1) r=mulm(r,a,m); a=mulm(a,a,m); e>>=1;} return r; }
static int mr(U n){ if(n<2) return 0; static const U sp[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  U d=n-1; int s=0; while(!(d&1)){d>>=1;s++;} for(int i=0;i<12;i++){ U x=powm(sp[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int j=1;j<s;j++){ x=mulm(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
/* margin(n,T): c*sqrt(n) <= T  <=> P^2 n <= Q^2 T^2 */
static int margin(U n,U T){ return (W)P*P*n <= (W)Q*Q*(W)T*T; }
static U fl_sqrt(U v){ U lo=0,hi=4294967296ULL; while(hi-lo>1){ U mid=(lo+hi)/2; if((W)mid*mid<=v) lo=mid; else hi=mid; } return lo; }
typedef struct { U a,b; long blocks, mrchecks, bad; U badfirst; } T_;
static void *work(void *vp){ T_ *t=vp; U x=t->a; long cnt=0;
  while(x<=t->b){ U rmax=fl_sqrt(x); long lo=0,hi=nr; while(lo<hi){ long mid=(lo+hi)/2; if(rp[mid]<=rmax) lo=mid+1; else hi=mid; } long i=lo-1;
    U r=0,s=0,m=0,hiend=0; int found=0;
    for(; i>=0; i--){ r=rp[i]; if(!margin(x, r)) break; /* need r > c sqrt x at least */
      if(MODE=='F'){ s=(x-1)/r; m=r*s; if(s<r) continue; if(!margin(x, m+r-x)) continue; if(!prime_s(s)) continue;
        /* largest y with m+r-y >= c sqrt(y), y<=m+r : binary search */
        U L=x,H=m+r; while(L<H){ U mid=L+(H-L+1)/2; if(margin(mid,m+r-mid)) L=mid; else H=mid-1; } hiend=L; }
      else { s=(x+r-1)/r; m=r*s; if(s<r) continue; if(m-x>r-1) continue; if(m<x || !margin(x,m-x)) continue; if(!prime_s(s)) continue;
        U L=x,H=m; while(L<H){ U mid=L+(H-L+1)/2; if(margin(mid,m-mid)) L=mid; else H=mid-1; } hiend=L; }
      found=1; break; }
    if(!found){ t->bad++; if(!t->badfirst) t->badfirst=x; x++; continue; }
    if((++cnt & 4095)==0){ t->mrchecks++; if(!mr(r)||!mr(s)){ fprintf(stderr,"MR mismatch r=%llu s=%llu\n",r,s); exit(3);} }
    t->blocks++; x=hiend+1; }
  return 0; }
static T_ *GT; static int GCH, GNEXT=0; static pthread_mutex_t GM=PTHREAD_MUTEX_INITIALIZER;
static void *pool(void *u){ (void)u; for(;;){ pthread_mutex_lock(&GM); int i=GNEXT++; pthread_mutex_unlock(&GM); if(i>=GCH) return 0; work(&GT[i]);
  fprintf(stderr,"chunk %d done: blocks=%ld uncovered=%ld\n",i,GT[i].blocks,GT[i].bad); } }
int main(int argc,char**argv){ MODE=argv[1][0]; P=strtoull(argv[2],0,10); Q=strtoull(argv[3],0,10); U N0=strtoull(argv[4],0,10), X=strtoull(argv[5],0,10); int TH=atoi(argv[6]); int CH=atoi(argv[7]);
  U rlim=fl_sqrt(X)+2; LIM = (U)((double)Q/P*(double)fl_sqrt(X))+64; if(LIM<rlim) LIM=rlim;
  comp=calloc(LIM/2+2,1); for(U p=3;p*p<=LIM;p+=2) if(!comp[p>>1]) for(U q=p*p;q<=LIM;q+=2*p) comp[q>>1]=1;
  rp=malloc(sizeof(U)*(rlim/2+64)); rp[nr++]=2; for(U p=3;p<=rlim;p+=2) if(!comp[p>>1]) rp[nr++]=p;
  T_ *t=calloc(CH,sizeof(T_)); U span=(X-N0+1)/CH; for(int i=0;i<CH;i++){ t[i].a=N0+span*i; t[i].b=(i==CH-1)?X:N0+span*(i+1)-1; }
  GT=t; GCH=CH; pthread_t th[64]; for(int k=0;k<TH;k++) pthread_create(&th[k],0,pool,0); for(int k=0;k<TH;k++) pthread_join(th[k],0);
  long B=0,M=0,BAD=0; U bf=0; for(int i=0;i<CH;i++){ B+=t[i].blocks; M+=t[i].mrchecks; BAD+=t[i].bad; if(t[i].badfirst&&(!bf||t[i].badfirst<bf)) bf=t[i].badfirst; }
  printf("check mode=%c c=%llu/%llu [%llu,%llu]: blocks=%ld MRspotchecks=%ld uncovered=%ld first_uncovered=%llu => %s\n",MODE,P,Q,N0,X,B,M,BAD,bf, BAD?"NOT VERIFIED":"VERIFIED");
  return BAD?1:0; }
