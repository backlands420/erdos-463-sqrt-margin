// Exact computation of G(n)=F(n)-n (#385/#430) and A(n) (#463) on [lo,hi).
// F(n)=max{m+p(m): m<n composite}; A(n)=max{d>=1: n+d composite, p(n+d)>d} (0 if none).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef uint64_t u64; typedef uint32_t u32;
static u32 *pr; static long npr;
#define SEG (1<<20)
#define NC 6
static const double CS[NC]={0.3,0.4,0.5,0.6,0.7,0.8};
typedef struct { u64 a,b;
  // F stats
  long badF; u64 lastbadF; u64 lastF[NC]; double minFr[64]; u64 argFr[64]; long long minFd[20]; u64 argFd[20];
  // A stats
  long zeroA; u64 lastzeroA; u64 lastA[NC]; double minAr[64]; u64 argAr[64]; long long minAd[20]; u64 argAd[20];
  u64 hashF,hashA;
} job;
static u64 isq(u64 x){u64 r=(u64)sqrtl((long double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r;}
static int lg2(u64 x){return 63-__builtin_clzll(x);}
static int lg10(u64 x){int k=0; while(x>=10){x/=10;k++;} return k;}
static void sieve_seg(u64 L,u64 R,u32*lpf){ // lpf[i] for m=L+i, 0 if prime (or <2)
  memset(lpf,0,(R-L)*4); u64 lim=isq(R-1);
  for(long i=0;i<npr && pr[i]<=lim;i++){u64 p=pr[i]; u64 s=(L+p-1)/p*p; if(s<p*p)s=p*p;
    for(u64 m=s;m<R;m+=p){u32*q=&lpf[m-L]; if(!*q)*q=(u32)p;}}
}
static void* run(void*vp){ job*J=vp; u64 a=J->a,b=J->b;
  for(int i=0;i<64;i++){J->minFr[i]=1e300;J->minAr[i]=1e300;} for(int i=0;i<20;i++){J->minFd[i]=1LL<<62;J->minAd[i]=1LL<<62;}
  u32*lpf=malloc(SEG*4);
  // ---- F part: n in [a,b): need m in [a - sqrt(b)-2, b)
  u64 w=isq(b)+3; u64 m0 = a>w? a-w:2; u64 Fmax=0; // running max of m+p(m) over composite m < current n
  J->hashF=1469598103934665603ULL; J->hashA=1469598103934665603ULL;
  for(u64 L=m0; L<b; L+=SEG){ u64 R=L+SEG; if(R>b)R=b; sieve_seg(L,R,lpf);
    for(u64 m=L;m<R;m++){ u64 n=m; // first evaluate F(n) for n=m (uses m'<n), then add m
      if(n>=a && n>=5){ long long G=(long long)Fmax-(long long)n; double sq=sqrt((double)n);
        if(G<=0){J->badF++; J->lastbadF=n;}
        for(int c=0;c<NC;c++) if((double)G<CS[c]*sq) J->lastF[c]=n;
        int k=lg2(n); double r=G/sq; if(r<J->minFr[k]){J->minFr[k]=r;J->argFr[k]=n;}
        int d=lg10(n); if(G<J->minFd[d]){J->minFd[d]=G;J->argFd[d]=n;}
        J->hashF=(J->hashF^(u64)G)*1099511628211ULL; }
      u32 p=lpf[m-L]; if(p && m+p>Fmax) Fmax=m+p; } }
  // ---- A part: n in [a,b): m in (n, n+sqrt(n)+3]. bucket: start(m)=m-p+1 -> max m. Process m increasing; 
  // M(n)=max{m: start(m)<=n}; then valid iff M(n)>n. Since starts within sqrt(m) of m, keep rolling buffer.
  { u64 W=1ULL<<22; u64 mask=W-1; u64*bk=calloc(W,8); // bk[x&mask] = max m with start==x (for x in window)
    u64 mend=b+isq(b)+4; u64 n=a; u64 run_=0; // run_ = max m with start <= n-1 so far (over processed starts)
    // we need all m with start <= n processed: m <= n + p - 1 <= n+sqrt(m); process m up to n+w2 before finalizing n
    // initialize: starts < a matter too (m with start<a and m>a). include m from a-? : m>=a+1, start>= m - sqrt(m) ; so m from a.
    u64 mstart=a; 
    for(u64 L=mstart; L<mend; L+=SEG){ u64 R=L+SEG; if(R>mend)R=mend; sieve_seg(L,R,lpf);
      for(u64 m=L;m<R;m++){ u32 p=lpf[m-L]; if(!p) continue; u64 st=m-p+1; if(st<a) st=a; // starts below a just mean active at a
        if(st<n){ /* shouldn't happen: finalized already */ fprintf(stderr,"order err %llu\n",(unsigned long long)m); exit(1);} 
        if(bk[st&mask]<m) bk[st&mask]=m; }
      // finalize n while n + isq(n+...) +3 < R  (all m that could start<=n are < R)
      u64 lim = (R==mend)? b : R; 
      while(n<b && (R==mend || n + isq(n+isq(n)+4) + 4 < R)){ u64 v=bk[n&mask]; bk[n&mask]=0; if(v>run_) run_=v;
        u64 A = run_>n? run_-n:0; double sq=sqrt((double)n);
        if(n>=1){ if(A==0){J->zeroA++; J->lastzeroA=n;}
          for(int c=0;c<NC;c++) if((double)A<CS[c]*sq) J->lastA[c]=n;
          int k=lg2(n); double r=A/sq; if(r<J->minAr[k]){J->minAr[k]=r;J->argAr[k]=n;}
          int d=lg10(n); if((long long)A<J->minAd[d]){J->minAd[d]=A;J->argAd[d]=n;}
          J->hashA=(J->hashA^A)*1099511628211ULL; }
        n++; }
      (void)lim; }
    free(bk); }
  free(lpf); return 0; }
int main(int argc,char**argv){ u64 lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10); int T=argc>3?atoi(argv[3]):4; int CH=argc>4?atoi(argv[4]):T*8;
  u64 P=isq(hi+isq(hi)+10)+10; char*c=calloc(P+1,1); pr=malloc(sizeof(u32)*(P/2+10)); for(u64 i=2;i<=P;i++) if(!c[i]){pr[npr++]=i; for(u64 j=i*i;j<=P;j+=i)c[j]=1;}
  job*J=calloc(CH,sizeof(job)); for(int i=0;i<CH;i++){J[i].a=lo+(hi-lo)*i/CH; J[i].b=lo+(hi-lo)*(i+1)/CH;}
  // simple pool
  int next=0; pthread_t th[64]; 
  for(int base=0;base<CH;base+=T){ int k=0; for(int i=base;i<CH&&i<base+T;i++,k++) pthread_create(&th[k],0,run,&J[i]); for(int i=0;i<k;i++) pthread_join(th[i],0);} (void)next;
  long badF=0,zeroA=0; u64 lbF=0,lzA=0,lF[NC]={0},lA[NC]={0}; double mFr[64],mAr[64]; u64 aFr[64],aAr[64]; long long mFd[20],mAd[20]; u64 aFd[20],aAd[20];
  for(int i=0;i<64;i++){mFr[i]=mAr[i]=1e300;} for(int i=0;i<20;i++){mFd[i]=mAd[i]=1LL<<62;}
  for(int i=0;i<CH;i++){ badF+=J[i].badF; zeroA+=J[i].zeroA; if(J[i].lastbadF>lbF)lbF=J[i].lastbadF; if(J[i].lastzeroA>lzA)lzA=J[i].lastzeroA;
    for(int c=0;c<NC;c++){ if(J[i].lastF[c]>lF[c])lF[c]=J[i].lastF[c]; if(J[i].lastA[c]>lA[c])lA[c]=J[i].lastA[c]; }
    for(int k=0;k<64;k++){ if(J[i].minFr[k]<mFr[k]){mFr[k]=J[i].minFr[k];aFr[k]=J[i].argFr[k];} if(J[i].minAr[k]<mAr[k]){mAr[k]=J[i].minAr[k];aAr[k]=J[i].argAr[k];} }
    for(int k=0;k<20;k++){ if(J[i].minFd[k]<mFd[k]){mFd[k]=J[i].minFd[k];aFd[k]=J[i].argFd[k];} if(J[i].minAd[k]<mAd[k]){mAd[k]=J[i].minAd[k];aAd[k]=J[i].argAd[k];} } }
  printf("range [%llu,%llu)\nF: bad(G<=0)=%ld last=%llu\n",(unsigned long long)lo,(unsigned long long)hi,badF,(unsigned long long)lbF);
  for(int c=0;c<NC;c++) printf("F: last n with G < %.1f sqrt(n): %llu\n",CS[c],(unsigned long long)lF[c]);
  for(int k=0;k<20;k++) if(mFd[k]<(1LL<<62)) printf("F decade 1e%d: min G=%lld at n=%llu\n",k,mFd[k],(unsigned long long)aFd[k]);
  for(int k=0;k<64;k++) if(mFr[k]<1e299) printf("F dyadic 2^%d: min G/sqrt n=%.5f at n=%llu\n",k,mFr[k],(unsigned long long)aFr[k]);
  printf("A: zeros=%ld last=%llu\n",zeroA,(unsigned long long)lzA);
  for(int c=0;c<NC;c++) printf("A: last n with A < %.1f sqrt(n): %llu\n",CS[c],(unsigned long long)lA[c]);
  for(int k=0;k<20;k++) if(mAd[k]<(1LL<<62)) printf("A decade 1e%d: min A=%lld at n=%llu\n",k,mAd[k],(unsigned long long)aAd[k]);
  for(int k=0;k<64;k++) if(mAr[k]<1e299) printf("A dyadic 2^%d: min A/sqrt n=%.5f at n=%llu\n",k,mAr[k],(unsigned long long)aAr[k]);
  if(CH==1) printf("hashF=%016llx hashA=%016llx\n",(unsigned long long)J[0].hashF,(unsigned long long)J[0].hashA);
}
