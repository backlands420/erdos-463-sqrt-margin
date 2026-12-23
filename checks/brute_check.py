"""Direct-from-definition checks (pure Python, no code shared with the C programs).
1. Least prime factors from a sieve, cross-checked by trial division; F(n) and A(n) from the definitions
   for random n < 3000 compared with the incremental versions.
2. Published facts up to 3*10^5: F(n) <= n for exactly 100 n (last 267680); A(n) = 0 for exactly 90 n (last 19380).
3. Random spot checks: 300 random n in [10^11, 10^17] for each of F and A have a semiprime witness with
   margin 0.8*sqrt(n), found by a fresh search with deterministic Miller-Rabin.
Usage: python3 brute_check.py [seed]   (several minutes)
"""
import math, random, sys
def lpf(m):
    if m%2==0: return 2
    f=3
    while f*f<=m:
        if m%f==0: return f
        f+=2
    return m
def is_comp(m): return m>3 and lpf(m)<m
def F(n): return max(m+lpf(m) for m in range(4,n) if is_comp(m))
def A(n):
    best=0
    d=1
    while d*d+d+1<=n:
        if is_comp(n+d) and lpf(n+d)>d: best=d
        d+=1
    return best
def mr(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def main():
    # 1 + 2: sieve-free but fast enough incremental versions up to N
    N=300000
    sp=list(range(N+700)); 
    for i in range(2,int((N+700)**.5)+1):
        if sp[i]==i:
            for j in range(i*i,N+700,i):
                if sp[j]==j: sp[j]=i
    # cross-check sieve lpf with trial division on a sample
    for m in random.sample(range(4,N),2000): assert sp[m]==lpf(m)
    Fm=0; bad=[]
    for n in range(5,N+1):
        # F(n) uses m<n
        m=n-1
        if sp[m]<m and m+sp[m]>Fm: Fm=m+sp[m]
        if Fm<=n: bad.append(n)
    zeros=[]
    for n in range(1,N+1):
        a=0; d=1
        while d*d+d+1<=n:
            m=n+d
            if sp[m]<m and sp[m]>d: a=d
            d+=1
        if a==0: zeros.append(n)
    for n in random.sample(range(5,3000),200): 
        assert (F(n)<=n)==(n in bad), n
        assert (A(n)==0)==(n in zeros), n
    print("F bad n <= %d: count %d, last %d" % (N,len(bad),bad[-1]))
    print("A zeros n <= %d: count %d, last %d" % (N,len(zeros),zeros[-1]))
    assert len(bad)==100 and bad[-1]==267680 and len(zeros)==90 and zeros[-1]==19380
    # 3: random spot checks of the margin statements with c=4/5 well inside [1e11,1e17]
    random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
    for mode in "FA":
        for _ in range(300):
            n=random.randrange(10**11,10**17)
            c2=(4,5); r=math.isqrt(n-1) if mode=="F" else math.isqrt(n)
            ok=False
            while r>2:
                if mr(r):
                    if mode=="F":
                        s=(n-1)//r; m=r*s; T=m+r-n
                    else:
                        s=-(-n//r); m=r*s; T=m-n
                        if T>r-1: r-=1; continue
                    if s>=r and T>0 and 16*n<=25*T*T and mr(s): ok=True; break
                if 16*n>25*r*r: break
                r-=1
            assert ok, (mode,n)
        print("spot check %s: 300 random n in [1e11,1e17] have a semiprime witness with margin 0.8*sqrt(n)"%mode)
    print("ALL PYTHON CHECKS PASSED")
main()
