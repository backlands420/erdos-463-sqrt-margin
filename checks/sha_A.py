# Independent numpy recomputation of A(1..10^7) and comparison with the SHA-256 published in
# erdosproblemaday.com/report/463 (little-endian uint32): 652ab07e...b155
import numpy as np, hashlib, math
N=10**7; M=N+math.isqrt(N)+3
lpf=np.zeros(M+1,dtype=np.int64)
for p in range(2,math.isqrt(M)+1):
    if lpf[p]==0:
        seg=lpf[p*p::p]; mask=seg==0; seg[mask]=p; lpf[p*p::p]=seg
m=np.nonzero(lpf)[0]; p=lpf[m]; st=m-p+1
keep=st<=N; st=st[keep]; mm=m[keep]
start_max=np.zeros(N+1,dtype=np.int64); np.maximum.at(start_max,st,mm)
fur=np.maximum.accumulate(start_max)
n=np.arange(N+1); A=np.where(fur>n,fur-n,0)[1:]
h=hashlib.sha256(A.astype('<u4').tobytes()).hexdigest()
print(h, "MATCH" if h=="652ab07ef4a45ebfab65468ffb2d8494a82a63864b09ba85088d28126bc9b155" else "MISMATCH")
print("zeros",int((A==0).sum()),"min on [1e6,1e7]",int(A[10**6-1:].min()))
