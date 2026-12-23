# Erdős Problem #463 — A(n) ≥ 0.8·√n for every n from 11,610,439,459 to 10^17

Problem #463 asks whether there is a function f(n) → ∞ such that, for all large n, some composite m satisfies
n + f(n) < m < n + p(m), where p(m) is the least prime factor of m. Equivalently (as in the
[working report of erdosproblemaday.com](https://erdosproblemaday.com/report/463)), with

A(n) = max{ d ≥ 1 : n + d is composite and p(n + d) > d }   (0 if there is none),

the question is whether A(n) → ∞. Trivially A(n) < √n + 1 for every n.

**This repository does not solve the problem.** It is a finite computational result (PARTIAL),
far beyond the previously published ranges (exhaustive up to 10^7 on erdosproblemaday.com, up to 4·10^9 in
M. Tong's preprint hexagon:2611.01517, and exact G(n) = A(n) for n < 2^34 ≈ 1.7·10^10 in
[josecox13/erdos-463-partial](https://github.com/josecox13/erdos-463-partial), submission nee63j on erdosproblemaday.com,
whose dyadic minima of A(n)/√n climb to 0.788, consistent with our sharp threshold 0.78782 at n = 11,610,439,458).

## Result

**Theorem (computer-assisted).**

1. A(n) ≥ 0.7·√n for every integer n with 646,677,211 ≤ n ≤ 10^17.
2. A(n) ≥ 0.8·√n for every integer n with 11,610,439,459 ≤ n ≤ 10^17.
3. Both thresholds are sharp: A(646,677,210) < 0.7·√646,677,210 and A(11,610,439,458) = 84,889 < 0.8·√11,610,439,458 (ratio 0.78782).
4. In particular A(n) > 0 for all 19,380 < n ≤ 10^17 (the last zero is n = 19,380, as already known).

So along the whole range the forward witness is a semiprime at distance between 0.8√n and √n above n, the
behaviour predicted by Tong's almost-all theorem (f(n) = (1 − o(1))√n outside a density-zero set); no exceptions
appear pointwise.

## How it is proved

* **Exact part, n ≤ 2·10^10** (`src/exact.c`): segmented least-prime-factor sieve; A(n) computed exactly for every n
  with the bucket/prefix-maximum rule (a composite m with p(m)=p serves exactly the n with m − p + 1 ≤ n ≤ m − 1, with
  score m − n). Output: `results/exact_1e10.txt`, `results/exact_1e10_2e10.txt`.
  Reproduces every published figure: 90 zeros, last 19,380; minimum 227 on [10^6, 10^7] at n = 1,094,232;
  the SHA-256 of (A(1),…,A(10^7)) published on erdosproblemaday.com (`652ab07e…b155`, recomputed by `checks/sha_A.py`);
  Tong's minimum 0.705 for A(n)/√n on (10^9, 4·10^9] (here 0.70497 at n = 1,121,362,804).
* **Certificate part, 2·10^10 ≤ n ≤ 10^17** (`src/cover.c`): a greedy chain of semiprime certificates. A pair of primes
  r ≤ s with m = r·s gives p(m) = r and certifies every n with c·√n ≤ m − n ≤ r − 1, hence A(n) ≥ m − n ≥ c·√n.
  The program picks, for the current uncovered n, a certificate reaching as far as possible, checks the block
  [x, y] it covers with exact integer arithmetic (c√y ≤ T ⇔ 16·y ≤ 25·T²) and moves on. The run starts at 10^10 and covers every integer up to 10^17
  with c = 4/5 except 1,313 (`results/cover_A.txt`: 3,855,413,903 certificates); those 1,313 are exactly [11,610,438,146, 11,610,439,458], inside the exact range, where A(n) < 0.8√n really holds).
* **Independent re-verification** (`checks/check.c`): written separately — own byte sieve, primes r scanned
  downward taking the first admissible one (a different cover), block ends by binary search on the exact inequality,
  and every 4096th certificate re-tested by deterministic Miller–Rabin (12 prime bases). It re-covers [2·10^10, 10^17] with its own chain of 3,854,764,472 blocks and no uncovered integer (`results/check_A.txt`).
* **Second session** (another Claude session, on another machine): it re-ran `checks/check.c` (threads removed, otherwise
  unchanged) on [2·10^10, 10^13]: 46,779,137 blocks, no uncovered integer (`results/check_A_second_session_1e13.txt`).
  It then re-ran the full range [2·10^10, 10^17] (245 min): no uncovered integer (`results/check_A_second_session_full.txt`). Its block
  counter is a 32-bit int and printed −440,202,824, which is 3,854,764,472 − 2^32, the same block count as above.
* **Python checks from the definition** (`checks/brute_check.py`): brute-force A(n) for small n, the known zeros,
  and random spot checks n ∈ [10^11, 10^17] with Miller–Rabin.

Monotonicity used for a block: T(n) = m − n decreases and c√n increases, so the margin only has to be checked at the
right end y; m − n ≤ r − 1 only at the left end x.

## Reproduce

```
gcc -O2 -march=native -o exact src/exact.c -lpthread -lm
./exact 1 10000000001 4 64            # ~2 min on 4 cores
./exact 10000000000 20000000001 4 32
gcc -O2 -march=native -o cover src/cover.c -lpthread -lm
./cover A 4 5 10000000000 100000000000000000 4 256        # about 95 min on 4 cores
gcc -O2 -march=native -o check checks/check.c -lpthread
./check A 4 5 20000000000 100000000000000000 4 256        # about 67 min on 4 cores (3,854,764,472 blocks, 940,978 Miller-Rabin spot checks)
python3 checks/sha_A.py ; python3 checks/brute_check.py
```

## Honest limits

* Finite range only; nothing here proves A(n) → ∞. The obstruction (worst-case short-interval rough semiprimes,
  the parity barrier) is described in the erdosproblemaday report and in Tao's post on #385.
* Primality inside the cover relies on a sieve (bitmap) checked against a second independent sieve and sampled
  Miller–Rabin; no human has checked the run. Computations were done with Claude (Anthropic); a separate Claude instance reviewed the code blind (no access to the conclusions) and found
  no error in the certificate logic.
