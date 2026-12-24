"""Referee: constraint generator from the definition. For m, reps(m)={m//p : p prime, p|m, m//p<=N}."""
import json,sys
from math import gcd
from fractions import Fraction
from collections import defaultdict
from itertools import combinations
def sieve(n):
    s=bytearray([1])*(n+1); s[0:2]=b'\0\0'
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytes(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def sets(N,r):
    """all maximal S_m with |S_m|>r. Direct: loop over all p*a, primes p up to N (p>N can only give single reps of m
    since p|b<=N otherwise)."""
    d=defaultdict(list)
    for p in sieve(N):
        for a in range(1,N+1): d[p*a].append(a)
    out={frozenset(v) for v in d.values() if len(v)>r}
    return out
def sets_fast(N,r,primes):
    """same via growing m: factor-based; m must have >=r+1 distinct primes q with m/q<=N. m=a*p where a<=N; choose p the least
    prime of m with... enumerate a as the LARGEST admissible rep? simply: for each a, primes p of candidate m=a*p with p<=max prime factor bound."""
    # m has another rep b=m/q => q | a. For m with >r reps, r of whose primes divide any given rep a. take a = m/p with p the smallest prime of m
    # => a<=N has >=r distinct primes all > p (when p^2 !| m: or p itself).
    spf=list(range(N+1))
    for p in primes:
        if p*p>N:break
        for k in range(p*p,N+1,p):
            if spf[k]==k: spf[k]=p
    out=set()
    for a in range(2,N+1):
        fs=[];x=a
        while x>1:
            q=spf[x];fs.append(q)
            while x%q==0:x//=q
        if len(fs)<r: continue
        for p in primes:
            if sum(q>p for q in fs)<r: break
            m=a*p; S=frozenset(m//q for q in set(fs)|{p} if m//q<=N)
            if len(S)>r: out.add(S)
    return out
def bad(N,r,A):
    """definition-level check: True if some m has > r reps with a in A"""
    c=defaultdict(int)
    for p in sieve(N):
        for a in A:
            c[p*a]+=1
    return max(c.values())>r
if __name__=="__main__":
    P=sieve(10000)
    for r in (2,3,4):
        for N in (30,100,210,500,1155,1500): 
            assert sets(N,r)==sets_fast(N,r,P),(r,N)
    for r,N in ((2,500),(3,3000),(4,10000)):
        C=sets_fast(N,r,P); V=set().union(*C); cl={frozenset(c) for S in C for c in combinations(sorted(S),r+1)}
        from collections import Counter
        print(r,N,"constraints",len(C),"vars",len(V),"clauses",len(cl),Counter(map(len,C)))
        # components
        par={v:v for v in V}
        def f(x):
            while par[x]!=x: par[x]=par[par[x]];x=par[x]
            return x
        for S in C:
            S=list(S)
            for y in S[1:]: par[f(y)]=f(S[0])
        print(" comps",Counter(Counter(f(v) for v in V).values()))
