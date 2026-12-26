#!/usr/bin/env python3
"""Independent exact checks: use full signed frame, tuples and set membership."""
from math import gcd, lcm
from itertools import islice, cycle
import csv

def simulate(n, steps):
    p = [0]*n
    frame = list(range(1,n+1))
    black = set()
    word = bytearray()
    for t in range(steps):
        key = tuple(p)
        if key in black:
            word.append(1); black.remove(key)
            frame = [-frame[1], *frame[2:], frame[0]]
        else:
            word.append(0); black.add(key)
            frame = [*frame[1:], -frame[0]]
        v=frame[0]
        p[abs(v)-1] += 1 if v>0 else -1
    return word

def frame_order(n, word):
    f=list(range(1,n+1))
    for b in word:
        f = [-f[1], *f[2:], f[0]] if b else [*f[1:], -f[0]]
    seen=set(); factors=[]
    # f is the signed permutation in column notation.
    for i in range(n):
        if i in seen:continue
        sign=1; j=i; m=0
        while j not in seen:
            seen.add(j); v=f[j]; sign*=1 if v>0 else -1
            j=abs(v)-1; m+=1
        assert j==i
        factors.append(m*(2 if sign<0 else 1))
    return lcm(*factors)

def word_period(w):
    # KMP prefix function; cyclic period must divide |w|.
    pi=[0]*len(w)
    for i in range(1,len(w)):
        j=pi[i-1]
        while j and w[i]!=w[j]:j=pi[j-1]
        if w[i]==w[j]:j+=1
        pi[i]=j
    p=len(w)-pi[-1]
    return p if len(w)%p==0 else len(w)

def check(n):
    T=16*n*n-8*n+2; Q=14*n*n+44*n+10
    w=simulate(n,T+3*Q)
    tail=w[T:T+Q]
    assert w[T:]==tail*3
    assert word_period(tail)==Q
    assert w[T-1]!=w[T+Q-1]
    p=Q*frame_order(n,tail)
    assert p==Q*n//gcd(n,10)*(2 if n%5==0 else 1)
    return n,T,Q,p,'passed'
if __name__=='__main__':
    out=csv.writer(__import__('sys').stdout);out.writerow(['n','T','Q','P','status'])
    for n in [10,*range(12,26),37,50]:
        out.writerow(check(n))
