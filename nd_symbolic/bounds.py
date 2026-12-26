"""Algebraic checks used in the proof of the uniform collision cutoff."""
from stages import *
from math import gcd
assert N0==21
q,F=stages(gaps());t,Ft=stages(transient(),True)
def evalf(f,N):
 h,seg=f
 sw=[next((s,w) for a,s,w in reversed(seg) if a.val(N)<=i) for i in range(N)]
 return h.val(N),sw
assert F[0]==aa(10)
assert F[1]==[(aa(0),1,-2),(aa(1),-1,1),(aa(2),-1,-1),(aa(3),1,-1),(aa(4),-1,-3),(aa(5),1,-3),(aa(7),-1,-1),(aa(8),1,-1),(aa(11),1,-2),(n-4,-1,2),(n-3,1,0),(n-2,-1,0),(n-1,1,-2)]
assert min(w for f,*_ in q for _,s,w in f[1])==-4
assert max(w for f,*_ in q for _,s,w in f[1])==2
assert min(w for f,*_ in t for _,s,w in f[1])==-5
assert max(w for f,*_ in t for _,s,w in f[1])==2
assert min(w for _,s,w in Ft[1])==-4 and max(w for _,s,w in Ft[1])==0
def inv_l(N):
 _,sw=evalf(F,N)
 l=[0]*N;l[0]=1;m=N//gcd(N,10);i=0
 for _ in range(m-1):
  k=(i+10)%N;l[k]=l[i]*sw[k][0];i=k
 assert all(l[(i+10)%N]*sw[(i+10)%N][0]==l[i] for i in range(N))
 return l,sum(x*w for x,(_,w) in zip(l,sw))
for N in range(21,31):
 l,a=inv_l(N);ll,aa1=inv_l(N+10)
 # Insertion at 11 splits each old edge from 1,...,10, preserving existing signs.
 # Algebraically valid because all inserted coordinates are in the uniform interval [11,n-4).
 assert ll[:11]==l[:11] and ll[21:]==l[11:]
 assert ll[11:21]==l[1:11]
 inc=-2*sum(l[1:11])
 assert aa1-a==inc==(-4 if N%2 else -2)
 print(N,N//gcd(N,10),a,inc)
for N in range(101,111):
 l,a=inv_l(N);m=N//gcd(N,10)
 assert a<0 and -3*a>=m
 assert 3*(4 if N%2 else 2)>=10//gcd(N,10)
print('projection bound established via ten-coordinate insertion; n>=101')
# Prefix/partial bounds: Q coordinates [-6,4]; transient in T frame [-8,8].
# Projection rules out Q-to-Q lags >30 and Q-to-transient lags >42.
# In n>=451, i=11+10*(k-1) is in the uniform bulk for every 1<=k<=42.
assert 11+10*(42-1)<451-4
assert 4-2*6 < -6 and 4-2*7 < -8
print('collision cutoff for n>=451: Q lags <=5; transient k<=6')
