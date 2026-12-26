from dataclasses import dataclass
from collections import defaultdict
import os
N0=int(os.getenv("NMIN","21"))
@dataclass(frozen=True)
class A:
 a:int;b:int=0
 def __add__(s,t):
  t=aa(t);return A(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return A(-s.a,-s.b)
 def __sub__(s,t):return s+-aa(t)
 def __rsub__(s,t):return aa(t)+-s
 def __mul__(s,t):return A(s.a*t,s.b*t)
 __rmul__=__mul__
 def val(s,n=N0):return s.a*n+s.b
 def __lt__(s,t):
  r=s-aa(t)
  if r.val()<0:
   assert r.a<=0, (s,t,'lt changes')
   return True
  assert r.a>=0 or r.val()==0 and r.a==0,(s,t,'ge changes')
  return False
 def __le__(s,t):return not aa(t)<s
 def __repr__(s):return f'{s.a}n{"+%d"%s.b if s.b>=0 else s.b}' if s.a else str(s.b)
def aa(t):return t if isinstance(t,A) else A(0,t)
n=A(1)
z=aa(0)
def divmodn(x):
 x=aa(x);q=x.val()//N0;r=x-q*n
 assert z<=r and r<n,(x,q,r)
 return q,r
def norm(x):return divmodn(x)[1]
def get(f,i):
 for j,s,w in reversed(f[1]):
  if j<=i:return s,w
 raise RuntimeError((f,i))
def segments(cuts,fn):
 out=[]
 for i in sorted(set([z]+[norm(i) for i in cuts])):
  s,w=fn(i)
  if not out or out[-1][1:]!=(s,w):out.append((i,s,w))
 return out
def comp(g,f):
 h=norm(g[0]+f[0])
 def fn(i):
  sg,wg=get(g,i);sf,wf=get(f,norm(i-g[0]))
  return sg*sf,wg+sg*wf
 return h,segments([i for i,_,_ in g[1]]+[i+g[0] for i,_,_ in f[1]],fn)
def power(black,k):
 q,r=divmodn(k)
 def fn(i):
  j=norm(i-r)
  si=(-1 if (q+(norm(i-1)<r if black else i<r))%2 else 1)
  ci=-1 if black or i==z else 1
  cj=-1 if black or j==z else 1
  return si,(ci-si*cj)//2
 return r,segments([1,r,r+1],fn)
def gaps():
 L=2*n+1; M=2*n-1;K=2*n-2
 return [(L,n-6),(2,1),(M,1),(n+4,1),(M,3),(n+4,1),(K,1),(M,1),(n+4,1),(K,1),(1,1),(L,2*n-3),(1,1),(2,1),(M,2),(n+4,1),(M,1),(K,1),(n+4,1),(M,1),(K,1),(1,4),(L,2*n-6),(1,1),(2,1),(M,1),(n+4,1),(M,2),(n+3,1),(M,2),(n+3,1),(M,1),(K,1),(M,1),(n+5,1),(M,1),(K,1),(M,1),(n+5,1),(M,1),(2*n-3,1),(M,2),(n+7,1),(M,1),(2*n-3,1),(1,1),(L,2*n-3),(1,1),(3,1),(K,1),(2,1),(1,3)]
def run():
 f=(z,[(z,1,0)])
 for d,k in gaps():
  if d==2*n+1 or d==1:
   f=comp(f,power(True,k))
  else:
   gap=comp(power(True,1),power(False,d-1))
   for _ in range(k):f=comp(f,gap)
 return f
if __name__=='__main__':
 print(run())
