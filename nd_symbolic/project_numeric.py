from stages import *
import math
def numerical(f,N):
 h,seg=f
 s=[];w=[]
 for i in range(N):
  j=max(j for j,(a,_,_) in enumerate(seg) if a.val(N)<=i)
  s.append(seg[j][1]);w.append(seg[j][2])
 return h.val(N),s,w
def words(N):
 L=transient()
 t=[0]*(2*N)
 for d,k in L:
  t += ([1]+[0]*(d.val(N)-1 if isinstance(d,A) else d-1))*(k.val(N) if isinstance(k,A) else k)
 q=[]
 for d,k in gaps():q += ([1]+[0]*(d.val(N)-1 if isinstance(d,A) else d-1))*(k.val(N) if isinstance(k,A) else k)
 return t,q
def rangeL(w,l):
 x=0;lo=hi=0;h=0;s=[1]*len(l);N=len(l)
 for b in w:
  nx=(h+1)%N
  s[nx if b else h]*=-1
  x+=s[nx]*l[nx]
  lo=min(lo,x);hi=max(hi,x);h=nx
 return lo,hi,x
def project(N):
 _,Ft=stages(transient(),True);_,F=stages(gaps())
 _,s,w=numerical(F,N)
 l=[0]*N; i=0;l[i]=1
 for j in range(N//math.gcd(N,10)-1):
  k=(i+10)%N;l[k]=l[i]*s[k];i=k
 drift=sum(a*b for a,b in zip(l,w))
 t,q=words(N)
 lo,hi,e=rangeL(q,l);assert e==drift
 h1,s1,w1=numerical(Ft,N)
 ll=[s1[i]*l[(i-h1)%N] for i in range(N)]
 tlo,thi,te=rangeL(t,ll)
 # in T frame
 tlo-=te;thi-=te
 # drift negative
 assert drift<0
 print(N,drift,lo,hi,tlo,thi,'lag', (hi-lo)//abs(drift),'transient max k',(hi-tlo)//abs(drift))
if __name__=='__main__':
 for N in list(range(21,51))+[70,71,99,100,101,200,201,1000,1001]:project(N)
