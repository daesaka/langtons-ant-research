from affine import *
def transient():
 L=2*n+1;K=2*n-2
 return [(L,2*n-2),(1,2*n-1),(2,1),(L,n-3),(2,2),(L,2*n-5),(1,1),(2,1),(L,n-3),(2,1),(1,n-3),(n+4,1),(K,1),(n+3,1),(K,1),(n+3,1),(2*n-4,1),(2,1),(1,1),(L,2*n-3),(1,1),(3,1),(1,1),(L,1)]
def identity():return z,[(z,1,0)]
def stages(seq,pre=False):
 f=identity();out=[]
 if pre:out.append((f,aa(1),2*n,'W'))
 for d,k in seq:
  d=aa(d);k=aa(k)
  if d==2*n+1 or d==aa(1):
   out.append((f,k,d,'B'))
   f=comp(f,power(True,k))
  else:
   assert k.a==0
   gap=comp(power(True,1),power(False,d-1))
   for _ in range(k.b):
    out.append((f,aa(1),d,'B'))
    f=comp(f,gap)
 return out,f
if __name__=='__main__':
 for label,seq,pre in [('T',transient(),True),('Q',gaps(),False)]:
  ss,f=stages(seq,pre)
  print(label,len(ss),'end:',f)
  print('prefix minmax',min(w for p,_,_,_ in ss for i,s,w in p[1]),max(w for p,_,_,_ in ss for i,s,w in p[1]))
