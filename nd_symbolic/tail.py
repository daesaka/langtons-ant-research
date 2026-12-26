from verify_symbolic import *
import os,pickle,json
def times(ss):
 a=b=c=0;out=[]
 for f,k,d,kind in ss:
  assert a%2==0
  out.append(A(b%2,c))
  a+=k.a*d.a;b+=k.a*d.b+k.b*d.a;c+=k.b*d.b
 print('time',a,b,c,flush=True)
 return out
def transform(f,ss):
 return [(comp(f,g),k,d,kind) for g,k,d,kind in ss]
def inv(f):
 h,seg=f;hh=norm(-h)
 def fn(i):
  s,w=get(f,norm(i+h));return (s,-s*w)
 return hh,segments([i-h for i,_,_ in seg],fn)
# select coordinates at which cheap range tests separate most families
coords=[str(i) for i in [0,1,2,3,4,5,6,7,8,9,10,11,12,15,20,25,30,40,50,60]]+['n-'+str(i) for i in [1,2,3,4,5,6,7,8,9,10,11,12,15,20]]
def fixed_vals(vals):
 ans=[]
 for i in coords:
  filt=st5('i='+i);q={}
  for v,p in vals.items():
   s=ss_project(ss_inter(ss_copy(p),ss_copy(filt)),dim_set,4,1)
   if ss_empty(s):ss_free(s)
   else:q[v]=s
  ss_free(filt);ans.append(q)
 return ans
def save_pre(ss,side,tag,outer=None):
 # use cache of exact ISL sets (text) to avoid repeat instantiation
 root=f'nd_symbolic/cache{MIN}';os.makedirs(root,exist_ok=True)
 file=f'{root}/{tag}{side}.json'
 if os.path.exists(file):
  raw=json.load(open(file))
  vals=[{int(v):st(s) for v,s in row.items()} for row in raw]
 elif outer is not None and side==0 and os.path.exists(f'{root}/Qlag00.json'):
  base=[{int(v):st(s) for v,s in row.items()} for row in json.load(open(f'{root}/Qlag00.json'))]
  h,seg=outer
  maps=[]
  for i,(start,sg,w) in enumerate(seg):
   end=seg[i+1][0] if i+1<len(seg) else n
   m=mp(f'[n]->{{[j,r,J,R,i]->[j,r,J,R,o]: {expr(start)}<=o<{expr(end)} and 0<=i<n and (i=o-({expr(h)}) or i=o-({expr(h)})+n)}}')
   maps.append((sg,w,m))
  vals=[]
  for row in base:
   dest={}
   for v,p1 in row.items():
    for sg,w,m in maps:
     r=ss_apply(ss_copy(p1),sm_copy(m))
     if ss_empty(r):ss_free(r);continue
     vv=sg*v+w
     if vv in dest:dest[vv]=ss_union(dest[vv],r)
     else:dest[vv]=r
   vals.append({v:ss_coal(r) for v,r in dest.items()})
  json.dump([{v:string(s) for v,s in row.items()} for row in vals],open(file,'w'))
 else:
  vals=[]
  for i,s in enumerate(ss):
   vals.append(prep(s,side))
   if i%20==0:print('prep',tag,side,i,flush=True)
  json.dump([{v:string(s) for v,s in row.items()} for row in vals],open(file,'w'))
 return [(v,fixed_vals(v)) for v in vals]
def eq_fast(a,b,pa,pb,order,res):
 p,fp=pa;q,fq=pb
 for u,v in zip(fp,fq):
  if not (u.keys()&v.keys()):return st4('false')
 # phase of step modulo 2n: j+r for compressed runs; else j=0.
 x=f'(({expr(res)})+j+r-J-R)'
 phase=' or '.join(f'{x}={2*k}*n' for k in range(-10,11))
 domain=st4(dom(a,'j','r')+' and '+dom(b,'J','R')+' and '+order+' and ('+phase+')')
 if ss_empty(domain):return domain
 # restrict equality on chosen coordinates first (only if useful)
 for u,v in zip(fp,fq):
  common=u.keys()&v.keys()
  if len(u)==len(v)==len(common)==1:continue
  z=st4('false')
  for c in common:
   f=ss_inter(ss_copy(u[c]),ss_copy(v[c]));f=ss_inter(f,ss_copy(domain))
   z=ss_union(z,f)
  ss_free(domain);domain=ss_coal(z)
  if ss_empty(domain):return domain
 # remaining universal coordinate checks
 diff=st4('false')
 for x,p1 in p.items():
  for y,q1 in q.items():
   if x==y:continue
   z1=ss_inter(ss_copy(p1),ss_copy(q1))
   z2=ss_project(z1,dim_set,4,1)
   z2=ss_inter(z2,ss_copy(domain))
   diff=ss_union(diff,z2)
 diff=ss_coal(diff)
 return ss_coal(ss_sub(domain,diff))
def get_map(cur,old,pa,pb,res,i,lag=0,relshift=0):
 allm=mp('[n]->{[j,r]->[s,J,R]: false}');pairs=0
 for j,b in enumerate(old):
  if lag==0 and j>i:break
  order='true' if lag or j<i else '(J<j or (J=j and R<r))'
  eq=eq_fast(cur,b,pa,pb[j],order,res[j])
  if ss_empty(eq):ss_free(eq)
  else:
   pairs+=1;allm=sm_union(allm,to_map(eq,relshift+j))
 return sm_coal(allm),pairs
def map_check(cur,lm,blackrange):
 mustblack=st2(dom(cur,'j','r')+(' and r=0' if cur[3]=='B' else ' and false'))
 lm=sm_lexmax(lm)
 bprev=sm_interrange(sm_copy(lm),ss_copy(blackrange))
 actualblack=sm_domain(sm_sub(lm,bprev))
 missing=ss_sub(ss_copy(mustblack),ss_copy(actualblack))
 excess=ss_sub(actualblack,mustblack)
 ok=ss_empty(missing) and ss_empty(excess)
 if not ok:print('missing:',string(missing),'excess:',string(excess),flush=True)
 ss_free(missing);ss_free(excess)
 return ok
def test_lag(d):
 q,F=stages(gaps());t,Ft=stages(transient(),True);qt=times(q);tt=times(t)
 f=identity()
 for _ in range(d):f=comp(f,F)
 cur=transform(f,q)
 A=save_pre(cur,0,'Qlag'+str(d),f)
 B=save_pre(q,1,'Qfast')
 print('prepared lag',d,flush=True)
 out=[]
 for i,c in enumerate(cur):
  m,p=get_map(c,q,A[i],B,[qt[i]-qt[j]+10*d for j in range(len(q))],i,lag=d,relshift=-d*len(q))
  out.append(string(m,True));sm_free(m)
  if p:print('lag',d,'stage',i,'pairs',p,flush=True)
  if i%10==0:print('progress lag',d,i,flush=True)
 json.dump(out,open(f'nd_symbolic/cache{MIN}/lag{d}.json','w'))
 print('finished lag',d,flush=True)
def test_trans(k):
 q,F=stages(gaps());t,Ft=stages(transient(),True);qt=times(q);tt=times(t)
 f=Ft
 for _ in range(k):f=comp(f,F)
 cur=transform(f,q)
 A=save_pre(cur,0,'Tlag'+str(k),f)
 B=save_pre(t,1,'T')
 print('prepared transient lag',k,flush=True)
 out=[]
 for i,c in enumerate(cur):
  # transient id always before all previous cycles (up to k=6)
  m,p=get_map(c,t,A[i],B,[qt[i]-tt[j]+2+10*k for j in range(len(t))],i,lag=1,relshift=-1000)
  out.append(string(m,True));sm_free(m)
  if p:print('transient lag',k,'stage',i,'pairs',p,flush=True)
  if i%10==0:print('progress transient',k,i,flush=True)
 json.dump(out,open(f'nd_symbolic/cache{MIN}/trans{k}.json','w'))
 print('finished transient',k,flush=True)
def final_check(K=6,D=5):
 q,F=stages(gaps());t,Ft=stages(transient(),True)
 path=f'nd_symbolic/cache{MIN}/'
 lag=[json.load(open(path+f'lag{d}.json')) for d in range(D+1)]
 trans=[json.load(open(path+f'trans{k}.json')) for k in range(K+1)]
 black=' or '.join([f'(s={i-d*len(q)} and R=0)' for d in range(D+1) for i,st1 in enumerate(q) if st1[3]=='B']+[f'(s={i-1000} and R=0)' for i,st1 in enumerate(t) if st1[3]=='B'])
 br=st('[n]->{[s,J,R]: '+black+'}')
 for k in range(K+2):
  for i,cur in enumerate(q):
   m=mp('[n]->{[j,r]->[s,J,R]: false}')
   for d in range(min(k,D)+1):m=sm_union(m,mp(lag[d][i]))
   if k<=K:m=sm_union(m,mp(trans[k][i]))
   if not map_check(cur,m,br):raise Exception(('failure',k,i))
  print('all stages OK for block',k,flush=True)
if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='lag':test_lag(int(sys.argv[2]))
 elif mode=='trans':test_trans(int(sys.argv[2]))
 elif mode=='check':final_check()
