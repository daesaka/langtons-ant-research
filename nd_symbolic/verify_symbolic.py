from stages import *
from islwrap import *
import time,sys
from collections import defaultdict
MIN=N0
def expr(a):
 a=aa(a);return str(a).replace('1n','n') if a.a==1 else (f'{a.a}*n+{a.b}' if a.a else str(a.b))
def dom(st,j,r,i=None):
 f,k,d,kind=st
 return f'n>={MIN} and 0<={j}<{expr(k)} and 0<={r}<{expr(d)}'+(f' and 0<={i}<n' if i is not None else '')
def pos_terms(st,j,r,i='i'):
 f,k,d,kind=st;h,segs=f
 out=defaultdict(list)
 # wW^a (index ell)
 def wterms(ell,a):
  pos=f'((0<{ell} and {ell}<={a} and {a}<n) or (n<={a}<2*n and {ell}>{a}-n))'
  neg=f'(n<={a}<2*n and {ell}=0)'
  return [(0,f'not ({pos} or {neg})'),(1,pos),(-1,neg)]
 if kind=='W':
  for w,cond in wterms(i,r):out[w].append(cond)
  return out
 for l,(start,s,w0) in enumerate(segs):
  end=segs[l+1][0] if l+1<len(segs) else n
  for b,e,cen in [(j,'0',f'{r}=0'),(f'({j}+1)',f'({r}-1)',f'{r}>0')]:
   if d==aa(1) and e!='0':continue
   for wrap in range(2):
    kx=f'({i}-({expr(h)})+{wrap}*n)'
    base=f'({expr(start)}<={i}<{expr(end)} and 0<={kx}<n and {cen})'
    neg=f'(({kx}>0 and {kx}<={b}<{kx}+n) or ({kx}=0 and n<={b}<2*n))'
    for sb,sc in [(1,f'not {neg}'),(-1,neg)]:
     wb=(sb-1)//2
     if e=='0':
      out[w0+s*wb].append(f'({base} and {sc})')
     else:
      for q in range(3):
       ell=f'({kx}-{b}+{q}*n)'
       for ww,wc in wterms(ell,e):
        val=w0+s*(wb+sb*ww)
        out[val].append(f'({base} and {sc} and 0<={ell}<n and {wc})')
 return out
def prep(st,side):
 j,r=('j','r') if side==0 else ('J','R')
 d=dom(st,j,r,'i')
 # create value sets in common [j,r,J,R,i] space, free variables on other side
 vals={}
 for v,terms in pos_terms(st,j,r).items():
  q=ss_coal(st5(f'{d} and ({" or ".join(terms)})'))
  if ss_empty(q):ss_free(q)
  else:vals[v]=q
 # Validate coverage: pieces exactly cover domain (disjoint across different values).
 union=st5('false')
 for v,p in vals.items():
  assert ss_empty(ss_inter(ss_copy(p),ss_copy(union)))
  union=ss_union(union,ss_copy(p))
 assert ss_empty(ss_sub(st5(d),union))
 return vals
def st5(c):return st('[n]->{[j,r,J,R,i]: '+c+'}')
def st4(c):return st('[n]->{[j,r,J,R]: '+c+'}')
def st2(c):return st('[n]->{[j,r]: '+c+'}')
def eqpair(a,b,pa,pb,order,ia,ib,delta=0):
 # exact equality of two position vectors, restricting predecessor by order
 cond=dom(a,'j','r')+' and '+dom(b,'J','R')+' and '+order
 domain=st4(cond)
 # A coordinate mismatch is sufficient to rule out equality.
 diff=st4('false')
 for x,p in pa.items():
  for y,q in pb.items():
   if x==y:continue
   z1=ss_inter(ss_copy(p),ss_copy(q))
   z2=ss_project(z1,dim_set,4,1)
   diff=ss_union(diff,z2)
 diff=ss_coal(diff)
 eq=ss_coal(ss_sub(domain,diff))
 return eq
def to_map(eq,stage):
 m=sm_move(sm_fromdomain(eq),dim_out,0,dim_in,2,2)
 m=sm_fix(sm_insert(m,dim_out,0,1),dim_out,0,stage)
 return m
def free_pre(p):
 for st1 in p:
  for q in st1.values():ss_free(q)
def latest_check(stages,prevstages,prev_vals,cur_vals,offset=0,curids=None,debug=True):
 # current and predecessor stage IDs must be in common time order
 if curids is None:curids=list(range(len(stages)))
 # prevstages list of (id,stage)
 blacks=' or '.join(f'(s={i} and R=0)' for i,st1 in prevstages if st1[3]=='B')
 blackrange=st('[n]->{[s,J,R]: '+(blacks or 'false')+'}')
 for ix,(curid,a) in enumerate(zip(curids,stages)):
  start=time.monotonic()
  dcur=st2(dom(a,'j','r'))
  mustblack=st2(dom(a,'j','r')+(' and r=0' if a[3]=='B' else ' and false'))
  allm=mp('[n]->{[j,r]->[s,J,R]: false}')
  pairs=0
  for bidx,(prev_id,b) in enumerate(prevstages):
   if prev_id>curid:break
   order='true' if prev_id<curid else '(J<j or (J=j and R<r))'
   eq=eqpair(a,b,cur_vals[ix],prev_vals[bidx],order,curid,prev_id)
   if ss_empty(eq):ss_free(eq)
   else:
    pairs+=1
    allm=sm_union(allm,to_map(eq,prev_id))
  lm=sm_lexmax(sm_coal(allm))
  # Black iff an existing latest prior visit is white.
  blackprev=sm_interrange(sm_copy(lm),ss_copy(blackrange))
  whiteprev=sm_sub(lm,blackprev)
  actualblack=sm_domain(whiteprev)
  missing=ss_sub(ss_copy(mustblack),ss_copy(actualblack))
  excess=ss_sub(actualblack,mustblack)
  if not ss_empty(missing) or not ss_empty(excess):
   print('FAIL stage',curid,'missing:',string(missing),'excess:',string(excess),flush=True)
   return False
  ss_free(missing);ss_free(excess);ss_free(dcur)
  if debug:print('OK stage',curid,'collision stages',pairs,'seconds',round(time.monotonic()-start,2),flush=True)
 return True
if __name__=='__main__':
 ss,f=stages(transient(),True)
 # include first black of periodic tail
 ss.append((f,aa(1),aa(1),'B'))
 t0=time.monotonic()
 A=[prep(s,0) for s in ss];print('prep A',round(time.monotonic()-t0,2),flush=True)
 B=[prep(s,1) for s in ss];print('prep B',round(time.monotonic()-t0,2),flush=True)
 assert latest_check(ss,list(enumerate(ss)),B,A)
 print('transient True',flush=True)
