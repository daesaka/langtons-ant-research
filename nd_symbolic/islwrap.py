import ctypes as C
L=C.CDLL('libisl.so.23')
P=C.c_void_p; I=C.c_int; S=C.c_char_p
def wrap(name,r,*args):
 f=getattr(L,'isl_'+name);f.restype=r;f.argtypes=args;return f
ctx=wrap('ctx_alloc',P)()
# ownership: all operation inputs consumed except copy, query, string
readset=wrap('set_read_from_str',P,P,S)
readmap=wrap('map_read_from_str',P,P,S)
ss_copy=wrap('set_copy',P,P);sm_copy=wrap('map_copy',P,P)
ss_free=wrap('set_free',P,P);sm_free=wrap('map_free',P,P)
ss_inter=wrap('set_intersect',P,P,P);ss_union=wrap('set_union',P,P,P);ss_sub=wrap('set_subtract',P,P,P)
ss_project=wrap('set_project_out',P,P,I,I,I)
ss_coal=wrap('set_coalesce',P,P);sm_coal=wrap('map_coalesce',P,P)
ss_empty=wrap('set_is_empty',I,P);sm_empty=wrap('map_is_empty',I,P)
ss_str=wrap('set_to_str',P,P);sm_str=wrap('map_to_str',P,P)
sm_domain=wrap('map_domain',P,P)
sm_fromdomain=wrap('map_from_domain',P,P)
sm_move=wrap('map_move_dims',P,P,I,I,I,I,I)
sm_insert=wrap('map_insert_dims',P,P,I,I,I)
sm_fix=wrap('map_fix_si',P,P,I,I,I)
sm_union=wrap('map_union',P,P,P);sm_inter=wrap('map_intersect',P,P,P)
sm_lexmax=wrap('map_lexmax',P,P)
sm_interrange=wrap('map_intersect_range',P,P,P)
sm_interdomain=wrap('map_intersect_domain',P,P,P)
sm_sub=wrap('map_subtract',P,P,P)
sm_range=wrap('map_range',P,P)
ss_setdimname=wrap('set_set_dim_name',P,P,I,I,S)
sm_setdimname=wrap('map_set_dim_name',P,P,I,I,S)
libc=C.CDLL(None);libc.free.argtypes=[P];libc.free.restype=None
dim_in=2;dim_out=3;dim_set=3
def check(x):
 if not x:raise RuntimeError('ISL error')
 return x
def st(s):return check(readset(ctx,s.encode()))
def mp(s):return check(readmap(ctx,s.encode()))
def string(p,is_map=False):
 q=check((sm_str if is_map else ss_str)(p));s=C.string_at(q).decode();libc.free(q);return s
if __name__=='__main__':
 p=st('[n]->{[j,r,J,R,i]: n>=21 and 0<=i<n and (j=J or not (r=R))}')
 p=ss_project(p,dim_set,4,1);print(string(p));m=sm_move(sm_fromdomain(p),dim_out,0,dim_in,2,2)
 print(string(m,True));m=sm_insert(m,dim_out,0,1);m=sm_fix(m,dim_out,0,5);print(string(m,True))
ss_apply=wrap('set_apply',P,P,P)

# Treat ISL's -1 error value as a fatal error, never as "true".
_raw_set_empty=ss_empty; _raw_map_empty=sm_empty
def ss_empty(p):
 r=_raw_set_empty(p)
 if r<0:raise RuntimeError("ISL set query failed")
 return r
def sm_empty(p):
 r=_raw_map_empty(p)
 if r<0:raise RuntimeError("ISL map query failed")
 return r
