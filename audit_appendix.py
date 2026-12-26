"""Read the two printed gap lists, check their algebra, and compare the two implementations.

Run from the archive root with python3 audit_appendix.py. Standard library only.
This is a cross-check of the input and the frame, not a substitute for the ISL proof.
"""
from pathlib import Path
from math import gcd, lcm
import re
import sys
import os
from collections import Counter
from itertools import chain, repeat

if not __debug__:
    raise SystemExit("Use Python without -O")
root = Path(__file__).resolve().parent
os.environ['NMIN'] = '21'
sys.path.insert(0,str(root/'nd_symbolic'))
from stages import transient, gaps, stages, aa

def linear(s):
    """Parse a*n+b, returning (a,b)."""
    s = s.replace('*','')
    constants = {'L':(2,1),'K':(2,-2),'M':(2,-1)}
    if s in constants:
        return constants[s]
    if s.isdigit():
        return (0,int(s))
    m = re.fullmatch(r'(\d*)n([+-]\d+)?',s)
    if not m:
        raise ValueError(s)
    return (int(m[1] or 1), int(m[2] or 0))

def parse(s):
    s = re.sub(r'\s+|\\\\|&','',s)
    s = s.replace(chr(92), '')
    out = []
    for token in s.rstrip('.').split(','):
        match = re.fullmatch(r'([^\^]+)(?:\^\{\[([^\]]+)\]\})?',token)
        if not match:
            raise ValueError(token)
        out.append((linear(match[1]),linear(match[2] or '1')))
    return out

def evaluate(p,n):
    return p[0]*n+p[1]

def compressed(seq):
    for d,k in seq:
        if d in [(0,1),(2,1)]:
            yield d,k
        else:
            assert k[0]==0
            yield from repeat((d,(0,1)),k[1])

def algebra(seq,initial):
    a,b,c = 0,(2 if initial else 0),0
    ones = [0,0]
    constants = [0]
    for (u,v),(p,q) in compressed(seq):
        assert a%2==0
        constants.append(c)
        a+=u*p; b+=u*q+v*p; c+=v*q
        ones[0]+=p; ones[1]+=q
    return (a,b,c),tuple(ones),(min(constants),max(constants))

def python_lists(seq):
    def lin(x):
        x=aa(x)
        return x.a,x.b
    return [(lin(d),lin(k)) for d,k in seq]

def cpp_lists(text,func):
    raw=text.split('vector<int> '+func+'(int n){')[1].split('return expand({')[1].split('});')[0]
    return [(linear(d),linear(k)) for d,k in re.findall(r'\{([^,]+),([^}]+)\}', raw)]

def order_and_signs(seq,n):
    # Coordinates here are column vectors in the initial frame.
    # Under the all-white word, axis i is flipped on steps t = i (mod n).
    length=sum(evaluate(d,n)*evaluate(k,n) for d,k in seq)
    parity=[((length+n-1-i)//n)%2 for i in range(n)]
    t=0
    for d,k in seq:
        for _ in range(evaluate(k,n)):
            parity[t%n]^=1
            parity[(t+1)%n]^=1
            t+=evaluate(d,n)
    g=gcd(n,length);m=n//g
    order=lcm(*(m*(1+sum(parity[i::g])%2) for i in range(g)))
    return order,[i for i,b in enumerate(parity) if b]

def endpoint_parity(seq):
    # Formal offsets before reduction mod n. A run of k consecutive
    # black phases contributes just its two endpoints over F_2.
    offset=0
    flips=Counter(range(10))
    for (a,b),(p,q) in compressed(seq):
        assert (a,b) in [(0,1),(2,1)] or (p,q)==(0,1)
        flips.update([offset,offset+q])
        offset+=b*q
    assert offset==10
    return sorted(x for x,v in flips.items() if v%2)

def direct_prefixes(seq, initial, n):
    # Verify each symbolic prefix against single steps with a deque of signed axes.
    from collections import deque
    from bisect import bisect_right
    tab,end=stages(transient() if initial else gaps(), initial)
    x=[0]*n
    frame=deque(range(1,n+1))
    def compare(prefix):
        h,parts=prefix
        cuts=[i.val(n) for i,_,_ in parts]
        assert 0==cuts[0] and sorted(set(cuts))==cuts and cuts[-1]<n
        column=[0]*n
        for i in range(n):
            _,s,w=parts[bisect_right(cuts,i)-1]
            assert w==x[i]
            column[(i-h.val(n))%n]=(i+1)*s
        assert column==list(frame)
    def move(black):
        v=frame.popleft()
        if black: frame[0]=-frame[0]
        frame.append(v if black else -v)
        v=frame[0]
        x[abs(v)-1]+=1 if v>0 else -1
    if initial:
        compare(tab[0][0])
        for _ in range(2*n):move(False)
    for idx,(d,k) in enumerate(compressed(seq),int(initial)):
        f,c,l,kind=tab[idx]
        compare(f)
        assert c.val(n)==evaluate(k,n) and l.val(n)==evaluate(d,n) and kind=='B'
        for _ in range(evaluate(k,n)):
            move(True)
            for _ in range(evaluate(d,n)-1):move(False)
    assert idx+1==len(tab)
    compare(end)

def main(tex):
    s=tex.read_text(encoding='utf-8')
    body=s.split(r'\text{Transient gaps:}\qquad')[1]
    u=parse(body.split(r'\\[4pt]')[0])
    v=parse(body.split(r'\text{Recurring gaps:}\qquad')[1].split(r'\end{align*}')[0])
    assert u==python_lists(transient()) and v==python_lists(gaps())
    cpp=(root/'nd_symbolic'/'short_verify.cpp').read_text()
    assert [((2,0),(0,1))]+u==cpp_lists(cpp,'transient_gaps')
    assert v==cpp_lists(cpp,'periodic_gaps')
    print('Appendix matches Python and C++:',len(u),len(v),'printed groups')
    assert algebra(u,True)==((16,-8,2),(11,-2),(-6,1))
    assert algebra(v,False)==((14,44,10),(7,41),(-6,9))
    assert sum(1 for _ in compressed(u))+1==26
    assert sum(1 for _ in compressed(v))==58
    assert sum(evaluate(k,10) for d,k in v if d==(0,3))==1
    assert all(d==(0,3) or evaluate(d,10)>3 or d in [(0,1),(0,2)] for d,k in v)
    assert u[-1][0]==(2,1) and v[-1][0]==(0,1)
    print('Lengths, black counts, phases, stage counts, unique gap and final bits passed')
    odd=endpoint_parity(v)
    assert odd==[-4,-2,1,2,4,7]
    print('Odd signed-axis offsets before reduction:',odd)
    for n in chain([10],range(12,452)):
        order,neg=order_and_signs(v,n)
        assert order==n//gcd(n,10)*(1+(n%5==0))
        assert neg==sorted(j%n for j in odd)
    print('Signed order checked from printed gaps for n=10 and 12 through 451')
    for n in [21,22,30,101,450,451,452]:
        direct_prefixes(u,True,n)
        direct_prefixes(v,False,n)
    print('All prefix maps agree with step-by-step frames for n=21,22,30,101,450,451,452')

if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else root/'langton_nd_reviewed.tex')
