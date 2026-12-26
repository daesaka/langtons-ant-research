"""Recompute the 13 predecessor-map files with the time prefilter disabled.

Uses the coordinate descriptions in cache451. No existing file is changed.
Run after regenerating the cache. Expect the same maps up to ISL equality.
"""
import os
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

if not __debug__:
    raise SystemExit('Use Python without -O')
root=Path(__file__).resolve().parent
src=root/'nd_symbolic'
os.environ['NMIN']='451'
sys.path.insert(0,str(src))
import json
from islwrap import sm_sub, sm_empty, sm_free, mp, check

def subset(a,b):
    diff=check(sm_sub(mp(a),mp(b)))
    result=sm_empty(diff)
    sm_free(diff)
    return bool(result)

def main():
    with tempfile.TemporaryDirectory() as d:
        directory=Path(d)
        dest=directory/'nd_symbolic'
        cache=dest/'cache451'
        cache.mkdir(parents=True)
        for p in src.glob('*.py'):
            if p.name!='tail.py':
                copyfile(p,dest/p.name)
        for p in (src/'cache451').glob('*.json'):
            if p.name[0] in 'QT':
                copyfile(p,cache/p.name)
        code=(src/'tail.py').read_text()
        pattern=" phase=' or '.join(f'{x}={2*k}*n' for k in range(-10,11))"
        assert code.count(pattern)==1
        (dest/'tail.py').write_text(code.replace(pattern," phase='true'"))
        def run(pair):
            tag,i=pair
            p=subprocess.run([sys.executable,'nd_symbolic/tail.py',tag,str(i)],
                             cwd=d,stdout=subprocess.PIPE,check=True)
            return f'{tag}{i}.json'
        jobs=[('lag',i) for i in range(6)]+[('trans',k) for k in range(7)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            for file in pool.map(run,jobs):
                old=json.loads((src/'cache451'/file).read_text())
                new=json.loads((cache/file).read_text())
                assert len(old)==len(new)==58
                for idx,(a,b) in enumerate(zip(old,new)):
                    assert subset(a,b) and subset(b,a), (file,idx)
                print(file,'58 equal relations',flush=True)
        subprocess.run([sys.executable,'nd_symbolic/tail.py','check'],cwd=d,check=True)
if __name__=='__main__':
    main()
