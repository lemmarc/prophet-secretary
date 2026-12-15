"""Run from the artifact root with Python assertions enabled."""
import sys,subprocess,tempfile,hashlib
from fractions import Fraction
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
V=Path('verification')
C=Path('certificates')
PY=[sys.executable,'-I','-B']
CC=['clang++','-std=c++20','-O3','-Wall','-Wextra','-Werror','-pedantic','-pthread','-fsanitize=undefined','-fno-sanitize-recover=all']
def run(cmd,source=None,target=None):
    with (source or Path('/dev/null')).open('rb') as inp:
        if target:
            with target.open('xb') as out:
                subprocess.run(cmd,stdin=inp,stdout=out,check=True)
        else:
            subprocess.run(cmd,stdin=inp,check=True)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def compile_all(d):
    for name in ['rows','coupled']:
        run(CC+[V/(name+'.cpp'),'-o',d/name])
    for j in [512,1024]:
        run(CC+['-DCROSS=635',f'-DCOLS={j}',V/'prices.cpp','-o',d/str(j)])
def rows(d):
    for name,g in [('shape','7137'),('first','7204')]:
        dst=d/(name+'.rows')
        run([d/'rows',g,'3072','4'],C/(name+'.in'),dst)
        keep=4 if name=='shape' else 5
        a=[x.split()[:keep] for x in dst.read_text().splitlines()]
        b=[x.split() for x in (C/dst.name).read_text().splitlines()]
        assert len(a)==159 and a==b
    run([d/'coupled',d/'first.rows','4'],C/'second.in',d/'second.rows')
    assert digest(d/'second.rows')==digest(C/'second.rows')
    print('Rows validated')
def audit(i,parent,ctl,grid,nxt,line):
    step,bill,av,knot,cap,sha,nextsha=line.split()
    assert int(step)==i and digest(grid)==sha
    l,r,p,*_=map(int,ctl.read_text().split())
    assert (p>0)==(i<11)
    assert grid.read_text().splitlines()[-2].split()[1:4]==[bill,'lower',av]
    if i<11:
        assert Fraction(160*(l+r),2048)==int(knot)
        assert Fraction(1024*(int(bill)-int(av)),p*(r-l))==Fraction(cap)
    else:
        assert (int(bill),int(av),p)==(18138621,18140633,0)
    run(PY+[V/'certify.py',parent,ctl,grid]+([nxt] if i<11 else []))
    if i<11:assert digest(nxt)==nextsha
def main(mode,d):
    assert mode in ('check','full')
    compile_all(d)
    run(PY+[V/'shape.py',C/'shape.rows'])
    if mode=='check':
        print('Build and shape only')
        return
    rows(d)
    parent=d/'second.rows'
    lines=(C/'expected.txt').read_text().splitlines()[1:]
    assert len(lines)==11
    for i,line in enumerate(lines,1):
        j,n=(512,288) if i<11 else (1024,352)
        ctl=C/f'{i:02d}.in'
        grid=d/f'{i}.grid'
        nxt=d/f'{i}.rows'
        run([d/str(j),parent,ctl,'722100','8192','16384',str(n),'1','4' if i<=6 else '6'],target=grid)
        audit(i,parent,ctl,grid,nxt,line)
        parent=nxt
    print('PASS 11 comparisons, terminal excess -503/8388608')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        main(sys.argv[1],Path(tmp))
