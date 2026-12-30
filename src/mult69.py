"""Laderman multiplication with registers left in a changing basis between products. mult69_schedule*.txt come from lad_opt.cpp."""
import sys,os
from circuits import *
def load(f):
    L=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),f)).read().split('\n');n=int(L[0]);o=[int(x) for x in L[1].split()];at=[[int(x) for x in L[2+2*s].split()] for s in range(3)]
    v=[[[tuple(map(int,p.split(','))) for p in blk.split()] for blk in L[3+2*s].split(';')[:24]] for s in range(3)];return n,o,at,v
def build(f):
    n,o,at,v=load(f);c=C();Q=lambda r,k,b:18*r+2*k+b
    def add(r,mv):
        for a,b in mv:
            # row_b += row_a on the inputs. The output keeps the dual basis, where the same step runs from b to a
            for s in(0,1):c.cx(*((Q(r,a,s),Q(r,b,s)) if r<2 else (Q(r,b,s),Q(r,a,s))))
    for k in range(23):
        for r in range(3):add(r,v[r][k])
        x,y,z=(at[r][k] for r in range(3));x0,x1,y0,y1,z0,z1=Q(0,x,0),Q(0,x,1),Q(1,y,0),Q(1,y,1),Q(2,z,0),Q(2,z,1)
        c.cx(z0,z1);c.ccx(x0,y0,z0);c.cx(z0,z1);c.ccx(x1,y1,z0);c.cx(x0,x1);c.cx(y0,y1);c.ccx(x1,y1,z1);c.cx(y0,y1);c.cx(x0,x1)
    for r in range(3):add(r,v[r][23])
    return c
def cancel(g):   # drop pairs of equal CNOTs with only commuting gates between them
    g=list(g);ch=True
    def com(a,b):
        ta,tb=a[-1],b[-1];return ta not in b[1:-1] and tb not in a[1:-1]
    while ch:
        ch=False
        for i,a in enumerate(g):
            if a[0]!='CX':continue
            for j in range(i+1,len(g)):
                if g[j]==a:del g[j];del g[i];ch=True;break
                if not com(a,g[j]):break
            if ch:break
    return g
if __name__=='__main__':
    G=enumerate_group();b=bits(G);rng=np.random.default_rng(1)
    for f in sys.argv[1:]:
        c=build(f);n0=c.count();c.g=cancel(c.g);A=rng.integers(0,2,(200000,54),dtype=np.uint8)
        a,h,z=(A[:,18*r:18*r+18] for r in range(3));M=lambda B:sum(B[:,s::2]<<s for s in(0,1)).reshape(-1,3,3)
        ok=(c.run(A)==np.concatenate([a,h,z^bits(mm(M(a),M(h)))],1)).all()
        print(f[-8:],load(f)[0],n0,c.count(),'random 3x3 matrices and targets:',bool(ok),flush=True)
