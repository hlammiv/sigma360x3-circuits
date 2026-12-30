"""Rebuild the multiplication and inverse gates from the text, check them on group elements, count gates. Also a 23-product multiplier."""
import numpy as np, itertools
from group import *
q=lambda r,i,j,b:18*r+2*(3*i+j)+b
class C:
    def __init__(s):s.g=[]
    def x(s,t):s.g.append(('X',t))
    def cx(s,a,t):s.g.append(('CX',a,t))
    def ccx(s,a,b,t):s.g.append(('CCX',a,b,t))
    def cswap(s,f,a,b):s.cx(b,a);s.ccx(f,a,b);s.cx(b,a)
    def run(s,B):
        B=B.copy()
        for g in s.g:
            if g[0]=='X':B[:,g[1]]^=1
            elif g[0]=='CX':B[:,g[2]]^=B[:,g[1]]
            else:B[:,g[3]]^=B[:,g[1]]&B[:,g[2]]
        return B
    def count(s):return {k:sum(g[0]==k for g in s.g) for k in('CCX','CX','X')}
def mult():
    c=C()
    for i in range(3):
        for j in range(3):
            z0,z1=q(2,i,j,0),q(2,i,j,1);c.cx(z0,z1)
            for m in range(3):c.ccx(q(0,i,m,0),q(1,m,j,0),z0)
            c.cx(z0,z1)
            for m in range(3):c.ccx(q(0,i,m,1),q(1,m,j,1),z0)
    prep=[(q(r,i,j,0),q(r,i,j,1)) for r in(0,1) for i in range(3) for j in range(3)]
    for a in prep:c.cx(*a)
    for i in range(3):
        for j in range(3):
            for m in range(3):c.ccx(q(0,i,m,1),q(1,m,j,1),q(2,i,j,1))
    for a in prep:c.cx(*a)
    return c
def T_left(c):   # row1 += alpha*row2 + row3 ; alpha*(b0,b1)=(b1,b0^b1)
    for j in range(3):
        c.cx(q(0,1,j,1),q(0,0,j,0));c.cx(q(0,1,j,0),q(0,0,j,1));c.cx(q(0,1,j,1),q(0,0,j,1));c.cx(q(0,2,j,0),q(0,0,j,0));c.cx(q(0,2,j,1),q(0,0,j,1))
def T_right(c):  # col2 += alpha*col1, col3 += col1
    for i in range(3):
        c.cx(q(0,i,0,1),q(0,i,1,0));c.cx(q(0,i,0,0),q(0,i,1,1));c.cx(q(0,i,0,1),q(0,i,1,1));c.cx(q(0,i,0,0),q(0,i,2,0));c.cx(q(0,i,0,1),q(0,i,2,1))
def ppt(c,k):
    a0,a1=q(0,k,k,0),q(0,k,k,1);o=[m for m in range(3) if m!=k]
    def div2(E):
        c.x(a0)
        for (x0,x1) in E:c.ccx(a0,x1,x0);c.ccx(a1,x0,x1)
        c.cx(a1,a0)
        for (x0,x1) in E:c.ccx(a0,x1,x0)
        c.cx(a1,a0);c.x(a0)
    div2([(q(0,k,j,0),q(0,k,j,1)) for j in o])
    for i in o:
        for j in o:
            z0,z1=q(0,i,j,0),q(0,i,j,1);c.cx(z0,z1);c.ccx(q(0,i,k,0),q(0,k,j,0),z0);c.cx(z0,z1);c.ccx(q(0,i,k,1),q(0,k,j,1),z0)
    P=[(q(0,i,k,0),q(0,i,k,1)) for i in o]+[(q(0,k,j,0),q(0,k,j,1)) for j in o]
    for p in P:c.cx(*p)
    for i in o:
        for j in o:c.ccx(q(0,i,k,1),q(0,k,j,1),q(0,i,j,1))
    for p in P:c.cx(*p)
    div2([(q(0,i,k,0),q(0,i,k,1)) for i in o]);c.cx(a1,a0)
def zero(c,i,j,f):
    a,b=q(0,i,j,0),q(0,i,j,1);c.x(a);c.x(b);c.ccx(a,b,f);c.x(a);c.x(b)
def inverse():
    c=C();f=18;T_left(c);ppt(c,0);zero(c,1,1,f)
    for j in range(3):
        for b in(0,1):c.cswap(f,q(0,1,j,b),q(0,2,j,b))
    ppt(c,1);ppt(c,2)
    for i in range(3):
        for b in(0,1):c.cswap(f,q(0,i,1,b),q(0,i,2,b))
    zero(c,2,2,f);T_right(c);return c
# Laderman: 23 products (signs drop in characteristic 2)
LA=['11 12 13 21 22 32 33','11 21','22','11 21 22','21 22','11','11 31 32','11 31','31 32','11 12 13 22 23 31 32','32','13 32 33','13 33','13','32 33','13 22 23','13 23','22 23','12','23','21','31','33']
LB=['22','12 22','11 12 21 22 23 31 33','11 12 22','11 12','11','11 13 23','13 23','11 13','23','11 13 21 22 23 31 32','22 31 32','22 32','31','31 32','23 31 33','23 33','31 33','21','32','13','12','33']
def lad():
    v=lambda s:np.array([1 if f'{i+1}{j+1}' in s.split() else 0 for i in range(3) for j in range(3)])
    P=np.array([np.outer(v(a),v(b)).ravel() for a,b in zip(LA,LB)]);out=[]
    for i in range(3):
        for j in range(3):
            t=np.zeros((9,9),int)
            for m in range(3):t[3*i+m,3*m+j]=1
            A=np.concatenate([P.T,t.ravel()[:,None]],1)%2;r=0;piv=[]
            for col in range(23):
                p=next((x for x in range(r,81) if A[x,col]),None)
                if p is None:continue
                A[[r,p]]=A[[p,r]]
                for x in range(81):
                    if x!=r and A[x,col]:A[x]^=A[r]
                piv.append(col);r+=1
            if A[r:,23].any():return None
            out.append([piv[x] for x in range(r) if A[x,23]])
    return out
def mult23():
    U=lad()
    if U is None:return None
    c=C();ent=lambda s:[(int(x[0])-1,int(x[1])-1) for x in s.split()]
    for m in range(23):
        a,b=ent(LA[m]),ent(LB[m]);outs=[(o//3,o%3) for o in range(9) if m in U[o]]
        pre=[(q(0,*a[0],0),),]
        P=[(q(0,*e,s),q(0,*a[0],s)) for e in a[1:] for s in(0,1)]+[(q(1,*e,s),q(1,*b[0],s)) for e in b[1:] for s in(0,1)]
        o0=outs[0];Q=[(q(2,*o0,s),q(2,*o,s)) for o in outs[1:] for s in(0,1)]
        x0,x1,y0,y1=q(0,*a[0],0),q(0,*a[0],1),q(1,*b[0],0),q(1,*b[0],1);z0,z1=q(2,*o0,0),q(2,*o0,1)
        for p in Q+P:c.cx(*p)
        c.cx(z0,z1);c.ccx(x0,y0,z0);c.cx(z0,z1);c.ccx(x1,y1,z0);c.cx(x0,x1);c.cx(y0,y1);c.ccx(x1,y1,z1);c.cx(y0,y1);c.cx(x0,x1)
        for p in Q+P:c.cx(*p)
    return c
if __name__=='__main__':
    G=enumerate_group();G=G[det(G)==1];b=bits(G);rng=np.random.default_rng(0)
    iv=inverse();o=iv.run(np.concatenate([b,np.zeros((1080,1),np.uint8)],1))
    gi=np.stack([sum(o[:,2*k+s]<<s for s in(0,1)) for k in range(9)],1).reshape(-1,3,3)
    print('inverse',iv.count(),'all 1080 correct:',(mm(G,gi)==np.eye(3,dtype=np.uint8)).all(),'flag clean:',not o[:,18].any())
    for name,c in(('mult 81',mult()),('mult Laderman',mult23())):
        if c is None:print(name,'table wrong');continue
        ok=True
        for shift in range(0,1080):
            h=np.roll(b,shift,0);z=rng.integers(0,2,(1080,18),dtype=np.uint8) if shift%2 else np.zeros((1080,18),np.uint8)
            if shift%4>1 and name!='mult 81':pass
            o=c.run(np.concatenate([b,h,z],1));ok&=(o[:,:36]==np.concatenate([b,h],1)).all() and (o[:,36:]==(z^bits(mm(G,np.roll(G,shift,0))))).all()
        print(name,c.count(),'all 1080^2 pairs correct:',bool(ok))
