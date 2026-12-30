"""F4 arithmetic and the 1080-element group. Field element = 2-bit int g0 + 2*g1 (g = g0 + g1*alpha)."""
import numpy as np, itertools
MUL=np.array([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],dtype=np.uint8)
def mm(A,B):
    P=MUL[A[...,:,:,None],B[...,None,:,:]]
    return P[...,0,:]^P[...,1,:]^P[...,2,:]
O=[(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,2,3),(1,3,2)]
def enumerate_group():
    pts=[tuple(MUL[c,np.array(p)]) for p in O for c in (1,2,3)]
    S=set(pts); out=[]
    for a,b,c in itertools.product(pts,repeat=3):
        g=np.array([a,b,c],dtype=np.uint8).T
        im=mm(g[None],np.array([[p] for p in O],dtype=np.uint8).transpose(0,2,1))[:,:,0]
        k=[tuple(v) for v in im]
        if all(v in S for v in k) and len({next(i for i in range(6) if v in pts[3*i:3*i+3]) for v in k})==6: out.append(g)
    return np.array(out)
def det(g):
    m=MUL; d=0
    for p in itertools.permutations(range(3)): d=d^m[m[g[...,0,p[0]],g[...,1,p[1]]],g[...,2,p[2]]]
    return d
def bits(G): return np.stack([(G.reshape(len(G),9)[:,k//2]>>(k%2))&1 for k in range(18)],1).astype(np.uint8)
def code(G): return bits(G).astype(np.int64)@(1<<np.arange(18))
