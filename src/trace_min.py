"""Fewest rotations for the diagonal D(theta) on (t0,t1,s0,s1,kappa(g),kappa(g^2)): settings no group element reaches are free."""
import numpy as np, itertools, os
from scipy.optimize import milp,LinearConstraint,Bounds
from group import *
z=np.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'data','group.npz'));G,R,inv=z['G'],z['re'],z['inv']
tr=lambda h:h[:,0,0]^h[:,1,1]^h[:,2,2]
t=tr(G);s=tr(G[inv])^MUL[t,t];kap=lambda h:((h[:,0,1]|h[:,1,2]|h[:,2,0])==0).astype(int)
X=np.stack([t&1,t>>1,s&1,s>>1,kap(G),kap(mm(G,G))],1).astype(int)
v={}
for x,r in zip(map(tuple,X),R):v.setdefault(x,set()).add(round(float(r),9))
assert all(len(a)==1 for a in v.values());S=sorted(v);y=np.array([v[x].copy().pop() for x in S])
print('settings reached:',len(S))
par=list(itertools.product((0,1),repeat=6));A=np.array([[(-1)**(sum(a*b for a,b in zip(p,x))%2) for p in par] for x in S],float)
n=64;M=4.
c=np.r_[np.zeros(n),[0 if not any(p) else 1 for p in par]]
con=[LinearConstraint(np.c_[A,np.zeros_like(A)],y-1e-9,y+1e-9),LinearConstraint(np.c_[np.eye(n),-M*np.eye(n)],-np.inf,0),LinearConstraint(np.c_[np.eye(n),M*np.eye(n)],0,np.inf)]
r=milp(c,constraints=con,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(np.r_[-M*np.ones(n),np.zeros(n)],np.r_[M*np.ones(n),np.ones(n)]),options=dict(time_limit=100))
print(r.message,'fewest rotations',r.fun,'lower bound',r.mip_dual_bound)
for p,a,b in zip(par,r.x[:n],r.x[n:]):
    if abs(a)>1e-7:print(p,round(a,6))
