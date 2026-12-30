"""Enumerate V = Sigma(360x3) over F4 and save the tables that the other scripts read: data/group.npz
G elements, T multiplication table, inv, cl conjugacy class, re = Re chi_2, X = character table (17 irreps x 17 classes), dim."""
import os,numpy as np
from group import *
DATA=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'data')
def build():
    G=enumerate_group();G=G[det(G)==1];n=len(G);assert n==1080
    idx={c:i for i,c in enumerate(code(G))};T=np.array([[idx[c] for c in code(mm(g[None],G))] for g in G]);e=int(np.where((T==np.arange(n)).all(1))[0][0]);inv=np.argmax(T==e,1)
    cl=-np.ones(n,int);reps=[]
    for i in range(n):
        if cl[i]<0:cl[np.unique(T[T[np.arange(n),i],inv])]=len(reps);reps.append(i)
    k=len(reps);sz=np.bincount(cl);M=np.array([[np.bincount(cl[T[inv[np.where(cl==r)[0]],b]],minlength=k) for b in reps] for r in range(k)],float)
    w,V=np.linalg.eig(np.tensordot(np.random.default_rng(1).normal(size=k),M,1));X=[]
    for j in range(k):
        v=V[:,j];p=np.argmax(abs(v));om=np.array([(M[r]@v)[p]/v[p] for r in range(k)]);X.append(om*np.sqrt(n/np.sum(abs(om)**2/sz))/sz)
    X=np.array(X);dim=X[:,cl[e]].real.round().astype(int);assert np.allclose((X*sz)@X.conj().T/n,np.eye(k),atol=1e-6) and (dim**2).sum()==n
    # chi_2: the 3-dimensional irrep in which class mu(alpha) = (1+sqrt5)/2, with eta = 1 on the identity
    t=lambda g:g[:,0,0]^g[:,1,1]^g[:,2,2];tr=t(G);s=t(G[inv])^MUL[tr,tr]
    sel=(s==1)&(MUL[tr,s]==2);c=[j for j in range(k) if dim[j]==3 and np.allclose(X[j][cl[sel]].real,(1+5**.5)/2)]
    re=X[c[0]][cl].real;return dict(G=G,T=T,inv=inv,cl=cl,re=re,X=X,dim=dim)
if __name__=='__main__':
    os.makedirs(DATA,exist_ok=True);d=build();np.savez(DATA+'/group.npz',**d);print('17 irreps',sorted(d['dim'].tolist()),'saved')
