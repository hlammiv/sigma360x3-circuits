"""Full trace gate: Lambda, s, three entries of g^2, two central flags, 9 rotations, undo. 32 qubits, 40+40 relative-phase Toffoli equivalents.
Gates: X, CX, RCC (relative-phase, two controls, 4 T), RC3 (relative-phase, three controls, 8 T), RZ. Checked on all 1080 elements."""
import numpy as np, itertools, sys, os
from group import *
from qiskit import QuantumCircuit
from qiskit.circuit.library import RCCXGate, RC3XGate
P9=[(0,1,1,0,1,1),(0,1,1,1,0,1),(0,1,1,1,1,1),(1,0,0,1,0,1),(1,0,0,1,1,1),(1,0,1,0,0,1),(1,1,0,1,0,1),(1,1,0,1,1,1),(1,1,1,1,1,1)]
e=lambda i,j,b:2*(3*i+j)+b
S=(18,19);U={(0,1):(20,21),(1,2):(22,23),(2,0):(24,25)};KA,KB,K1=26,27,28;LA,LB,K2=29,30,31;N=32
D1=(e(0,0,0),e(0,0,1));T=(e(1,1,0),e(1,1,1));D2=(e(2,2,0),e(2,2,1))
E=lambda i,j:(e(i,j,0),e(i,j,1))
def coeffs():
    z=np.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'data','group.npz'));G,R,inv=z['G'],z['re'],z['inv'];tr=lambda h:h[:,0,0]^h[:,1,1]^h[:,2,2]
    t=tr(G);s=tr(G[inv])^MUL[t,t];kap=lambda h:((h[:,0,1]|h[:,1,2]|h[:,2,0])==0).astype(int)
    X=np.stack([t&1,t>>1,s&1,s>>1,kap(G),kap(mm(G,G))],1).astype(int)
    A=np.array([[(-1.)**(sum(a*b for a,b in zip(p,x))%2) for p in P9] for x in X]);c,_,rk,_=np.linalg.lstsq(A,R,rcond=None)
    return c,abs(A@c-R).max(),rk
def acc(g,z,prods,sq=()):   # z += sum x*y (three relative-phase Toffolis each)
    g.append(('CX',z[0],z[1]))
    for x,y in prods:g.append(('RCC',x[0],y[0],z[0]))
    g.append(('CX',z[0],z[1]))
    for x,y in prods:g.append(('RCC',x[1],y[1],z[0]))
    pre=[('CX',a[0],a[1]) for x in prods for a in x]
    g+=pre
    for x,y in prods:g.append(('RCC',x[1],y[1],z[1]))
    g+=pre
def flag(g,six,A,B,K):
    for q in six:g.append(('X',q))
    g.append(('RC3',*six[:3],A));g.append(('RC3',*six[3:],B));g.append(('RCC',A,B,K))
    for q in six:g.append(('X',q))
def lam_circ():
    g=[]
    for b in(0,1):
        a,m,c=e(0,0,b),e(1,1,b),e(2,2,b)
        g+=[('CX',m,a),('CX',m,c),('CX',a,m),('CX',c,m)]   # a=g11+g22, c=g22+g33, m=g22+a+c=g11+g22+g33
    return g
def compute():
    g=[];x=D1;y=D2
    acc(g,S,[(D1,D2),(E(0,1),E(1,0)),(E(0,2),E(2,0)),(E(1,2),E(2,1))])
    for d in(D1,D2):g+=[('CX',d[0],S[0]),('CX',d[1],S[0]),('CX',d[1],S[1])]
    acc(g,U[0,1],[(E(0,1),D1),(E(0,2),E(2,1))])
    acc(g,U[1,2],[(E(1,2),D2),(E(1,0),E(0,2))])
    g+=[('CX',D2[b],D1[b]) for b in(0,1)]
    acc(g,U[2,0],[(E(2,0),D1),(E(2,1),E(1,0))])
    g+=[('CX',D2[b],D1[b]) for b in(0,1)]
    flag(g,[*E(0,1),*E(1,2),*E(2,0)],KA,KB,K1)
    flag(g,[*U[0,1],*U[1,2],*U[2,0]],LA,LB,K2)
    return g
def diag(c):   # all nine parities contain kappa(g^2): one target, shortest closed walk
    q=[T[0],T[1],S[0],S[1],K1];v=[p[:5] for p in P9];d=lambda a,b:sum(i!=j for i,j in zip(a,b));o=(0,)*5
    from functools import lru_cache
    @lru_cache(None)
    def f(last,left):
        if not left:return d(v[last],o),()
        return min((d(v[last],v[i])+f(i,left-{i})[0],(i,)+f(i,left-{i})[1]) for i in left)
    al=frozenset(range(9));best=min((d(o,v[i])+f(i,al-{i})[0],(i,)+f(i,al-{i})[1]) for i in al)
    g=[];cur=o
    for i in best[1]:
        g+=[('CX',q[k],K2) for k in range(5) if cur[k]!=v[i][k]];g.append(('RZ',K2,-2*c[i]));cur=v[i]
    return g+[('CX',q[k],K2) for k in range(5) if cur[k]]
def full(c):
    L,C=lam_circ(),compute();return L+C+diag(c)+[(*g[:1]+('dg',)*(g[0] in('RCC','RC3')),*g[1:]) for g in C[::-1]]+L[::-1]
def qc(g,th,n=N):
    q=QuantumCircuit(n)
    for a in g:
        dg='dg' in a;w=[x for x in a[1:] if x!='dg']
        if a[0]=='X':q.x(w[0])
        elif a[0]=='CX':q.cx(*w)
        elif a[0]=='CCX':q.ccx(*w)
        elif a[0]=='RZ':q.rz(w[1]*th,w[0])
        else:q.append((RCCXGate() if a[0]=='RCC' else RC3XGate()).inverse() if dg else (RCCXGate() if a[0]=='RCC' else RC3XGate()),w)
    return q
def run(g,B,th):   # basis states: bits and phases. RCC/RC3 matrices are monomial
    B=B.copy();ph=np.ones(len(B),complex);M={k:G_.to_matrix() for k,G_ in(('RCC',RCCXGate()),('RC3',RC3XGate()))}
    for a in g:
        w=[x for x in a[1:] if x!='dg']
        if a[0]=='X':B[:,w[0]]^=1
        elif a[0]=='CX':B[:,w[1]]^=B[:,w[0]]
        elif a[0]=='CCX':B[:,w[2]]^=B[:,w[0]]&B[:,w[1]]
        elif a[0]=='RZ':ph*=np.exp(-.5j*w[1]*th*(1-2.*B[:,w[0]]))
        else:
            m=M[a[0]];m=m.conj().T if 'dg' in a else m
            i=sum(B[:,q].astype(int)<<k for k,q in enumerate(w));o=abs(m).argmax(0)[i];ph*=m[o,i]
            assert np.allclose(abs(m).max(0),1)
            for k,q in enumerate(w):B[:,q]=(o>>k)&1
    return B,ph
if __name__=='__main__':
    c,err,rk=coeffs();print('coefficients',np.round(c,6),'max error',err,'rank',rk)
    z=np.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'data','group.npz'));G,R=z['G'],z['re'];b=bits(G);B=np.concatenate([b,np.zeros((len(b),N-18),np.uint8)],1);g=full(c)
    for th in(.7312,2.9):
        o,ph=run(g,B,th);print('theta',th,'register and ancillas restored',(o==B).all(),'max phase error',abs(ph-np.exp(1j*th*R)).max())
    n={k:sum(a[0]==k for a in g) for k in('CX','X','RCC','RC3','RZ')};print(n,'T =',4*n['RCC']+8*n['RC3'],'+',n['RZ'],'rotations; qubits',N)
