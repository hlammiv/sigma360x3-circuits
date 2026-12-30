"""Check the QASM files themselves on all 1080 group elements. Reads only qasm/*.qasm and data/group.npz (group table and characters);
none of the circuit definitions in src/ is imported.   python verify.py [name ...]   (default: all; about a minute)"""
import sys,os,re,itertools
import numpy as np
from math import pi
H=os.path.dirname(os.path.abspath(__file__));z=np.load(H+'/data/group.npz');G,T,inv,cl,re_,X,dim=(z[k] for k in('G','T','inv','cl','re','X','dim'));N=1080
MUL=np.array([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],np.uint8);mm=lambda a,b:(lambda p:p[...,0,:]^p[...,1,:]^p[...,2,:])(MUL[a[...,:,:,None],b[...,None,:,:]])
bits=lambda M:np.stack([M.reshape(len(M),9)[:,k//2]>>(k%2)&1 for k in range(18)],1).astype(np.uint8);W18=1<<np.arange(18,dtype=np.int64)
DEF={'rccx':'h c;t c;cx b c;tdg c;cx a c;t c;cx b c;tdg c;h c','rc3x':'h d;t d;cx c d;tdg d;h d;cx a d;t d;cx b d;tdg d;cx a d;t d;cx b d;tdg d;h d;t d;cx c d;tdg d;h d'}
DEF['rc3xdg']=';'.join({'t':'tdg','tdg':'t'}.get(s.split()[0],s.split()[0])+' '+' '.join(s.split()[1:]) for s in DEF['rc3x'].split(';')[::-1])
def load(name):
    pos={};ops=[];hd=[]
    for l in open(f'{H}/qasm/{name}.qasm'):
        l=l.strip()
        if l.startswith('//'):hd.append(l[3:]);continue
        if not l or l.startswith(('OPENQASM','include','gate')):continue
        if l.startswith('qreg'):
            r,k=re.match(r'qreg (\w+)\[(\d+)\]',l).groups();[pos.__setitem__(f'{r}[{i}]',len(pos)) for i in range(int(k))];continue
        g,a,q=re.match(r'(\w+)(?:\((.*)\))? (.*);',l).groups();q=[pos[x] for x in q.split(',')]
        if g in DEF:
            for s in DEF[g].split(';'):s=s.split();ops.append((s[0],None,[q['abcd'.index(x)] for x in s[1:]]))
        else:ops.append((g,eval(a,{'pi':pi}) if a else None,q))
    return pos,ops,'\n'.join(hd)
def run(ops,I,A):
    """sparse: distinct basis labels I, amplitudes A[label,column]"""
    b=lambda q:(I>>q&1)==1
    for g,a,q in ops:
        if g in('x','cx','ccx'):
            m=np.ones(len(I),bool)
            for c in q[:-1]:m&=b(c)
            I=I^(m.astype(np.int64)<<q[-1]);continue
        if g in('t','tdg','u1','cu1','rz'):
            a={'t':pi/4,'tdg':-pi/4}.get(g,a);m=np.ones(len(I),bool)
            for c in q:m&=b(c)
            if g=='rz':A=A*np.exp(-.5j*a)
            A[m]*=np.exp(1j*a);continue
        m=np.ones(len(I),bool) if len(q)==1 else b(q[0]);t=np.int64(1)<<q[-1];L=np.unique(I[m]&~t);F=np.union1d(I,np.concatenate([L,L|t]));B=np.zeros((len(F),A.shape[1]),complex);B[np.searchsorted(F,I)]=A
        i,j=np.searchsorted(F,L),np.searchsorted(F,L|t);u,v=B[i].copy(),B[j].copy();c,s=np.cos((a or 0)/2),np.sin((a or 0)/2)
        if g in('h','ch'):B[i],B[j]=(u+v)/2**.5,(u-v)/2**.5
        elif g=='ry':B[i],B[j]=c*u-s*v,s*u+c*v
        else:raise ValueError(g)
        k=abs(B).max(1)>1e-9;I,A=F[k],B[k]
    return I,A
def classical(ops,B):
    for g,_,q in ops:
        assert g in('x','cx','ccx');m=np.ones(len(B),np.uint8)
        for c in q[:-1]:m=m&B[:,c]
        B[:,q[-1]]^=m
    return B
pad=lambda b,n:np.concatenate([b,np.zeros((len(b),n-b.shape[1]),np.uint8)],1)
val=lambda h,k:float(re.search(k+r' = ([-0-9.e]+)',h).group(1).rstrip('.'))
PHI=(1+5**.5)/2;Ga=np.abs(re_-PHI)<1e-6;assert Ga.sum()==72;lam=np.array([72-(X[r][cl[Ga]].sum().real/dim[r]) for r in range(17)])
ker=lambda w:(lambda f:f[cl[T[inv]]])(np.array([(dim*X[:,c]*w).sum()/N for c in range(17)]))     # K[g,h]=sum_rho w d/N chi(g^-1 h)
def label_index():
    """|label> of g from g = x^bt y^ct w^k x^b y^c z^a f^j with the matrices of the README"""
    al={0:1,1:2,2:3};idx={k:i for i,k in enumerate(bits(G)@W18)};M=lambda r:idx[int(bits(np.array([r],np.uint8))[0]@W18)]
    x,y,zz,f,w=(M(r) for r in GEN);mul=lambda *a:__import__('functools').reduce(lambda p,q:T[p,q],a,M(np.eye(3,dtype=np.uint8)));pw=lambda g,k:mul(*[g]*k);tr={0:0,1:1,2:3};out=np.zeros(N,np.int64)-1
    for K,bt,ct in [(0,0,0)]+[(1,p,q) for p in range(3) for q in range(3)]:
        for a,b,c,j in itertools.product(range(3),range(3),range(3),range(4)):
            out[mul(pw(x,bt),pw(y,ct),pw(w,K),pw(x,b),pw(y,c),pw(zz,a),pw(f,j))]=tr[a]|tr[b]<<2|tr[c]<<4|tr[bt]<<6|tr[ct]<<8|j<<10|K<<12
    assert out.min()>=0 and len(set(out))==N;return out
GEN=[[[1,0,0],[0,2,0],[0,0,3]],[[0,1,0],[0,0,1],[1,0,0]],[[2,0,0],[0,2,0],[0,0,2]],[[1,1,1],[1,2,3],[1,3,2]],[[1,1,1],[0,2,3],[0,3,2]]]
def t_inverse(n):
    p,o,h=load(n);B=classical(o,pad(bits(G),len(p)));return (B==pad(bits(G[inv]),len(p))).all(),'g -> g^-1, ancilla restored'
def t_mult(n):
    p,o,h=load(n);rng=np.random.default_rng(0);b=bits(G);ok=True
    for s in range(0,N,12):          # 90 shifts x 1080 pairs, random target
        sh=np.roll(np.arange(N),s);r=rng.integers(0,2,(N,18),np.uint8);B=classical(o,np.concatenate([b,b[sh],r],1));ok&=(B==np.concatenate([b,b[sh],r^bits(G[T[np.arange(N),sh]])],1)).all()
    m=rng.integers(0,4,(2,100000,3,3),np.uint8);B=classical(o,np.concatenate([bits(m[0]),bits(m[1]),bits(0*m[0])],1));ok&=(B[:,36:]==bits(mm(m[0],m[1]))).all()
    return ok,'97,200 group pairs with random targets, and 100,000 random 3x3 matrices'
def eye_in(lab):o=np.argsort(lab);A=np.zeros((N,N),complex);A[np.arange(N),o]=1;return lab[o],A
def back(I,A,lab):
    s=np.argsort(lab);assert np.array_equal(np.sort(I),lab[s]),'ancillas or register not restored';M=np.zeros((N,N),complex);M[s[np.searchsorted(lab[s],I)]]=A;return M
def t_trace(n):
    p,o,h=load(n);th=val(h,'theta');lab=bits(G)@W18;I,A=eye_in(lab);M=back(*run(o,I,A),lab);d=abs(M-np.diag(np.exp(1j*th*re_))).max();return d<1e-9,'phase error %.1e'%d
def t_conv(n):
    p,o,h=load(n);B=classical(o,pad(bits(G),len(p)));w=dict(re.findall(r'(\w+\[\d\]) +is on (\w+\[\d+\])',h));L=['a[0]','a[1]','b[0]','b[1]','c[0]','c[1]','bt[0]','bt[1]','ct[0]','ct[1]','j[0]','j[1]','k[0]'];c=[p[w[l]] for l in L]
    rest=[q for q in range(len(p)) if q not in c];return (B[:,c].astype(np.int64)@(1<<np.arange(13,dtype=np.int64))==label_index()).all() and not B[:,rest].any(),'labels as defined, other qubits cleared'
def t_fourier(n):
    p,o,h=load(n);I,A=run(o,*eye_in(label_index()));u=abs(A@A.conj().T-np.eye(N)).max();W=np.array([np.einsum('ig,ig->i',A@ker(np.eye(17)[r]).T,A.conj()).real for r in range(17)])
    W2=np.array([np.einsum('ig,ig->i',A@ker(np.eye(17)[r]),A.conj()).real for r in range(17)]);W=max((W,W2),key=lambda w:w.max(0).min());ok=len(I)==N and (I<1<<13).all() and u<1e-9 and W.max(0).min()>1-1e-9 and sorted(np.bincount(W.argmax(0),minlength=17))==sorted(dim**2)
    return ok,'unitary to %.0e, ancillas restored, every output state in one irrep, d^2 states each'%u
def t_electric(n):
    p,o,h=load(n);tau=val(h,'tau');lab=label_index() if 'label' in n else bits(G)@W18;M=back(*run(o,*eye_in(lab)),lab);d=min(abs(M-k).max() for k in(lambda K:(K,K.T))(ker(np.exp(-1j*tau*(lam-72)))));return d<1e-9,'exp(-i tau (H_E-72)), error %.1e'%d
TESTS=dict(inverse=t_inverse,multiplication=t_mult,multiplication_81=t_mult,trace=t_trace,conversion=t_conv,fourier=t_fourier,electric_label=t_electric,electric_step=t_electric)
if __name__=='__main__':
    bad=0
    for n in sys.argv[1:] or TESTS:
        ok,msg=TESTS[n](n);bad+=not ok;print('%-20s %s  %s'%(n,'ok    ' if ok else 'FAILED',msg),flush=True)
    sys.exit(bad)
