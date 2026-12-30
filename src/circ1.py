"""Gate list for everything except the small blocks v. Input label: g = t_k h, h = x^b y^c z^a f^j, t = e (K=0,B=C=0) or x^B y^C w (K=1).
Trits (u,s): 0=(0,0) 1=(1,0) 2=(1,1). E = eigenbasis of F3, F3 = E diag(1,-1,i) E^T; F3 costs two rotations also when controlled."""
from sim import *
TH=2*np.arccos(np.sqrt((1+1/np.sqrt(3))/2))
def core(C,u,s,ctl=''):C.ph(f'{u} !{s} '+ctl,4);C.ph(f'{s} '+ctl,2)
def f3(C,r,ctl=''):
    u,s=r+'u',r+'s';C.h(s,u);C.ry(u,-TH,'E');core(C,u,s,ctl);C.ry(u,TH,'E');C.h(s,u)
def cry(C,t,th,bad,tag):
    """Ry(th) on t unless one of the control strings in bad holds (disjoint conditions)"""
    C.ry(t,th/2,tag);[C.ph(b+' '+t,4) for b in bad];C.ry(t,th/2,tag);[C.ph(b+' '+t,4) for b in bad]
def fred(C,c,a,b):C.mcx(b,a);C.mcx(c+' '+a,b);C.mcx(b,a)
def add3(C,x,y,ctl):
    C.mcx(f'{x}s {y}u',y+'s');C.mcx(f'{x}u {y}u '+ctl,y+'s');C.mcx(f'{x}u !{y}s '+ctl,y+'u');C.mcx(f'{x}s {y}u',y+'s')
R=dict(b=('bs','bu'),c=('cs','cu'),B=('Bs','Bu'),C=('Cs','Cu'),j=('j1','j0'))     # (high, low) of a Z4 code
def add4(C,x,y,ctl=''):
    (x1,x0),(y1,y0)=R[x],R[y];C.mcx(f'{x0} {y0} '+ctl,y1);C.mcx(f'{x1} '+ctl,y1);C.mcx(f'{x0} '+ctl,y0)
def sub4(C,x,y,ctl=''):
    n=len(C.ops);add4(C,x,y,ctl);C.ops[n:]=C.ops[n:][::-1]
def neg4(C,y,ctl):C.mcx(f'{R[y][1]} '+ctl,R[y][0])
def ntrans(C,r1,r2,K,sign):
    """(b,c) -> matrix elements. au=1: r1=l, r2=second index, both as f-charge code; au=0: r1=type (1,0)=O0,(0,1)=O1,(0,0)=char, r2=Z4 Fourier label"""
    u1,s1,u2,s2=r1+'u',r1+'s',r2+'u',r2+'s'
    C.mcx(f'as {u2}',s2);f3(C,r2,K)
    add3(C,r2,r1,'au')
    C.h(s1,u1);C.ry(u1,-TH,'E');core(C,u1,s1,'!au '+K);cry(C,u1,TH,[f'au !{s1} '+K],'E');C.h(s1,u1+' !au')
    C.h(s2,u2+' au');cry(C,u2,-TH,['!au',f'au {s2}']+(['au !K !'+s2] if K else []),'E')
    for r in(r1,r2):                                            # eigenvector label -> charge code 3,1,0 = high s, low u
        fred(C,'au '+K,r+'u',r+'s');C.mcx('au '+K,r+'u');C.mcx('au '+K,r+'s')
    q='!au '
    C.mcx(q+s2,s1);C.mcx(q+f'!{u1} {s1}',s2);C.mcx(q+u2,u1);fred(C,q+u1,s1,s2);fred(C,q+'!'+u1,s1,u2)
    for N in (q+u1,q+s1):C.h(s2,N)
    for N in (q+u1,q+s1):C.ph(f'{N} {u2} {s2}',2*sign)
    for N in (q+u1,q+s1):C.h(u2,N)
    fred(C,q,u2,s2)
def part1():
    C=Circ()
    f3(C,'a');C.mcx('as j0','j1')
    ntrans(C,'b','c','',1)
    C.h('j1');C.ph('j1 j0',2);C.h('j0');fred(C,'','j1','j0')      # QFT4 on j
    for a,b in(('bu','cu'),('bs','cs')):fred(C,'au',a,b)          # au=1: b=m, c=l'
    sub4(C,'b','j','au');add4(C,'j','c')                          # au=1: j=chi_sigma ; c = f-charge of l' (all sectors)
    return C
def part2():
    C=Circ();ntrans(C,'B','C','K',-1)
    add4(C,'c','C');neg4(C,'C','K')
    for a,b in(('Bu','Cu'),('Bs','Cs')):fred(C,'K au',a,b)
    add4(C,'B','C','K au')                                       # C = f-charge of l, B = chi_tau (au=1)
    C.mcx('!K au j0','Bu');C.mcx('!K au j1','Bs');C.mcx('!K !au bu','Bu');C.mcx('!K !au bs','Bs')
    C.mcx('!K Cu','cu');C.mcx('!K Cs','cs')
    return C
def cost(ops):
    """Toffoli-equivalents: k controls -> 2(k-2)+1 with clean ancillas; controlled phases/H reduce to the same with one more target"""
    n=collections.Counter();rot=0
    for o in ops:
        k=len(o[1])
        if o[0]=='ry':rot+=1
        elif o[0]=='mcx':n['tof']+=0 if k<2 else 2*k-3;n['cx']+=k==1
        elif o[0]=='ph':
            if o[3]%4==0:n['tof']+=0 if k<3 else 2*k-5          # Z-type
            else:n['cs' if k==2 else ('s' if k==1 else 'ccs')]+=1;n['tof']+=0 if k<3 else 2*(k-2)
        elif o[0]=='h':n['ch']+=k>0;n['tof']+=0 if k<2 else 2*(k-1)
    return rot,dict(n)
