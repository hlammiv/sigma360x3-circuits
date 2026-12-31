"""Small blocks v as gates. Levels (K,cs,cu): id=000, l'-charge c=0..3 -> K=1,(cs,cu). Classes from the labels:
 P,Qf,F30,F33 (au=1), A,B (both 4-dim), c0,c2 (both 1-dim). Ancillas x0.. hold flags and are returned to 0."""
import numpy as np, collections
from circ1 import Circ,Q,part1,part2
from math import asin,acos,sqrt,degrees
AN=['x%d'%i for i in range(24)];ALL=Q+AN;POS={q:i for i,q in enumerate(ALL)}
def bitv(I,q):return (I>>POS[q])&1
def srun(ops,I,A):
    """sparse run. I basis labels (sorted), A rows"""
    for o in ops:
        k,c,t=o[:3];m=np.ones(len(I),bool)
        for q in c:m&=(bitv(I,q[1:])==0) if q[0]=='!' else (bitv(I,q)==1)
        if k=='ph':A[m]*=np.exp(1j*np.pi*o[3]/4);continue
        b=1<<POS[t]
        if k=='mcx':I=np.where(m,I^b,I);continue
        L=np.unique(I[m]&~b);full=np.union1d(I,np.concatenate([L,L|b]));B=np.zeros((len(full),A.shape[1]),A.dtype);B[np.searchsorted(full,I)]=A[np.arange(len(I))] if len(np.unique(I))==len(I) else 1/0
        i=np.searchsorted(full,L);j=np.searchsorted(full,L|b);a,d=B[i].copy(),B[j].copy()
        if k=='h':B[i],B[j]=(a+d)/2**.5,(a-d)/2**.5
        else:co,si=np.cos(o[3]/2),np.sin(o[3]/2);B[i],B[j]=co*a-si*d,si*a+co*d
        keep=np.abs(B).max(1)>1e-6;I,A=full[keep],B[keep]
    return I,A
h=lambda s:2*asin(s)
be,ep,de,t60,t1,t26=h(sqrt(.4)),h(.25),h(sqrt(.625)),h(sqrt(.75)),h(sqrt(.1)),2*(np.pi-asin(sqrt(.8)))
# A: rows over (m,u,zero) with u=-p' ; choose which irrep sits at K=0 -> angles za,y,zb
MA=np.array([[-3*sqrt(5),-3,sqrt(10)],[1,-3*sqrt(5),-3*sqrt(2)],[3*sqrt(2),-sqrt(10),6]])/8   # exact form from Bin Xu
def euler(r0):
    row=MA[r0]*(1 if MA[r0][0]>0 else -1);y=acos(row[0]);za=np.arctan2(row[2]/np.sin(y),-row[1]/np.sin(y))   # K0 row = cy m - sy(cos za u - sin za 0)
    Rz=lambda a:np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]]);Ry=lambda a:np.array([[np.cos(a),-np.sin(a),0],[np.sin(a),np.cos(a),0],[0,0,1]])
    X=Ry(y)@Rz(za);o=[i for i in range(3) if i!=r0];v=MA[o[0]]@X.T;zb=np.arctan2(-v[2],v[1]);Y=Rz(zb)@X;assert np.allclose(np.abs(Y@MA.T).max(1),1,atol=1e-12)
    return 2*za,2*y,2*zb
zA,yA,zB=euler(1);zA,zB=-zA,-zB
class V:
    def __init__(s):s.C=Circ();s.n=0
    def anc(s):s.n+=1;return 'x%d'%(s.n-1)
    def multi(s,t,classes,tag,const=True):
        """rotation of t by angle a_i when flag f_i (exclusive ancillas) is set, 0 otherwise: r+1 rotations"""
        s.C.ry(t,sum(a for _,a in classes)/2,tag)
        for f,a in classes:s.C.ph(f'{f} {t}',4);s.C.ry(t,-a/2,tag);s.C.ph(f'{f} {t}',4)
def flags(v):
    C=v.C;f={k:v.anc() for k in('zj','zB','F1','P','Qf','F33','F30','w','oo','A','B','cc','c0','c2')};n0=len(C.ops)
    C.mcx('!j1 !j0',f['zj']);C.mcx('!Bu !Bs',f['zB']);C.mcx('au j0 Bu',f['F1'])
    C.mcx('Bs','j1');C.mcx(f"{f['F1']} !j1",f['P']);C.mcx(f['F1'],f['Qf']);C.mcx(f['P'],f['Qf']);C.mcx('Bs','j1')
    C.mcx(f"au {f['zj']} {f['zB']}",f['F33'])
    C.mcx(f"au j0 {f['zB']}",f['F30']);C.mcx(f"au Bu {f['zj']}",f['F30'])
    # orientation: odd charge is c=3 rather than c=1
    C.mcx(f"au !Bs !j0",f['w']);C.mcx(f"au !Bs j1 j0",f['w'])
    C.mcx('bu','bs');C.mcx('Bu','Bs')                      # bs, Bs now mark 4-dim irreps (au=0)
    C.mcx('!au bs Bs',f['oo']);C.mcx('!au !bs !Bs !j0',f['cc']);C.mcx('Bu','bu');C.mcx(f"{f['oo']} !bu",f['A']);C.mcx(f['oo'],f['B']);C.mcx(f['A'],f['B']);C.mcx('Bu','bu')
    C.mcx('Bu','Bs');C.mcx('bu','bs')
    C.mcx(f"{f['cc']} !j1",f['c0']);C.mcx(f['cc'],f['c2']);C.mcx(f['c0'],f['c2'])
    return f,C.ops[n0:]
def small():
    v=V();C=v.C;f,fo=flags(v);g=[v.anc() for _ in range(6)]
    F=lambda k:f[k]
    # au=1: S on odd c, sign flips; au=0: A and B phases
    C.ph('au cu',2);C.ph('as cu',4);C.ph(f"{F('Qf')} !j1 cu",4);C.ph(f"{F('F30')} {F('zj')} cu",4);C.ph(f"{F('P')} j1 cs",4)
    C.ph(f"{F('F33')} K",4);C.ph(f"{F('F33')} cu",4)
    C.mcx(f"{F('A')} bu",g[4]);C.ph(f'{g[4]} cu',2);C.ph(f'{g[4]} cs',4);C.mcx(f"{F('A')} bu",g[4])
    C.mcx(f"{F('B')} cu",g[4]);C.ph(g[4],-1);C.mcx(f"{F('B')} cu",g[4]);C.ph(f"{F('B')} cs",2)
    C.mcx(f"{F('w')} cu",'cs')                             # odd level -> (cs,cu)=(0,1) for Q, 30
    def AND(c,a):C.mcx(c,a)
    # L0: H on c=1,3
    s=g[0]
    for k in('F33','oo'):C.mcx(F(k),s)
    C.h('cs',f'{s} cu')
    for k in('F33','oo'):C.mcx(F(k),s)
    C.mcx('K','cs')                                        # 0:(1,0) E:(1,1) 2:(0,0) O:(0,1) with K=1, id=000
    C.mcx(f"{F('F33')} K !cs",'cu')                       # F33: O -> (0,0)
    for k in('P','A','c2','F33'):C.mcx(F(k),s)
    C.h('K',f'{s} !cs !cu')
    for k in('P','A','c2','F33'):C.mcx(F(k),s)
    C.h('cu',f"{F('B')} !cs")
    # A: s = combination of p and E, moved to cu=1
    C.mcx(f"{F('A')} cu",'cs')                             # E:(0,1) O:(1,1)
    q=g[1];C.mcx(f"{F('A')} K !cs",q);v.multi('cu',[(q,t26)],'a26');C.mcx(f"{F('A')} K !cs",q)
    # layer beta / zA on cs
    C.mcx(f"{F('Qf')} cs",'cu')                            # Q: odd (1,0), 0 (1,1)
    for k in('P','Qf','F33'):C.mcx(F(k),s)
    q2=g[2]
    # A keeps cs-independent copy conditions: K=1, cu=0
    C.mcx(f'{s} K !cu',q);C.mcx(f"{F('A')} K !cu",q2);v.multi('cs',[(q,be),(q2,zA)],'beta,zA');C.mcx(f"{F('A')} K !cu",q2);C.mcx(f'{s} K !cu',q)
    for k in('P','Qf','F33'):C.mcx(F(k),s)
    # layer eps / yA on K
    C.mcx(f"{F('P')} !cs !cu",q);C.mcx(f"{F('A')} !cs !cu",q2);v.multi('K',[(q,ep),(q2,yA)],'eps,yA');C.mcx(f"{F('A')} !cs !cu",q2);C.mcx(f"{F('P')} !cs !cu",q)
    C.mcx(f"{F('A')} K !cu",q);v.multi('cs',[(q,zB)],'zB');C.mcx(f"{F('A')} K !cu",q)
    # layer on cu
    C.mcx(f"{F('Qf')} !cu",'cs')
    C.mcx(f"{F('c0')} K",'cu');C.mcx(f"{F('c0')} !K",'cs');C.mcx(f"{F('c0')} !cu",'K')
    for k in('B','c0'):C.mcx(F(k),s)
    q3=g[3];C.mcx(f"{F('Qf')} cs",q);C.mcx(f"{F('F30')} cs",q2);C.mcx(f'{s} cs',q3)
    v.multi('cu',[(q,de),(q2,t60),(q3,t1)],'delta,60,theta1')
    C.mcx(f'{s} cs',q3);C.mcx(f"{F('F30')} cs",q2);C.mcx(f"{F('Qf')} cs",q)
    for k in('B','c0'):C.mcx(F(k),s)
    return v,f,fo
def finish(v,f,fo,phases=()):
    C=v.C;s='x14';F=lambda k:f[k]
    # split conjugate pairs: B X=(1,0) Y=(0,1); A s=(0,1) O=(1,1); F33 (1,0),(1,1)
    C.mcx(f"{F('A')} cs",'cu');C.mcx(f"{F('oo')} cu",'cs')
    for k in('F33','oo'):C.mcx(F(k),s)
    C.ph(f'{s} K cs cu',2)
    C.h('cu',f'{s} K cs')
    for k in('F33','oo'):C.mcx(F(k),s)
    C.ops+=fo[::-1]
    return C.ops
