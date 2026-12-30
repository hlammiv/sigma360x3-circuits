"""Conversion |g>_18 -> |a,b,c,j,K,B,C>_13 |0>, in place, for g = t x^b y^c z^a f^j, t=e (K=0) or x^B y^C w39. Classical reversible gates; ancillas x* returned to 0.
Column k of g is a point times a phase: T=0: alpha^s e_i ; T=1: alpha^s (1,alpha^i,alpha^2i). x: T0 s+=i, T1 i+=1. y: T0 i-=1, T1 s+=i. w: T ^= (i!=0)."""
import numpy as np
G=[]                                   # gates (controls tuple, target)
def X(c,t):G.append((tuple(c.split()),t))
def neg(x):X(x+'u',x+'s')
def fred(c,a,b):X(b,a);X(f'{c} {a}',b);X(b,a)
def add(x,y,ctl=None,sg=1):
    if sg<0:neg(x)
    X(f'{x}s {y}u',y+'s')
    if ctl is None:X(f'{x}u {y}u',y+'s');X(f'{x}u !{y}s',y+'u')
    else:X(f'{x}u {ctl}','w0');X(f'w0 {y}u',y+'s');X(f'w0 !{y}s',y+'u');X(f'{x}u {ctl}','w0')
    X(f'{x}s {y}u',y+'s')
    if sg<0:neg(x)
def padd(p,q,y,sg=1):                    # y += sg p q
    X(f'{p}s {q}u',q+'s');add(q,y,p+'u',sg);X(f'{p}s {q}u',q+'s')
REN={}
def column(k):
    v=lambda r,b:f'm{r}{k}{b}'          # entry bit b of row r column k
    z='w1'
    X(f'!{v(0,0)} !{v(0,1)}',z)
    for b in(0,1):X(v(2,b),v(1,b));X(f'{z} {v(1,b)}',v(0,b));X(v(2,b),v(1,b))
    p,q=v(0,0),v(0,1);X(q,p);X('',p)     # phase trit: u=q, s=p
    for r in(1,2):
        c0,c1=v(r,0),v(r,1)              # times alpha^-s
        X(f'{p} {c0}',c1);X(f'{q} {c1}',c0);X(p,q);X(f'{q} {c0}',c1);X(p,q)
    b=[v(1,0),v(1,1),v(2,0),v(2,1)]
    X(b[3],b[1]);X(f'{b[0]} {b[2]}',b[3]);X(b[2],b[0]);X(b[3],b[2])
    REN.update({f's{k}u':q,f's{k}s':p,f'T{k}':b[3],f'i{k}u':b[0],f'i{k}s':b[2],f'o{k}':b[1]})
    X(f'!T{k} i{k}u',z)
def build():
    for k in range(3):column(k)
    X('T0','T2');X('T1','T2');X('T2','T0');X('T2','T1');REN['J0']='T2'
    X('!T0 !T1','o0');X('','o0');REN['K']='o0';REN['Mu'],REN['Ms']='o1','o2'
    # -M = sum t_k i_k
    X('T0 i0u','Mu');X('T0 i0s','Ms');add('i1','M','T1');X('T0','T1');add('i2','M','T1');X('T0','T1')
    add('i0','i2');add('i1','i2');add('M','i2',sg=-1);REN['Pu'],REN['Ps']='i2u','i2s'
    neg('M');add('P','M',sg=-1)
    for k in(0,1):add('P',f'i{k}',sg=-1);add('M',f'i{k}',f'T{k}',-1)
    add('P','M')
    for k in(0,1):X(f'K i{k}u',f'T{k}')
    add('s0','s2');add('s1','s2')
    for k in(0,1):add('s2',f's{k}',f'i{k}u')
    add('i0','i1',sg=-1);X('','i1u');REN['J1']='i1s'
    add('s0','s1',sg=-1);add('s2','s0','!J0',-1);X('J0 s2u','s2s');padd('P','M','s2',-1);X('J1 s1u','s1s')                  # s1 = r'
    for b in'us':fred('J0','P'+b,'s1'+b)
    padd('s1','i0','s0',-1)
    for b in'us':fred('J0','P'+b,'s1'+b)
    X('J0 Pu','Ps');add('P','s1');X('J0 Pu','Ps')
    for b in'us':fred('J0','P'+b,'M'+b);fred('!J0','i0'+b,'s1'+b)
    neg('P');X('!J0 s1u','s1s')
    return dict(a='s0',b='i0',c='s1',B='M',C='P')
def res(q):
    n='!' if q[0]=='!' else '';q=q.lstrip('!')
    while q in REN:q=REN[q]
    return n+q
def circuit():
    """names resolved: physical wires m{r}{c}{b}, work w0,w1; returns gates and the wire of every output label bit"""
    G.clear();REN.clear();out=build();g=[(tuple(res(c) for c in cs),res(t)) for cs,t in G]
    o={'K':res('K'),'j0':res('J0'),'j1':res('J1')}
    for l,r in out.items():
        for b in'us':o[l+b]=res(r+b)
    return g,o
