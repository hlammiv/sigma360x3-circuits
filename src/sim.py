"""Tiny simulator for the 13-qubit data register with gate counting. State: array (2^13, ncol). Logic is given as functions on named bits, each
realised by explicit multi-controlled X gates (mcx), so Toffolis are counted from real gates."""
import numpy as np, collections
Q=['au','as','bu','bs','cu','cs','j1','j0','K','Bu','Bs','Cu','Cs'];pos={q:i for i,q in enumerate(Q)};NQ=len(Q);IDX=np.arange(1<<NQ)
bit=lambda q:(IDX>>pos[q])&1
class Circ:
    def __init__(s):s.ops=[]
    def add(s,*o):s.ops.append(o);return s
    # controls: string like 'au !as K'
    def mcx(s,c,t):return s.add('mcx',tuple(c.split()),t)
    def h(s,t,c=''):return s.add('h',tuple(c.split()),t)
    def ry(s,t,th,tag=''):return s.add('ry',(),t,th,tag)
    def ph(s,c,k):return s.add('ph',tuple(c.split()),None,k)      # phase exp(i pi k/4) when all listed bits are satisfied
def mask(c):
    m=np.ones(1<<NQ,bool)
    for q in c:m&=(bit(q[1:])==0) if q[0]=='!' else (bit(q)==1)
    return m
def run(ops,psi):
    psi=psi.copy()
    for o in ops:
        k,c,t=o[:3];m=mask(c)
        if k=='ph':psi[m]*=np.exp(1j*np.pi*o[3]/4);continue
        i=IDX[m&(bit(t)==0)];j=i|(1<<pos[t]);a,b=psi[i],psi[j]
        if k=='mcx':psi[i],psi[j]=b,a
        elif k=='h':psi[i],psi[j]=(a+b)/2**.5,(a-b)/2**.5
        elif k=='ry':co,si=np.cos(o[3]/2),np.sin(o[3]/2);psi[i],psi[j]=co*a-si*b,si*a+co*b
    return psi
def inverse(ops):
    out=[]
    for o in ops[::-1]:
        o=list(o)
        if o[0]in('ry','ph'):o[3]=-o[3]
        out.append(tuple(o))
    return out
