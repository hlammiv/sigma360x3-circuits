"""Fourier gate with the class flags left set, and the phase gate that uses them. lambda in units of g0^2/2; the common 72 is a global phase and is left out."""
from vcirc import *
from sim import inverse
from math import pi,sqrt
PHI=(1+sqrt(5))/2
def forward():
    v,f,fo=small();fin=finish(v,f,fo);return part1().ops+part2().ops+fin[:len(fin)-len(fo)],f,fo
def phase(f,tau):
    """phases relative to lambda=72 (global). Flags e8,e3,e6,e9,e1 on spare ancillas"""
    C=Circ();F=lambda k:f[k];e8,e3,e6,e9,e1,t,u=['x%d'%i for i in(14,15,16,17,18,19,20)]
    C.mcx(f"{F('oo')} cs",e8);C.mcx(f"{F('F33')} cs",e3)
    C.mcx(f"{F('P')} cs",e6);C.mcx(f"{F('Qf')} !cs",e6);C.mcx(f"{F('c0')} cu",e1)
    C.mcx(f"{F('P')} !K",e9);C.mcx('cs !cu',t);C.mcx(F('Qf'),u);C.mcx(F('F30'),u);C.mcx(f'{t} {u}',e9);C.mcx(F('F30'),u);C.mcx(F('Qf'),u)
    C.mcx(f"!au !{F('oo')}",u);C.mcx(f'{t} {u}',e9);C.mcx(f"!au !{F('oo')}",u);C.mcx('cs !cu',t)
    C.mcx('K !cs',t);C.mcx(F('F33'),u);C.mcx(f"{F('A')} !cu",u);C.mcx(f"{F('B')} cu",u);C.mcx(f'{t} {u}',e9);C.mcx(f"{F('B')} cu",u);C.mcx(f"{F('A')} !cu",u);C.mcx(F('F33'),u);C.mcx('K !cs',t)
    R=Circ();P=lambda q,l:R.ph(q,-tau*l*4/pi)
    P(e6,-12);P(e9,8);P(e1,-72)
    # 8 (cu=0): -9 phi ; 8' (cu=1): 9/phi.   3/3' chosen by cu xor as
    a,b=-9*PHI,9/PHI;R.mcx(f'{e8} cu',t);P(e8,a);P(t,b-a);R.mcx(f'{e8} cu',t)
    a,b=-24*PHI,24/PHI;R.mcx('as','cu');R.mcx(f'{e3} cu',t);P(e3,a);P(t,b-a);R.mcx(f'{e3} cu',t);R.mcx('as','cu')
    return C.ops+R.ops+inverse(C.ops)
