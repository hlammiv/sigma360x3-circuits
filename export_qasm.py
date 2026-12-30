"""Write qasm/*.qasm (OpenQASM 2) from the gate definitions in src/.   python export_qasm.py [--theta T] [--tau T]
OpenQASM 2 has no free parameters, so the angle theta of the trace gate and tau of the phase gate are fixed here (default 1)."""
import sys,os,re,argparse
from math import pi
H=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,H+'/src')
p=argparse.ArgumentParser();p.add_argument('--theta',type=float,default=1.);p.add_argument('--tau',type=float,default=1.);A=p.parse_args()
LAB=dict(au='a[0]',**{'as':'a[1]'},bu='b[0]',bs='b[1]',cu='c[0]',cs='c[1]',Bu='bt[0]',Bs='bt[1]',Cu='ct[0]',Cs='ct[1]',j0='j[0]',j1='j[1]',K='k[0]')
LREG=[('a',2),('b',2),('c',2),('bt',2),('ct',2),('j',2),('k',1)]
def write(name,head,regs,body):
    # register names must not be gate names of qelib1.inc
    R=dict(x='anc',h='gb',z='out');ren=lambda t:re.sub(r'\b([xhz])\[(?=\d)',lambda m:R[m[1]]+'[',t);head=ren(head);body=[ren(b) for b in body];regs=[(R.get(n,n),k) for n,k in regs]
    with open(f'{H}/qasm/{name}.qasm','w') as f:
        f.write(''.join('// '+l+'\n' for l in head.strip().split('\n'))+'OPENQASM 2.0;\ninclude "qelib1.inc";\n'+EXTRA*('rc3xdg ' in '\n'.join(body))+''.join(f'qreg {n}[{k}];\n' for n,k in regs)+'\n'.join(body)+'\n')
    n=lambda g:sum(l.split(' ')[0].split('(')[0]==g for l in body)
    print('%-20s qubits %3d  ccx %4d  rccx %3d  rc3x %2d  cx %4d  ch %2d  cu1 %2d  ry/rz/u1 %d'%(name,sum(k for _,k in regs),n('ccx'),n('rccx'),n('rc3x')+n('rc3xdg'),n('cx'),n('ch'),n('cu1'),n('ry')+n('rz')+n('u1')))
EXTRA='''gate rc3xdg a,b,c,d { u2(0,pi) d; u1(pi/4) d; cx c,d; u1(-pi/4) d; u2(0,pi) d; u1(pi/4) d; cx b,d; u1(-pi/4) d; cx a,d; u1(pi/4) d; cx b,d; u1(-pi/4) d; cx a,d; u2(0,pi) d; u1(pi/4) d; cx c,d; u1(-pi/4) d; u2(0,pi) d; }
'''
class Emit:
    """gate list with any number of controls -> x,cx,ccx,h,ch,ry,u1,cu1; ANDs of controls go to clean work qubits w and are undone"""
    def __init__(s,name,work):s.n=name;s.w=work;s.b=[];s.mx=0
    def g(s,k,*q):s.b.append(f"{k} {','.join(q)};")
    def chain(s,c,keep,fin):
        st=[];c=list(c);i=0
        while len(c)>keep:st.append((c[0],c[1],s.w[i]));s.g('ccx',*st[-1]);c=c[2:]+[s.w[i]];i+=1
        s.mx=max(s.mx,i);fin(c);[s.g('ccx',*x) for x in st[::-1]]
    def ops(s,L):
        for o in L:
            k,c,t=o[:3];T=t and s.n(t)
            if k=='ry':s.g(f'ry({float(o[3])!r})',T);continue
            if k=='ph' and o[3]%8==0:continue
            q=[s.n(x.lstrip('!')) for x in c];ng=[s.n(x[1:]) for x in c if x[0]=='!'];[s.g('x',x) for x in ng]
            if k=='mcx':s.chain(q,2,lambda c:s.g({0:'x',1:'cx',2:'ccx'}[len(c)],*c,T))
            elif k=='h':s.chain(q,1,lambda c:s.g('ch' if c else 'h',*c,T))
            else:
                a=float(o[3]*pi/4);nm={0:'0',1:'pi/4',2:'pi/2',4:'pi',6:'-pi/2',7:'-pi/4'}.get(o[3]%8,repr(a))
                if len(q)==1:s.g(f'u1({nm})',*q)
                elif o[3]%4==0:                                  # controlled Z = H (controlled X) H
                    x=q[-1];s.g('h',x);s.chain(q[:-1],2,lambda c:s.g({1:'cx',2:'ccx'}[len(c)],*c,x));s.g('h',x)
                else:s.chain(q,2,lambda c:s.g(f'cu1({nm})',*c))
            [s.g('x',x) for x in ng]
def bitgates(g,nm):
    out=[]
    for a in g:
        dg='dg' in a;w=[x for x in a[1:] if x!='dg']
        if a[0]=='RZ':out.append(f'rz({float(w[1]*A.theta)!r}) {nm(w[0])};');continue
        k={'X':'x','CX':'cx','CCX':'ccx','RCC':'rccx','RC3':'rc3xdg' if dg else 'rc3x'}[a[0]];out.append(f"{k} {','.join(map(nm,w))};")
    return out
os.makedirs(H+'/qasm',exist_ok=True)
from circuits import inverse,mult
from mult69 import build as m69,cancel
import trace_circuit as tc
ENT='F4 element x0+x1*alpha -> |x0 x1>. Matrix register g[18]: entry (r,s), r,s=0..2, on qubits g[2*(3r+s)] (x0) and g[2*(3r+s)+1] (x1).'
write('inverse','Inverse gate |g>|0> -> |g^-1>|0>, in place.\n'+ENT+'\nf[1]: clean ancilla.',[('g',18),('f',1)],bitgates(inverse().g,lambda q:f'g[{q}]' if q<18 else 'f[0]'))
R3=lambda q:'%s[%d]'%('ghz'[q//18],q%18)
mc=m69('mult69_schedule2.txt');mc.g=cancel(mc.g)
write('multiplication','Multiplication |g>|h>|z> -> |g>|h>|z+gh>, 23 products (Laderman), 69 Toffoli. No ancilla.\n'+ENT+' Same for h on gb[18] and z on out[18].',[('g',18),('h',18),('z',18)],bitgates(mc.g,R3))
write('multiplication_81','Multiplication |g>|h>|z> -> |g>|h>|z+gh>, direct, 27 products, 81 Toffoli, lower depth.\n'+ENT+' Same for h on gb[18] and z on out[18].',[('g',18),('h',18),('z',18)],bitgates(mult().g,R3))
write('trace',f'Trace gate |g> -> exp(i theta Re chi_2(g))|g>, theta = {A.theta}. Nine rotations; their angles are proportional to theta.\n'+ENT+'\nx[14]: clean ancillas. rccx, rc3x: relative-phase Toffolis.',[('g',18),('x',14)],bitgates(tc.full(tc.coeffs()[0]),lambda q:f'g[{q}]' if q<18 else f'x[{q-18}]'))
import conv,electric,vcirc,circ1
LT='''Labels: g = xB^bt xC^ct w^k  x^b y^c z^a f^j (matrices x,y,z,f,w in README; xB=x, xC=y). k=0 has bt=ct=0.
Trits a,b,c,bt,ct: 0=|00>, 1=|10>, 2=|11> (qubit 0 first). j = j[0]+2*j[1].'''
cg,out=conv.circuit();inv={v:k for k,v in out.items()}
wire=lambda q:f'g[{2*(3*int(q[1])+int(q[2]))+int(q[3])}]' if q[0]=='m' else f'w[{q[1]}]'
cops=[('mcx',tuple(c),t) for c,t in cg];E=Emit(wire,[]);E.ops(cops);final='\n'.join(f'  {LAB[k]:6s} is on {wire(out[k])}' for k in LAB)
write('conversion','Conversion of the matrix register to the label register, in place.\n'+ENT+f'\nw[2]: clean work qubits.\n{LT}\nAt the end:\n{final}\nand the other seven qubits are |0>.',[('g',18),('w',2)],E.b)
NW=4
def four(ops,name,head):
    n=max([int(q.lstrip('!')[1:]) for o in ops for q in (*o[1],*( [o[2]] if o[2] else [])) if q.lstrip('!')[0]=='x' and q.lstrip('!')[1:].isdigit()]+[-1])+1
    E=Emit(lambda q:LAB.get(q) or f'x[{q[1:]}]',[f'w[{i}]' for i in range(9)]);E.ops(ops);write(name,head,LREG+[('x',n),('w',E.mx)],E.b)
v,f,fo=vcirc.small();full=circ1.part1().ops+circ1.part2().ops+vcirc.finish(v,f,fo)
four(full,'fourier','Fourier gate on the label register.\n'+LT+'\nOutput: every basis state lies in one irrep rho; within an irrep the basis is a fixed unitary rotation of |rho,i,j>.\nanc, w: clean ancillas.')
fw,f,_=electric.forward();ph=electric.phase(f,A.tau);four(fw+ph+electric.inverse(fw),'electric_label',f'exp(-i tau (H_E-72)) on the label register, tau = {A.tau}, H_E|rho,i,j> = lambda_rho|rho,i,j> in units of g0^2/2.\nFourier gate, phase gate with the class flags still set, inverse Fourier gate.\n'+LT+'\nanc, w: clean ancillas. The global phase exp(-72 i tau) is left out.')
# whole electric step on the matrix register: the seven qubits cleared by the conversion serve as ancillas
free=[wire(q) for q in sorted({f'm{r}{c}{b}' for r in range(3) for c in range(3) for b in(0,1)}|{'w0','w1'}) if q not in inv]
nx=21;pool=free+[f'x[{i}]' for i in range(nx+NW-len(free))];nm={k:wire(q) for k,q in out.items()}
E=Emit(lambda q:wire(q) if q[0]=='m' or q in('w0','w1') else nm.get(q) or pool[int(q[1:])],pool[nx:])
E.ops(cops);E.ops(fw+ph+electric.inverse(fw));E.ops(cops[::-1])
write('electric_step',f'Whole electric step on the matrix register: |g> -> sum_h <h|exp(-i tau (H_E-72))|g>|h>, tau = {A.tau}, H_E in units of g0^2/2.\nconversion, Fourier, phase, inverse Fourier, inverse conversion.\n'+ENT+'\nw, anc: clean ancillas. The global phase exp(-72 i tau) is left out.',[('g',18),('w',2),('x',nx+NW-len(free))],E.b)
