"""Load qasm/*.qasm with Qiskit, compile with the preset pass manager (level 3) to CX,RX,RY,RZ, and sort the rotations by angle:
Clifford (multiple of pi/2), T (odd multiple of pi/4), other.   python counts.py [name ...]"""
import sys,os,glob
from math import pi
from collections import Counter
from qiskit import qasm2
from qiskit.transpiler import generate_preset_pass_manager
H=os.path.dirname(os.path.abspath(__file__));names=sys.argv[1:] or sorted(os.path.basename(f)[:-5] for f in glob.glob(H+'/qasm/*.qasm'))
pm=generate_preset_pass_manager(optimization_level=3,basis_gates=['cx','rx','ry','rz'],seed_transpiler=1)
def kind(a):
    q=a/(pi/4)
    return 'other' if abs(q-round(q))>1e-6 else 'T' if round(q)%2 else 'Clifford'
print('%-20s %6s %6s %6s %9s %6s %6s %6s'%('circuit','qubits','CX','depth','rotations','Cliff.','T','other'))
for n in names:
    c=pm.run(qasm2.load(f'{H}/qasm/{n}.qasm',custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS));k=Counter(kind(float(i.operation.params[0])) for i in c.data if i.operation.name in('rx','ry','rz'))
    print('%-20s %6d %6d %6d %9d %6d %6d %6d'%(n,c.num_qubits,c.count_ops().get('cx',0),c.depth(),sum(k.values()),k['Clifford'],k['T'],k['other']),flush=True)
