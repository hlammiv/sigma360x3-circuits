# Circuits for Σ(360×3)

Gates for the finite-field matrix encoding of the largest crystal-like subgroup of SU(3) (1080 elements): OpenQASM 2 files, the
Python that generates them, and a check of each file on all group elements.

## Files

| file | gate | qubits | Toffoli | arbitrary-angle rotations |
|---|---|---|---|---|
| `qasm/inverse.qasm` | \|g> → \|g⁻¹>, in place | 19 | 86 | 0 |
| `qasm/multiplication.qasm` | \|g>\|h>\|z> → \|g>\|h>\|z+gh>, 23 products | 54 | 69 | 0 |
| `qasm/multiplication_81.qasm` | the same with 27 products and lower depth | 54 | 81 | 0 |
| `qasm/trace.qasm` | exp(iθ Re χ₂(g)) | 32 | 64 + 8 relative-phase | 9 |
| `qasm/conversion.qasm` | matrix register → label register, in place | 20 | 157 | 0 |
| `qasm/fourier.qasm` | Fourier gate on the label register | 34 | 304 | 30 |
| `qasm/electric_label.qasm` | Fourier, phase, inverse Fourier on the label register | 36 | 584 | 67 |
| `qasm/electric_step.qasm` | the same on the matrix register, with both conversions | 38 | 898 | 67 |

Each file starts with comments that give the qubit layout. OpenQASM 2 has no free parameters, so θ = 1 and τ = 1 are written into the
files. For other values run `python export_qasm.py --theta T --tau T`.

## Encoding

An element of F₄ is x0 + x1 α, with α² = α + 1, stored as |x0 x1>. The matrix entry (r,s) is on qubits `g[2(3r+s)]` (x0) and
`g[2(3r+s)+1]` (x1).

The label register of the Fourier gate is defined by

    g = x^bt y^ct w^k · x^b y^c z^a f^j

where a, b, c, bt, ct are trits, j = 0..3, k = 0 or 1, and bt = ct = 0 if k = 0. The matrices are

    x = diag(1, α, α²)    z = α·1
    y = [0 1 0]    f = [1 1  1 ]    w = [1 1  1 ]
        [0 0 1]        [1 α  α²]        [0 α  α²]
        [1 0 0]        [1 α² α ]        [0 α² α ]

A trit is stored as 0 = |00>, 1 = |10>, 2 = |11>.

The Fourier gate gives |ρ,i,j> up to a fixed unitary within each irrep. This unitary commutes with the electric term and thus cancels
in time evolution.

## Use

    pip install -r requirements.txt
    python src/build_group.py      # writes data/group.npz (group table, characters)
    python verify.py               # checks every QASM file, about a minute
    python counts.py               # compiles with Qiskit to CX, RX, RY, RZ
    python export_qasm.py          # writes the QASM files again

`verify.py` reads only the QASM files and the group table, and none of the circuit definitions in `src/`. In Qiskit, load a file with
`qiskit.qasm2.load(file, custom_instructions=qiskit.qasm2.LEGACY_CUSTOM_INSTRUCTIONS)`.

`counts.py` sorts the rotations into Clifford, T and other angles. The compiler merges neighbouring gates, which can turn a product of
Clifford and T gates into other angles. The last column is thus an upper bound on the arbitrary-angle rotations.
