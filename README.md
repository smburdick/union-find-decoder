# Union Find Decoder

While running a quantum computer with syndrome measurements, a decoder
runs simultaneously to interpret measurements into a "best guess" of
which qubits suffered an error, indicating which ones need to be fixed.

## Repitition code

The simplest error correction code, represented as:

$$ \ket{0_L} = \ket{000}, \ket{1_L} = \ket{111} $$

for distance 3. In general this code can detect $ \left \lfloor \frac{d-1}{2} \right\rfloor$ $X$ errors.

Each qubit is assigned to an edge of a decoding
graph, in this case, the graph is a simple "linked list." Vertices represent the
syndrome measurements. In this case, the syndromes are $Z_2Z_2$ and $Z_2Z_3$.
A single qubit error will commute with one or both in the case that it
affects qubit 2.

## The algorithm

* For testing, compute a set of errors. Each of them flips the neighboring
stabilizers on the detector graph.
* Try to guess at a correction. Choose the shortest number of edges that
can explain the error. Then flip those.
