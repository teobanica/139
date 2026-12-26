# Cocyclic Hadamard matrices and nilpotent rings

These programs accompany the fourth draft. Use Python 3.8 or later. They require only the standard library. To reproduce all seven logs from inside the extracted folder, run

    python3 run.py

Each script can also run separately. The runner compares the full output of each computation with the corresponding text file and stops on a failed check or difference.

| Program | Expected output | Scope |
| --- | --- | --- |
| check.py | expected.txt | Sections 1–6 and 12, including the scalar obstruction |
| verify16.py | expected16.txt | All eight binary presentations in Section 9 |
| census.py | expected_census.txt | Binary tensors, lift choices and orbit decomposition |
| verify_counts.py | expected_counts.txt | Binary isometries, labelled laws and graph eigenarrays |
| linear.py | expected_linear.txt | All group laws on both sign matrices, Section 11 |
| verify81.py | expected81.txt | All 27 paired rings of order 81, directly on their elements |
| verify_odd.py | expected_odd.txt | Independent orbit enumeration for the four odd primes in Section 11 |

## The two matrices of size 16

The totals were first identified by Claude in an independent SAT enumeration. The program linear.py gives a separate check using binary linear algebra. It encodes the 256 entries of the group table using 1,024 bits, with the original addition table as origin. It imposes the identity and cocycle conditions as linear equations, without assuming the description by rings. Their solution spaces have dimensions 24 for Walsh and 12 for the column permutation.

As soon as a row or column has been determined, the program checks that it is a permutation whose successive squares have no fixed points until the identity is reached. Every group translation of order dividing 16 has this property. The surviving tables must be associative and are checked against the original cocycle equation on every triple. The exponent and number of involutions distinguish the abelian types. For the two nonabelian types known from Section 9 the involution counts are 11 and 3. The program checks the multiplicities in the following table and also records the dimensions of the successive powers of each ring.

| Group | Walsh | Column permutation |
| --- | ---: | ---: |
| C₂⁴ | 1 | 1 |
| C₄ × C₂² | 49 | 9 |
| C₄² | 18 | 6 |
| C₈ × C₂ | 36 | 0 |
| D₈ × C₂ | 0 | 4 |
| Q₈ × C₂ | 0 | 4 |
| Total | 104 | 24 |

## Minimal examples

The convention is that x labels the element 1+x of the unitization. Binary coordinates are ordered a, b, c, d with c and d dual to a and b respectively. The only possible additive carry is 2b = qd. The pairing is encoded by powers of i. For every binary model verify16.py computes the double Fourier sum for all four translations with the identity labeling, including both signs when they occur. In census.py the symbols J, T, C stand for the twist, the trilinear form and the lift matrix, denoted by T, τ, H in the article. Its 192 admissible data split into eight orbits with 24 members each. The two choices of D at E = q = 0 give the sign matrix in the Introduction.

For odd primes the dual basis is ordered c = b*, d = a*. The only possible carry is pb = qc. At p = 3 we have s = −1, and D, q, r range independently over the field. The program verify81.py checks all 27 × 81³ = 14,348,907 triples for the group and cocycle identities. It enumerates the additive isometries on generators and counts the ones preserving products.

For the full odd-prime census, verify_odd.py solves the twisted cyclic equations over the field for every invertible twist by row reduction. It compares the resulting tensors with disjoint change-of-basis orbits. For each orbit it enumerates all compatible extensions and lift blocks modulo changes of lifts and checks the action of the stabilizer, using integer arithmetic modulo p².

| Prime | Tensors | Tensor orbits | Paired classes |
| ---: | ---: | ---: | ---: |
| 2 | 6 | 2 | 8 |
| 3 | 72 | 3 | 27 |
| 5 | 840 | 5 | 75 |
| 7 | 3696 | 17 | 129 |
| 13 | 50232 | 23 | 397 |

## Powers and group laws

For the rings over the two-element field the program builds each successive power by taking the additive span of the products of the previous power with the whole ring. It checks strict decrease down to zero. Here are the expected cardinalities, with the zero ideal counted as one element.

| Ring | R | R² | R³ | R⁴ |
| --- | ---: | ---: | ---: | ---: |
| Ideal (t) in the truncated polynomial ring modulo t³ | 4 | 2 | 1 | 1 |
| Strictly upper triangular 3 by 3 matrices | 8 | 2 | 1 | 1 |
| Cyclic trilinear form | 64 | 8 | 1 | 1 |
| Alternating words | 64 | 16 | 4 | 1 |

The test for the Heisenberg group verifies all 64 products in the embedding from Section 6. The triangular basis elements at positions 12, 23 and 13 are sent to the first two coordinate vectors and the third dual vector. The program also checks the two product identities used in Section 5 to rule out a perfect invariant pairing on the triangular ring alone.

## Matrices and eigenarrays

The order 4 calculation first checks that 1+t generates the group of units with scalar part one. It then tests all 24 permutations and all sign choices after fixing the first column phase to 1, at both eigenvalues. The normalization theorem reduces all solutions to these choices. It also checks the residual identity on a matrix with zeros and a repeated column label.

The order 64 calculations use six bits for each vector. The trilinear construction uses the three low bits for the vector and the three high bits for the dual vector. The word construction uses increasing bit positions for a, b, ab, ba, aba and bab. Both enumerate the entire multiplication table and all triples to check associativity and the cocycle identity.

The scalar example uses integer coordinates for the two binary vectors and evaluates the coboundary directly for q = 4, 8 and 16. The resulting matrices are checked for orthogonality. The computations use Gaussian integers of small modulus within the exact range of Python's complex arithmetic. The reported fractions are exact.

| q | Order | Squared residual at i | Lower bound at phase 1 |
| ---: | ---: | ---: | ---: |
| 4 | 16 | 5/4 | 3/4 |
| 8 | 64 | 11/16 | 21/16 |
| 16 | 256 | 23/64 | 105/64 |

These computations check the examples. The general bounds and the correction theorem are proved in the paper.

## Archived release

Companion archive DOI: https://doi.org/10.5281/zenodo.25661679.
Authors: Teo Banica and Santiago Pineda Montoya.
