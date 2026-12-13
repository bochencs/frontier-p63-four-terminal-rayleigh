# Research log — 2026-12-13

Read the supplied P63 record and #533 and #377. First screened dense
positive-weight graphs on 10 through 14 vertices with a C++ subset recursion
for weighted trees and forests. For each size used respectively 30000,
9000, 2800, 750 and 200 floating-point evaluations with random restarts
every 100 steps, uniform log weights on [-7,7] and annealed one-edge
proposals. An initial apparent violation came from mishandling parallel
probes after contracting a background forest. Such a forest permits either
probe singly but not both. After correction no signal below -1e-10 in
the log cross-product ratio survived. No floating result is used in proof.

Switched to exact four-terminal algebra. The triple-minus-pairing remainder
annihilates all positive rank states but contributes to the scalar sum.
Keeping this term gives 2P/D³. Splitting each star into row, column and
residual shares converts the two-index penalty to a simplex corner test
and the one-index penalty to completed squares. Compared with a direct
integer DP, including every binary support with two stars and dense
nonuniform cases. See proof_verification_output.txt.
