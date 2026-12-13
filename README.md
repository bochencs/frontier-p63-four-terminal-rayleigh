# Problem 63 — arbitrary-weight four-terminal exclusion

`Proof.md` gives a rational weighted sum of squares for the full forest
Rayleigh difference whenever the endpoints of the two distinct marked
edges form a vertex cover. The main case is four distinct endpoints.
There may be arbitrarily many other vertices, with all four activities
chosen independently at each vertex. Two fully positive stars suffice
for strictness in the disjoint case. This is a partial result: it neither
settles arbitrary spoke pairs on K(4,n) nor provides a positive covariance.

For example take K4 with both probes on opposite edges, adjoin 40 independent
vertices, and connect vertex i to the core with weights 1+i, 2+i², 3+i³,
5+i⁴ for i=0,...,39. This nonbipartite example has 44 vertices and 166
edges and does not require any within-column equality of weights.

Run `python3 verify_certificate.py` on Python 3.10+ without optimization.
It uses only integers and standard-library fractions. A direct connectivity
DP branches on absent/present edges, rejecting cycles and forgetting each
star center only after all its edges. With the probes absent or independently
set to unit weight it evaluates Z(1,0)Z(0,1)-Z(0,0)Z(1,1). A second
implementation sums the nonnegative terms of the proof. The equality checks
are finite regressions; the arbitrary-size argument is in the proof.
No official checker was run.
