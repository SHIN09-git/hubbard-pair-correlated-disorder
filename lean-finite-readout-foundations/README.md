# Exact atomic readout lemma for the Hubbard weak-limit population model
Run lake env lean Readout.lean with official Lean 4.24.0. The proof checks
the algebraic change of variables from an arbitrary nonnegative rational
strength and time ratio, then lifts it to finite weighted rational mixtures.
It also proves A decreases and t A increases for every such positive mixture.
This is a strict sub-result of the readout-bounds analysis, not a derivation
of the population model, a general continuum representation, the sharp
Gauss/Radau/Lobatto quadrature bounds, or any finite-disorder lifetime claim.
