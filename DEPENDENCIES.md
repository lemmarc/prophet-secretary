# Proof dependencies

Both arguments start with the model in [THEOREM.md](THEOREM.md). They use ordinary real analysis, probability and finite-dimensional convex separation. No specialized external theorem is required.

* Lower bound. Calibration gives the single path. [Rows](proofs/rows.md) derives the unconditional ordinates using arc.hpp, rows.cpp and coupled.cpp with shape, first and second inputs and reference rows. The shape ordinates and shape.py enter [increments](proofs/increments.md), including the prefix test and signed pair adjustment. Together these give inequality (1). The second table starts the conditional sequence.
* [Rectangles](proofs/rectangles.md) uses the [direct remainder](proofs/remainder.md) for the change from lowered to nominal drift. The latter uses the crossing and moment estimates in the first part of the rectangle argument. These lemmas justify prices.cpp. For steps 01 through 11 use the corresponding input, then certify.py for the independent moment check, tariff conditions, price sums, ceiling and next profile. The first ten outputs are successive hypotheses for the same path. The last rules out a duration of at least one. Realization and monotone convergence complete the argument.
* Upper bound. [Finite example](proofs/upper.md) uses only law.json, ordinary.cpp and upper.py. The optimal recursion and independent maximum calculation yield a strict ratio comparison.

All data are in certificates and all programs in verification. The expected table records comparisons and output hashes. It cannot replace generation of the rectangular bounds. The driver reproduce.py checks agreement and fails on discrepancies.
