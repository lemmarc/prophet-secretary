# Limitations

The two bounds leave the exact constant open. The lower guarantee covers finite lists of independent, nonnegative integrable rewards with known laws and an independent uniform arrival order. The chooser observes labels and rewards and may accept at most one offer. The ratio uses positive expected maxima. A zero benchmark is covered by the payoff inequality.

The proof constructs calibrated windows for finite supports. Approximation transfers the payoff guarantee to general integrable laws. It gives no complexity bound for computing optimal policies on arbitrary inputs. The upper bound uses a single finite instance and the optimal policy for that instance.

The lower certificate requires the mathematical estimates in [proofs/](proofs/) and full regeneration using the [reproduction guide](REPRODUCE.md). Matching stored digests alone cannot establish the estimates. Compiler-dependent proposals may affect byte comparisons. The [verification record](VERIFICATION.md) gives the tested environment and scope.

The proof is computer-assisted. External human peer review has not yet occurred. There is no end-to-end formal verification.
