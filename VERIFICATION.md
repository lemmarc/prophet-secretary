# Verification and evidence

## Scope

Both bounds use computer-assisted proofs. The short checks alone do not certify the lower bound. No end-to-end proof-assistant verification is claimed.

External human peer review has not yet occurred.

## What the programs establish

| Claim | Evidence required | Acceptance condition |
|---|---|---|
| Lower bound | [Analytical reduction](THEOREM.md), [detailed estimates](proofs/), full row and price generation, ordered profile updates | All eleven comparisons pass. The zero-pulse bill falls short of availability by 503/8388608. |
| Strict upper bound | [Finite law](certificates/law.json), [optimal recursion](proofs/upper.md) and directed comparison | The online upper estimate is strictly less than 0.7226354 times the positive lower estimate of the expected maximum. |

The lower computation uses directed integer tests for proposals and exact rational checks. The matrix reader checks aggregation and profile updates. Local price bounds require the solver and its mathematical justification. The upper computation rounds the online value upward and the benchmark downward.

## Standalone reproduction

A clean replay on December 15, 2026 used arm64 macOS 27.2.1, Apple clang 21 and CPython 3.14.10 with assertions active and nonrecovering undefined-behavior sanitization. It regenerated all three starting tables, checked 329 shape blocks and 9,225 moment intervals, matched eleven price matrices and ten successor profiles, and passed the strict upper comparison. A separate calculation aggregated all 50,331,648 prices and checked profile updates using a rational convex hull. Nine deliberately faulty cases were rejected.

These results describe the standalone replay of the unchanged computational sources and inputs. The separate aggregation and fault tests are historical checks. The [reproduction guide](REPRODUCE.md) specifies the commands supplied here, expected results, reference timings and portability limits. See also the [dependency guide](DEPENDENCIES.md), [limitations](LIMITATIONS.md) and [contributions](AI-DISCLOSURE.md).
