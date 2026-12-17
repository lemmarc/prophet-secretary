# Improved Bounds for the Prophet Secretary Problem

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25260926.svg)](https://doi.org/10.5281/zenodo.25260926)

**Lemmarc · Repository version 1.0.0**

[Read the preprint](manuscript/manuscript.pdf) · [LaTeX](manuscript/manuscript.tex) · [Bibliography](manuscript/references.bib) · [Verification files](verification/)

[Reproduction](REPRODUCE.md) · [Verification](VERIFICATION.md) · [Prior work](PRIOR-ART.md) · [Contributions](AI-DISCLOSURE.md) · [Citation](CITATION.cff) · [Licensing](LICENSING.md) · [Checksums](PUBLIC-MANIFEST.sha256)

External human peer review has not yet occurred.

## Research Update — December 17, 2026

Navneel Singhal's recent work ([arXiv:2612.26657](https://arxiv.org/abs/2612.26657)) presents an exact characterization of the optimal competitive ratio for the Prophet Secretary problem.

In light of this development, Lemmarc has suspended its pursuit of the unrestricted exact constant. Version 1.0.0 remains available as a historical research publication.

## Research scope

How much of the expected maximum can a chooser guarantee by accepting at most one offer? The chooser knows the laws of a finite, nonempty list of independent nonnegative integrable rewards. Labels and values are observed in a uniformly random order independent of those rewards.

Write $V$ for the optimal expected online payoff and $P$ for the expected maximum. Over all such instances with $P>0$, let $\alpha^\star=\inf V/P$. In version 1.0.0, we proved

$$
0.7221 \le \alpha^\star < 0.7226354.
$$

The payoff guarantee also covers zero benchmarks. A single finite law gives the strict upper bound.

## Evidence and limitations

The [preprint](manuscript/manuscript.pdf), [theorem supplement](THEOREM.md) and detailed proofs below form the complete argument. The [dependency guide](DEPENDENCIES.md) connects the arguments to the programs.

| Paper | Supplement | Purpose |
|---|---|---|
| Sections 2 and 3.1 | [Row bounds](proofs/rows.md) | Bound the calibration path at all knots |
| Section 3.3 | [Increment comparison](proofs/increments.md) | Control each score increment and the signed adjustment |
| Section 4 | [Rectangle bounds](proofs/rectangles.md) and [remainder](proofs/remainder.md) | Certify the local prices and aggregate the common deficit |
| Section 5 | [Finite witness](proofs/upper.md) and [law](certificates/law.json) | Bound optimal online reward and expected maximum in opposite directions |

See the [limitations](LIMITATIONS.md) for the model and the scope of the computational checks.

### Reproduction

Follow [REPRODUCE.md](REPRODUCE.md) to verify [SHA-256 digests](PUBLIC-MANIFEST.sha256), run short checks, regenerate the full lower certificate and rebuild the paper from [LaTeX](manuscript/manuscript.tex) and [BibTeX](manuscript/references.bib). The three prerequisite tables, eleven matrix hashes and ten successor hashes matched in the standalone reproduction on the reference system. The short checks alone do not certify the lower bound. Section 6 describes prior reproduction and AI-assisted review. There has been no human peer review or end-to-end formal verification.

## Citation and reuse

Lemmarc. *Improved Bounds for the Prophet Secretary Problem*. Preprint, Version 1.0.0 — December 15, 2026. Cite the [software version](CITATION.cff) separately when using the verification code.

The [Apache License 2.0](LICENSES/Apache-2.0.txt) covers original software. [CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers eligible original manuscript content, proofs and research documentation. Both permit commercial reuse under their terms. Read the [scope and attribution instructions](LICENSING.md), [machine evidence exclusions](notices/MACHINE-EVIDENCE.md) and [font notices](notices/README.md).

We welcome proof corrections, independent replays and formal checks. For computational discrepancies, identify the command, platform, compiler, Python version and first mismatched result. Omit personal information and local paths.
