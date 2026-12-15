# Reproduction

Version 1.0.0 — December 15, 2026

Unpack the release ZIP and work from the directory containing PUBLIC-MANIFEST.sha256. Run the computational commands at that root. Inspect sources before running. Use a POSIX environment with writable executable temporary storage, CPython 3.14.10 with assertions enabled, and clang++ supporting C++20, signed 128-bit integers, threads and nonrecovering undefined-behavior sanitization. Reference platform is arm64 macOS with Apple clang 21. No packages, random inputs or network access are needed. Compiler differences in floating proposals may change output hashes. Resolve any mismatch before relying on the result.

## Short checks

~~~sh
set -e
shasum -a 256 -c PUBLIC-MANIFEST.sha256
python3 -I -B verification/upper.py
python3 -I -B verification/reproduce.py check
~~~

Expect all files OK, PASS strict upper bound 0.7226354, 329 shape blocks, 9225 moment intervals, PASS coalesced charge and Build and shape only. The latter builds both row programs and both pricing configurations and checks the supplied shape ordinates as inputs. It skips their derivation and all price computations.

## Full lower computation

~~~sh
python3 -I -B -u verification/reproduce.py full
~~~

Allow roughly an hour on a modern multicore computer as a planning estimate, six workers, 2 GB free scratch and several GB of memory. This command also performs the build and shape checks. It uses four workers for the rows and stages 1 through 6, then six workers for stages 7 through 11. Keep these counts for byte comparisons because traversal hints and the printed header depend on them. The three row computations check 159 interior knots each. The first field 7137000 in both shape.in and first.in is a fixed format marker. The command-line values 7137 and 7204 in units of 0.0001 determine their respective coefficients. The second.in header specifies 7205000 in units of 0.0000001. Compare the first four fields for shape and all five for the other two tables. Then regenerate each entire price matrix in order and compare its SHA-256 to expected.txt. The reader checks the common moment bound, tariff and nominal weight prefixes, column-zero completion, coverage counts, every column sum and the reported upper and lower. The actual prefix on raised cells, harmonic exclusions and local rectangle bounds require the solver and its mathematical analysis. Compare every new row digest. The last step must say STRICT and the driver must finish with PASS 11 comparisons, terminal excess -503/8388608. Failure, interruption or a hash mismatch leaves verification open. The expected digests cover complete generated files, including their headers. Temporary outputs are discarded on normal exit. A reader who wants the matrices for separate inspection can copy them from the temporary directory before cleanup. No saved matrix is required as input.

## What was checked

A separate clean run of these computational files on arm64 macOS 27.2.1, Apple clang 21 and CPython 3.14.10 took about 33 minutes for the full lower computation and about 7 seconds for the upper comparison. Assertions and nonrecovering undefined-behavior sanitization were active. In addition to the checks above, a separate calculation summed 50,331,648 entries and compared the successive heights with a rational convex hull calculation. Nine deliberate failures were rejected in scratch copies. They covered disabled assertions in three Python entry points and the upper C++ worker, a negative rate, a changed digest, reordered shape data, a bad terminal marker and an altered price. These additional cross-checks describe the verification history. They are not extra stages of the supplied driver.

## Rebuilding the paper

The paper build is independent of the computational checks. Use Tectonic 0.17.0 with bundle 33 and BibTeX support. Work in a fresh copy so the packaged PDF remains available for comparison. From the repository root run

~~~sh
set -e
cd manuscript
mkdir -p ../build
SOURCE_DATE_EPOCH=1797310800 tectonic --untrusted --keep-logs -o ../build manuscript.tex
~~~

Tectonic can fetch standard TeX resources on first use. Add -C to use only previously cached resources. No shell escape is needed. The epoch fixes the PDF date. Check the log for unresolved references, missing glyphs and box warnings. The supplied build has ten pages, one table and ten bibliography entries. Different TeX installations can change pagination or PDF bytes. The package manifest covers the distributed files, including the PDF, and excludes the manifest itself.
