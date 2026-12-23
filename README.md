# Generalized balancing numbers and fourth-power numerical centers

Computations accompanying the paper by Ákos Pintér. The two theorems can be checked separately. Keep the files together and run all commands from this directory. Use a working copy because `logarithms.py` and `runge.py` regenerate `log_matrix.txt` and `bounds.txt`, respectively.

## Quick check

To reproduce the last step of the fourth-power proof, run the following command using standard Python 3.

    python3 short.py

The last candidate survives modulo 59 and fails modulo 61. The final message is `All finite checks passed.` This command checks Section 8 only.

| Part of the proof | Programs | Expected result |
| --- | --- | --- |
| Theorem 1, Sections 4–6 | `algebra.py`, `rank.gp`, `local_test.gp`, `constants.py` | Rank five and the required inequalities |
| Theorem 1, Section 7 | `logarithms.py`, `check_logs_alt.py`, `check_gram.gp` | All 16 rounded entries agree at scale 10^10600 and the Gram bounds hold |
| Theorem 1, Section 8 | `short.py` | No candidates remain after the test modulo 61 |
| Theorem 2, Section 2 | `cubic.gp`, `descent.py` | The cubic and the two recurrence checks pass |
| Theorem 2, Section 3 | `runge.py`, `check_runge.py`, `sieve.cpp` | All 55 certificates pass and every interval has zero survivors |

## Environment

The computations were tested on Linux with Python 3.12.16, python-flint 0.9.0, PARI 2.15.4 and GCC 14.2.0. Use Python without optimization flags so that assertions remain active. The two integration programs require the multiprocessing start method `fork`. Set `WORKERS` to the desired number of worker processes, for example `export WORKERS=4`. The C++ program uses OpenMP when compiled with the flag below. Its serial version also works.

    python3 -m pip install python-flint==0.9.0

PARI/GP can be used directly, as shown below. The recorded GP runs used PARI through the cypari 2.5.7 interface with the included `run.py` wrapper. For example, the corresponding alternative to running `rank.gp` under GP is the command `python3 run.py rank.gp`. The two Python packages cypari and cypari2 have different interfaces.

## Theorem 1. Fourth powers (Sections 4–8)

Run these checks in order.

    python3 constants.py
    python3 algebra.py
    gp -q -s 180000000 rank.gp
    python3 logarithms.py
    python3 short.py

The first two programs verify polynomial identities and numerical inequalities, the cycle types of the sextic, the torsion computations and the four independent descent images. The program `rank.gp` checks the global and local dimensions, then uses `bnfcertify` with flag 1 for the ideal class group bound. Its final line must report that all rank checks passed. The dimension bound before the kernel is four, and the rank is five.

The integration program generates `log_matrix.txt`. Each of its eight rows contains the two signed integers to append to the corresponding row of the identity matrix of size eight. The program checks enclosures for the periods, certifies the rounding and compares Gram determinants by exact integer arithmetic. The supplementary log `full_log.txt` records elapsed times and a few small decimal approximations for orientation. The proof uses the certified enclosures and the full integers. The optional switch `--test` is only a low-precision diagnostic.

The continued fraction program works entirely with integers. It checks all 11,605 convergent indices and 87 coefficient pairs per index. It verifies the unique survivor through the prime 59, the explicit congruence modulo 61 and the final empty set.

For independent computations run the following commands.

    gp -q -s 180000000 local_test.gp
    python3 check_logs_alt.py
    gp -q -s 256000000 check_gram.gp

The first checks the local square conditions by residue fields and lifting. The second uses Taylor expansions on complex paths to check every integer in `log_matrix.txt`. The last uses a separate lattice reduction and a second Gram determinant calculation. These checks can start from the supplied matrix. They do not replace the class group check.

## Theorem 2. Unequal exponents (Sections 2–3)

    gp -q -s 128000000 cubic.gp
    python3 descent.py
    python3 runge.py
    python3 check_runge.py --bounds
    g++ -O3 -march=native -std=c++17 -fopenmp sieve.cpp -o sieve
    OMP_NUM_THREADS=6 ./sieve bounds.txt

The first command checks the cubic field and solves the Thue equations for (2,1) in certified mode. The second verifies the reduced representatives, the recurrences and the exact valuations for (3,1) and (5,3).

The Runge verifier reads `certificates.json`, checks all conditions at infinity for every row and regenerates `bounds.txt`. It also checks that the table contains all eligible pairs with k at most 47. The independent program `check_runge.py` uses only Python integers and rational numbers. It reconstructs the root series by differentiation and tests translated coefficients by interpolation. The C++ sieve covers precisely the remaining intervals. A successful run returns exit code 0 and prints `survivors=0` for every row. The threshold is part of each proof and is computed without imposing any hypothesis on the size of a solution.

Each JSON row contains, in order, k, ell, e, r, s, t, b, a flag, the rational distance delta as a string, a common positive denominator, and the list of numerators for W in ascending order. The threshold is 2^t, and b is the degree of W. Flag 1 means that the constant fractional part is nonzero. Flag -1 specifies a strict sign test. A positive flag above 1 specifies the obstruction prime. All the polynomials needed for verification are reconstructed from these data.

The file `bounds.txt` consists of triples k, ell, t. In the sieve, a floating point score orders primes only. Every residue test, interval endpoint and Chinese remainder combination uses integer arithmetic. The finite interval starts at 2. The case x=1 is excluded directly by the original equation.

## Recorded runs

The text files ending in .log and `full_log.txt` are outputs of the indicated calculations. The primary checks take their numerical input from `certificates.json` and the constants in the source files. The archived `bounds.txt` and `log_matrix.txt` allow the corresponding secondary checks to be run separately.
