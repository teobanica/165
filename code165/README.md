# Arithmetic easiness VIII: character laws at prescribed primes

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the expected summary and Section 12 of `165.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `moments5.py` | `moments5.txt` |
| `walk.py` | `walk.txt` |
| `blocks.py` | `blocks.txt` |
| `precision.py` | `precision.txt` |
| `prefix.py` | `prefix.txt` |
| `turns.py` | `turns.txt` |
| `choice.py` | `choice.txt` |
| `reflections.py` | `reflections.txt` |
| `ranks.py` | `ranks.txt` |

The program `ranks.py` checks Theorem 5.6 and Corollary 5.7 using integer arithmetic and exact fractions. It builds the allowed leading digits by solving the moment equations for the remaining digits. It checks the first ranks and limiting proportions at p = 5, 7, 11, and counts the exceptional ranks for the first 2p eligible leading positions. At p = 5 a separate computation from Stirling numbers of the second kind finds all exceptions below 3125 directly.

The program `reflections.py` provides an additional check. Multiply three reflections over the integers adjoined with the square root of 2.

The program `choice.py` checks the constants in the rank-three construction with rational inequalities, the first available prime, cyclic-power congruences via Stirling numbers, and the return calculation for the small primes. The selection of arbitrarily long relations uses the proof. The code does not generate the infinite presentation.

## Optional CUDA replay

The original enumeration used the NVIDIA GeForce RTX 3050 6GB Laptop GPU and CUDA runtime 12.9. From a CUDA compiler environment run

```sh
nvcc -arch=sm_86 -O2 -o turns turns.cu
./turns
```

On Windows use an x64 Visual Studio developer prompt with the CUDA toolkit, the output name turns.exe and run turns.exe. The file `turns_cuda.json` has the device and runtime metadata and the output rows. Each row lists length, cyclically reduced words, balanced words and balanced words with trivial stabilizer, after normalizing the first two letters. Compare the rows across machines. The driver and runtime metadata may differ. The standard-library program `turns.py` independently enumerates direct letter strings and tests all letter permutations against cyclic shifts and reversals. The optional CUDA source instead encodes successive differences. This check concerns only the stated small lengths and does not establish the asymptotic estimates.
