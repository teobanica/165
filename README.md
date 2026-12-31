# Arithmetic easiness VIII: character laws at prescribed primes

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 44 pages)](165.pdf) | [LaTeX source](165.tex) | [Code and reference files](code165/)

## Selecting a single prime at rank 3

Choose any prime $p\ge907$. We construct an easy quantum group of rank $3$ with infinite diagonal group whose main character has a bounded law on $\mathbf Z_p$. At every other prime there is no compact realization of finite order.

We construct easy quantum groups with bounded character laws at prescribed primes. Permutation averages of return counts relate finite-order realizations to short words of prime-power order in the diagonal group.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code165
python3 -B check.py
```

The [runner](code165/check.py) compares the output of 9 programs with their reference files, ignoring whitespace. See the [expected output](code165/checks.txt), the [program notes](code165/README.md) and [Section 12](165.pdf#page=42) for the scope of the calculations. The optional CUDA calculation is documented separately in the code directory.
