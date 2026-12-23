# The exact sparse-half profile of the M₂₂ graph and its balanced blow-ups

[Read the five-page proof](M22-sparse-halves.pdf) · [Python verifier](verify_m22.py) · [C++ count](count_m22.cpp)

The M₂₂ graph has 77 vertices. **Every set of 38 vertices spans at least 100 edges, and exactly 2,793,560 labeled sets attain equality.** If each vertex can contribute a weight between 0 and 1, a total weight of 38½ has minimum edge cost 105, counting each edge once with the product of its endpoint weights.

The exact normalized value is therefore

$$
\frac{105}{77^2}=\frac{15}{847}\approx 0.01770956316.
$$

This gives an exact value for the M₂₂ entry in the [computational census for Erdős problem 128](https://github.com/cormundus/erdos-128-census). The general conjecture for all triangle-free graphs remains open. No claim of publication priority is made.

## Why the half costs 105

A transfer between two fractional coordinates has a concave or linear cost. Moving to an endpoint repeatedly leaves 38 whole vertices and one half vertex without increasing cost. Split the graph into two 38-sets and a leftover vertex. The two sides have equal cost after each receives half the leftover vertex, by regularity. If both sides span at least 101 edges, the common cost is at least (101 + 101 + 8) / 2 = 105. Otherwise a side spans 100 edges. The enumeration shows that every outside vertex has at least ten neighbors in that side. Adding the half vertex costs at least five more, and a witness attains equality.

## Main results

| Quantity | Exact value |
| --- | ---: |
| Minimum edges at size 38 | 100 |
| Minimum weighted cost at total weight 38½ | 105 |
| Minimum edges at size 39 | 108 |
| Largest cut with sides of size 38 and 39 | 408 |
| Largest unrestricted cut | 420 |
| Labeled 38-sets with exactly 100 edges | 2,793,560 |
| Labeled 38-sets with exactly 101 edges | 1,386,000 |

The note gives the entire integer and fractional profile. It classifies the minimizing sets at sizes 30 through 38. In the equal blow-up with each vertex replaced by a class of t independent copies, the minimum for a set of floor(77t/2) vertices is 105t² for even t and 105t² − 5t for odd t.

## Reproduce the computations

The verifiers embed their inputs. They need no network access or third-party Python packages. The recorded runs used Python 3.12.16 and GCC 14.2.0 on Linux. Use Python 3.10 or later and a C++17 compiler with the GCC or Clang bit-count builtins.

From this directory, run the two checks and compare their output with the recorded logs using a POSIX shell.

```sh
sh reproduce.sh
```

For a faster C++ run with an OpenMP-capable GCC build, use the following command.

```sh
OPENMP=1 OMP_NUM_THREADS=4 sh reproduce.sh
```

To inspect each program separately, run the following commands.

```sh
python3 verify_m22.py
g++ -std=c++17 -O3 count_m22.cpp -o count_m22
./count_m22
```

- [Python output](results/python.txt) records 242 star representatives and 1,195,555 completed candidates. The program verifies the design, upper-bound witnesses, lower bounds, and structural descriptions. The counts in its final column refer to the search after symmetry reduction.
- [C++ output](results/cpp.txt) counts labeled sets. The program constructs the design separately, checks all 22 points without symmetry reduction, and counts each qualifying set at its first qualifying point. The two programs share the averaging argument on page 2, so agreement checks implementation differences while the argument itself still merits review.

## Scope and provenance

This is an AI-assisted computational mathematics note prepared with OpenAI ChatGPT (Codex). The assistant developed the argument, wrote the note and both programs, and executed the checks. The outputs are records of actual runs. The result has not undergone independent peer review or proof-assistant verification.

The reference graph is the disjointness graph on the 77 blocks of the Witt design S(3,6,22). [Brouwer’s graph description](https://aeb.win.tue.nl/drg/graphs/M22.html) gives the construction. [Razborov](https://arxiv.org/abs/2104.09406) established the sparse-half inequality for strongly regular graphs. The focus here is the exact optimum, its equality cases and the full profile for M₂₂.
