# Cospectral cubic graphs with a linear gap in matching number

This repository verifies the construction studied by Marek Gałązka and Hanna Wdowicka. For each positive integer `t`, the graphs `G_t` and `H_t` are connected, have degree three at every vertex, and have the same adjacency spectrum. Each graph has `32t` vertices. The largest matchings have `16t` edges in `G_t` and `15t` edges in `H_t`.

## Run the verifier

From the repository directory, run the following command using Python 3 and its standard library.

```sh
python3 verify_cospectral_cubic.py --copies 1
```

The argument is the number of copies of the 32-vertex construction. In the program, `plus` denotes `G_t` and `minus` denotes `H_t`. Local vertex `i` in copy `j` is numbered `32*j + i`, with copy numbers starting at zero.

## What the checks establish

- The verifier constructs both graphs from their edges and checks simplicity, connectivity and degree three.
- It verifies the matrix identity for the switch using exact integers. For the 32-vertex pair it also recomputes all 33 characteristic-polynomial coefficients from traces of adjacency powers.
- It verifies a perfect matching of the first graph and a matching of the second graph that leaves two vertices uncovered in every copy. Deleting the specified five vertices per copy from the second graph leaves seven odd components per copy. At least two vertices per copy on average must therefore remain uncovered, which proves that the displayed matching is maximum.

## Reproduce the recorded results

[results.csv](results.csv) contains separate runs with Python 3.12.16 for `t = 1, 2, 3, 10, 100`. Each row records the order of either graph, the sizes of the two maximum matchings, the size of the deleted set in `H_t`, and the number of odd components left after its deletion. For example, the last run gives matching numbers 1600 and 1500 on 3200 vertices.

```sh
for t in 1 2 3 10 100; do
    python3 verify_cospectral_cubic.py --copies "$t"
done
```

On Windows, the same cases can be run individually with `py verify_cospectral_cubic.py --copies 100`, changing the argument for each case.
