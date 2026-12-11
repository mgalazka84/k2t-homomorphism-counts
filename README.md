# Detecting $K_{2,t}$ minors with two homomorphism counts

**Supplementary Material S1**

Marek Gałązka and Hanna Wdowicka

This repository contains the verification programs, exact outputs and example graphs for the paper. All inputs are generated locally. The proofs are independent of the finite checks. OpenAI ChatGPT assisted in writing and running the code.

## Quick start

From the root of the repository or the unpacked supplement, run

    python3 check_figures.py
    python3 check_examples.py

The first command checks both worked examples. The second reads the four graphs in [examples](examples/) and counts homomorphisms into them. These checks use only the Python standard library. For a complete run, including the exhaustive tests, use the command below.

## Reproduce all checks

    bash reproduce.sh

The script needs Bash, diff, mktemp, GNU g++ with C++17 support and Python 3.10 or newer with assertions enabled. The C++ programs use GCC built-ins and the exact gap check uses the GNU 128-bit integer extension. Tests were run on Linux with g++ 14.2.0 and Python 3.12.16. Python uses only the standard library. Compilation and generation take place in a new temporary directory. The script compares the outputs with the archived text and graph files, deletes its temporary files on exit and returns a nonzero status for a discrepancy.

## Worked examples

[check_figures.py](check_figures.py) verifies the ten-vertex oddomorphism in Figure 1 and checks the quotient after contracting the outer six-cycle. For Figure 2 it enumerates all maps from the four-cycle into both pairs of targets with base the triangle. It checks the full set of 24 strict labellings and the lift counts for each. The program [paths.py](paths.py) includes the case of Figure 3 among the 42 pairs below. The first two examples have expected output in [figures.txt](figures.txt).

## Theorems 4 and 6

The program [audit.cpp](audit.cpp) generates the isomorphism classes of simple graphs of orders 0 to 6 by enumerating the orbits under permutations. It checks the orbit counts against 1, 1, 2, 4, 11, 34 and 156. One routine counts homomorphisms by assigning target vertices and intersecting lists of neighbours. A second routine searches for an oddomorphism by its definition. A recurrence on vertex and edge deletions and edge contractions computes the minimum number of contractions leading to any minor with such an oddomorphism. In this recurrence graph isomorphism is handled by the orbit indices. Neither the parity matrix from the proof nor an assumed equivalence with containing H as a minor is needed.

The output [results.txt](results.txt) covers 209 input types and 13 bases. All 54 root choices are included, with equivalent choices counted separately. There are 11,286 comparisons. For nK_maskM, K is the order of the base and M is the mask with bit j(j-1)/2+i for edge ij, for 0 <= i < j < K. The first nine bases, in row order, are K2, P3, K3, the claw, P4, the paw, C4, the diamond and K4. The four remaining bases are named explicitly.

- roots_x_inputs counts triples (H,r,X).
- strict_X counts input types with a strict inequality for a given H.
- requires_contraction_X counts those strict cases for which no subgraph suffices.
- max_min_contractions is the largest minimum number of contractions among strict cases.
- ordinary_minor_disagreements_X compares the oddomorphism condition with the presence of H itself as a minor. Agreement in this finite sample does not extend to arbitrary H.

The program also constructs the full simple targets for linear forests (K3 and the claw as obstructions, q=2) and edgeless graphs (K2 as obstruction, q=1). It directly compares counts into the disjoint unions with a separate acyclicity and degree test or the absence of edges. The last lines compare the complete-fibre and equal-state rules for H=K3 and X=C4.

## Propositions 8 and 9

The script [paths.py](paths.py) computes powers of the target adjacency matrices by integer walk counting. For t=3 through 6 and L=2 through 10 it compares the gaps on the t parallel paths with both formulae in Proposition 8. The last two columns of [paths.txt](paths.txt) give the gap for the equal-state targets and for Roberson's complete-fibre targets, respectively. No colour factor is included. The same script checks rooted balls by recursive tree encodings and compares traces of adjacency powers through L for the 42 pairs with t=3 through 8 and even L=4 through 16 from Proposition 9.

## Rooted models and the simple targets

- [check_cut.py](check_cut.py) uses seed 20261211 to generate 2,400 parity-constrained witnesses for eight values of t up to 40. It verifies the parity conditions and checks all 9,924 eligible odd poles. The file [cut.txt](cut.txt) records 10,252 models because a given pole can have more than one qualifying component. These are generated instances.
- [check_counts.cpp](check_counts.cpp) obtains counts from a histogram of the pairs preserved by each map and a superset sum over edge masks. It checks all 33,868 labelled input graphs of orders 0 through 6 for each of t=3 and t=4. The separate minor test is exhaustive in this range, where a model needs at most one contraction. The program computes the colour factor separately. The last lines of [counts.txt](counts.txt) check the uncoloured gap on K(2,t) for t=3 through 8.
- [make_targets.py](make_targets.py) writes the two simple targets of Corollary 5 using a pole as root, with q=t+1. The directory examples contains DIMACS edge files for t=3 and t=4. A line beginning with c is a comment, p edge n m specifies the order and size, and e i j specifies an undirected edge with one-based endpoints. The generator refuses to overwrite an existing file. Target orders grow exponentially in t.
- [check_examples.py](check_examples.py) reads the edge lists and checks their simplicity and order. For a simple target G it sums the t-th powers of common-neighbour counts over ordered pairs of vertices, including identical endpoints. This is hom(K(2,t),G). The difference is checked against the base gap times the number of proper (t+1)-colourings. See [targets.txt](targets.txt).

| t | Vertices per target | Edges per target | Count into A | Count into B | Difference |
|---|---:|---:|---:|---:|---:|
| 3 | 56 | 708 | 6553704 | 6543912 | 9792 |
| 4 | 120 | 3280 | 10354693600 | 10353580000 | 1113600 |

For example, to generate a fresh pair in a directory called newgraphs, run

    python3 make_targets.py 3 newgraphs
