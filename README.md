# Erdős problem 538: exact values of M_r(N) for r = 2, 3, 4

A set A of integers in [1, N] is admissible if every m has at most r representations m = p*a with p prime and a in A.
M_r(N) is the largest value of the sum of 1/a over admissible A. Problem 538 asks for the best upper bound.
This is a **partial, computational** result: a table of exact finite values. It says nothing new about the asymptotics.

| r | range of N | first N with M_r(N) < H_N | change points | M_r(N) at the end | M_r(N) loglog N / log N at the end |
|---|---|---|---|---|---|
| 2 | 1 to 500 | 15 | 175 | 5.830630 | 1.7140 |
| 3 | 1 to 3000 | 105 | 271 | 8.352666 | 2.1702 |
| 4 | 1 to 10000 | 1155 | 98 | 9.768474 | 2.3549 |

The working report of Erdős Problem a Day has r = 2, N <= 18; all its values are reproduced. On 24 December 2026 D. Balsa's
verified submission ([erdos-538-m2-m3-exact](https://github.com/davidbp87-droid/erdos-538-m2-m3-exact)) gave exact values for
r = 2, 3 and N <= 200. Our values agree with his `table200.json` at all 400 rows (as exact fractions). What is new here is the
range (r = 2 to N = 500, r = 3 to N = 3000, r = 4 to N = 10000) and the uniqueness of each optimal set.
The last column is far from any limit and supports no conjecture: log log N is about 2 here.

**What is already known and not ours.** The order log N / loglog N for fixed r (Erdős; Snyder; Blair in Lean), and the asymptotic
equivalent of M_r(N) as a Poisson average of hypergraph Turán densities, with a criterion for a leading constant
([A. Henriksson](https://github.com/adkn-ox/erdos-538-lean), [R. M. Wijaya](https://github.com/deetilya/erdos-538-prime-representations)).

## Method

Write H_N - M_r(N) = W_r(N), the least total of 1/a over a set R whose removal makes [1, N] admissible.

- **Finite list of conditions.** Only m with more than r representations matter. If p*a = q*b with p != q, then q divides a, so q <= N:
  primes up to N suffice. This gives a 0/1 covering program: for each such m, remove all but r of the numbers m/p <= N.
- **Consecutive N.** W_r(N-1) <= W_r(N) <= W_r(N-1) + 1/N. If the optimal R for N-1 still works for N, it is still optimal. Only the
  other N are solved again.
- **From floating point to exact values.** At each of the 544 change points HiGHS returns the best R, then the best set that does not contain R.
  The second is dearer by at least 1.8e-5 in every case, against a solver tolerance near 1e-6 or below, so R is the unique optimum and
  W_r(N) is the exact fraction listed.
- **First loss.** M_r(N) = H_N exactly when N < p_1 p_2 ... p_(r+1) / 2. If m has at least r+1 representations m = p*a, the primes p are at least r+1 distinct divisors
  of m, and m divided by the least of these primes is at least p_2 ... p_(r+1); m = p_1 ... p_(r+1) attains this. That gives 15, 105, 1155, as in the table.

## Files and checks

- `table_change_points.jsonl`: r, N, the removed set R, the exact mass W_r(N), and the gap to the second-best set. Between change points W_r is constant.
- `M_values.csv`: W_r(N), M_r(N) and M_r(N) loglog N / log N for every N, in decimals (last column empty at N = 1).
- `solve_highs.py`, `milp_tools.py`: the HiGHS computation.
- `check_table.py`: with no arguments (3 s, standard library) checks in exact arithmetic that every set is admissible and has the stated mass.
  This proves the lower bounds for M_r(N). With `r Nlo Nhi` it proves optimality again with OR-Tools CP-SAT on
  integer weights. We ran this for r = 2 at every change point up to N = 465, for r = 3 up to N = 1725 and for r = 4 at all 98; no disagreement.
  Beyond that CP-SAT hit our time limit.
- `referee/`: an exact dynamic program (bucket elimination, integer weights, no MIP or SAT solver) written by the referee, which proved again that
  the listed set is the unique optimum at all 544 change points. `dp_results.txt` has its output; `python feed.py r Nlo Nhi | ./dp` repeats it (about 23 min in total);
  `python final.py` compares it with the table and the CSV.

Trust boundary: the upper bounds for M_r(N) rest on computer search: HiGHS everywhere, the referee's dynamic program everywhere,
and CP-SAT in the ranges above. There is no Lean proof and no short certificate.

## Second session (independent recheck, 24 Dec 2026)

A separate Claude session, on another machine:
- ran `python check_table.py` (3 s): all 175 + 271 + 98 sets are admissible and have the stated exact masses, for every N in range;
- compared the exact values M_r(N) = H_N - W_r(N) from `table_change_points.jsonl` with D. Balsa's independently certified
  `table200.json` (exact branch and bound, verified by the site): equal at every N <= 200 for r = 2 and r = 3.
It did not rerun HiGHS, CP-SAT or the referee's dynamic program, so the upper bounds beyond N = 200, and for r = 4, rest on those.
