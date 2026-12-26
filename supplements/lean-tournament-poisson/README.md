# Poisson uniformization for finite regular tournaments

[中文证明、误差界与核验范围](proof.zh.md) · [End-to-end Lean statement](Seven.lean) · [Lean log](verification.txt) · [Exact example](audit.txt)

This supplement connects the [integer/rational certificate](../lean-tournament-rational-skeleton/README.md) at [8fc9e20](https://github.com/SHIN09-git/contact-process-matrix-obstruction/commit/8fc9e20251b3e9a0122b3dd2c4482e7fb1f20636) to probability measures on paths. The [earlier mathematical note](../capped-sorted-first-event-tournament-obstruction/proof.md) already states the continuous-time invariance. The contribution here is a precise uniformization proof, its measure-theoretic Lean implementation and quantitative truncation control.

## Result

Start with a finite regular tournament, unit activation on every directed edge, common recovery rate $r>0$, and a partition into pending occupied, previously removed occupied, and vacant labels. Observe the pair of counts (occupied, pending). With matching initial counts, the two models have identical projected path laws. This includes the joint law of sorted first removals of the initially pending labels and vacancy at any cap, also after conditioning on vacancy at a positive cap. The observed path does not reveal labels. This is a finite-state observation problem. No inference about survival, criticality, or matrix certificates on an infinite lattice follows.

The real-rate construction mixes two stochastic kernels, one for activation alone and one for recovery alone. It uses $v=n^2+2+r(n+1)$. The rational route keeps the original parameters $D,N,U$ and can use a much tighter bound. Both use self-loops. The clock is independent of the skeleton.

## Verification

From this directory in a checkout of **this branch**, use Lean 4.24.0 with Lake, git, sha256sum and a POSIX shell. The script compares the three original source hashes, compiles those files with Lean core, and builds the new modules with Mathlib v4.24.0 pinned to commit `f897ebcf72cd16f89ab4577d0c826cd14afaafc7`. All local proof objects are built in a fresh temporary directory.

```sh
sh verify.sh
python3 audit.py | diff -u audit.txt -
```

The first run downloads Mathlib and its selected binary cache. For an existing Mathlib checkout at that revision with the dependencies and cache already available, run `MATHLIB_DIR=/absolute/path/to/mathlib4 sh verify.sh`. This second mode was used for the included log. The Python check requires Python 3.10+ and the standard library. It uses exact integers and fractions throughout.

| Lean file | Main checked claim |
| --- | --- |
| [Trajectories](Trajectories.lean) | Ionescu–Tulcea construction. A one-step pushforward identity lifts to the whole discrete trajectory by finite restriction and uniqueness. |
| [Rows](Rows.lean) | Atomic microscopic measures, positivity, unit mass, and equality on count events from the original scaled operator. Also reuses the finite path coefficient identity. |
| [RealClock](RealClock.lean) | Generator identity for each microscopic event, arbitrary nonnegative real recovery rate, and both discrete path-law transfers. |
| [TimeChange](TimeChange.lean) | Measurable sampling by an independent simple clock, one-sided path regularity, full path and finite-dimensional equality, rational-clock variant. |
| [Grid](Grid.lean) | Explicit countable sum for ordered observation times starting at zero. The grid may contain repeats. |
| [Support](Support.lean) and [Removal](Removal.lean) | The pending count drops by zero or one a.s., measurable threshold times, exact drop-time identification, joint and conditional laws. |
| [Survival](Survival.lean), [PoissonMix](PoissonMix.lean), [FirstLaw](FirstLaw.lean) | One-step survival, infinite Poisson mixture, generating function and $\Pr(\tau_1>t)=e^{-rp_0t}$. |
| [Vacancy](Vacancy.lean) | Positive probability of the conditioning event for every positive recovery rate and positive cap. |
| [Truncation](Truncation.lean) | Exact Poisson tail, convergence to zero, geometric upper bound, event error on skeleton × clock, and the conditional error inequality for retained/discarded masses. |
| [Seven](Seven.lean) | Both original nonisomorphic seven-site witnesses, starting full. The input is a clock with the specified Poisson increment law. |

### Scope of the machine check

* The discrete laws are constructed. The proof derives projected equality from microscopic rates. The general comparison uses the same label enumeration in the two models. Relabeling and random initial mixtures are treated in the mathematical note.
* `PoissonLaw` assumes a probability law on locally finite simple clocks with the stated independent increments. Existence from independent exponentials, the identification with the unique finite CTMC semigroup, and the usual Skorokhod Borel theorem are justified in the note. Lean checks the product-coordinate law and the subtype with the induced coordinate sigma-field.
* The explicit law of the **first** pending removal is machine checked. The independent labeled exponential construction, the full order-statistic formulas and the sharp common rate formula are proved on paper. The sorted vector law and its joint law with endpoint vacancy are machine checked.
* The [audit](audit.py) separately checks all 4,374 three-state configurations of the original pair, a nonregular control, the two-time conditional example and tail certificates. It is independent of the Lean proofs.

The cutoff convention throughout is $m$ = first omitted tick count. Thus retaining $0,\ldots,K$ means $m=K+1$.
