# Anonymous count dynamics: reproducible second-round research notes

These are **author-self-checked research notes**, not independently reviewed or peer-reviewed results. The exact arithmetic audits and analytic proofs are distinct types of evidence. No Lean proof is claimed for anything in this directory. Earlier branch Lean supplements cover only the finite statements expressly stated in those separate supplements; they do not certify this packet.

## Main result: the exact interaction degree

[Two clock classes: sharp degree classification](anonymous-count-two-class-sharp-degree/proof.md). The smallest activation degree needed to make a full-start anonymous count Markov is the size of the smaller removal-clock class (when that class has at least two members), except that a strictly smaller, faster class requires one extra degree. A one-member exceptional class among at least three sites needs degree two. The [general lower bound](anonymous-count-weak-lumping-degree-obstruction/proof.md), [faster-minority lower bound](anonymous-count-fast-minority-degree/proof.md), [small-class algebra](anonymous-count-weak-lumping-small-class-sharp/proof.md), and [arbitrary-clock positive flow construction](anonymous-count-weak-lumping-arbitrary-clocks/proof.md) supply independent checkable components. Activation can have signed coefficients but actual rates are positive.

## Other selected results

* [Near-full down/up filtering](anonymous-count-near-full-loop-universal-inverse/proof.md): the exact transfer is always invertible for positive set-dependent activations and fixed per-site deletion clocks, even with arbitrary finite waits. This does not say every hidden difference is visible on every parameter slice.
* [Adaptive two-snapshot lower bound](anonymous-adaptive-snapshot-weight-lower/proof.md): a necessary short-time statistical exponent, not a matching upper bound. It allows genuinely count-dependent timing within independent trials.
* [Three-site predictive cutoff](anonymous-count-spectral-predictive-cutoff/proof.md): an explicit chosen long-hold schedule gives a logistic cutoff scaling in the prediction of the next no-jump event. This is not average or typical trajectory behavior.

Each subdirectory has `proof.md`, `audit.py`, expected `audit.txt`, and `SHA256SUMS`. Run `sha256sum -c SHA256SUMS` and `python audit.py | diff -u audit.txt -` inside it. The small-class symbolic audit requires SymPy; the cutoff's Decimal controls illustrate, rather than prove, its analytic asymptotic. These are abstract finite mathematical models, with no real-system inference or Erdős search claim.
