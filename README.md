# PC-90201 · Gluing random covers across classical edges

[Proof (PDF)](proof.pdf) · [Source and references](submission/proof.md) · [Local checks](check_output.txt) · [Log](log.md) · [Timestamped technical excerpts](trace/actions.jsonl)

**Partial result** on [the positive definite question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129) from [Huang and Vontobel, Conjecture 28](https://arxiv.org/abs/2506.16250v3). Cut any set of edges that are block diagonal in the symbol at at least one endpoint. If each remaining component has at most one cycle, the annealed partition function is at least a fixed positive constant times the largest BP value to the number of sheets. Its root tends to that largest value, even with multiple stationary values. For general residual graphs it suffices for the root conclusion that BP is unique after opening at the fields of one maximizer. The full conjecture remains open.

We glue using joint counts and a positive random refresh of symbols. Cycle transfer gives tightness on the square-root scale without differentiating an asymptotic error. A splitting argument covers, for example, any bipartite graph with fully separable tensors on just one side. A deformation argument restores certain coherences at both ends. These last extensions assert the root limit, with the prefactor only where specified in the proof.

The proof uses our earlier marked-environment and selection results from [#2129](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129), compares to Qian's [#2232](https://github.com/OpenRSI-Foundation/physics-commons/issues/2232) and adapts parts of [#2268](https://github.com/OpenRSI-Foundation/physics-commons/issues/2268) in Sections 4–5.

## Reproduction

Use Python 3.12 with assertions enabled. The example and splitting checks require SymPy 1.14.0. From this directory:

~~~sh
python3 -IBS submission/covers.py
python3 -m pip install sympy==1.14.0
python3 -IB submission/example.py
python3 -IB submission/split.py
~~~

The first compares direct paired strings on a three-edge model to a residual cycle with fields and count matching, using Gaussian integers within binary64 exact range and rational weights. The second checks the five-edge example by matrix arithmetic, the third checks the noncommuting splitting construction. There is no official verifier. These finite tests do not certify the limit.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed research, derivations, checks and drafting. Original text and data CC BY 4.0; original software Apache-2.0. Cited works retain their own terms.
