# Research and publication rules

## Choose and claim a problem

1. Write down the exact statement, including its quantifiers and hypotheses, and link to the original paper or problem entry. Check later literature, known counterexamples, relevant formal libraries, both repository branches, and open and closed issues and pull requests before starting.
2. Use the existing issue for a problem, record the scope you intend to tackle, and coordinate with anyone already working on it. Keep one directory and catalogue entry per problem.
3. Give priority to substantial open questions and explain what a resolution would change. A stronger statement deserves its own claim when the literature check shows it is genuinely open and the advance is substantive.
4. If earlier work settles the exact question, record the primary source and acknowledge the prior resolution. Reuse known results as dependencies. Formalization work in this collection focuses on its original results and the lemmas needed for them.

## Prepare a result

Use `tasks/<stable-slug>/` for the public package. Include a landing page with the exact result, proof or counterexample, original sources, author and AI-assistance credits, and reproducible checks. Document tool versions, inputs, commands, expected outputs, and which claims each check covers.

Separate a complete resolution from a partial theorem, a conditional result, a finite case, and a candidate proof. Have the proof independently checked before promoting it as a completed discovery. Identify who or what did each review and distinguish an AI-assisted audit from external expert review and peer review.

For Lean claims, pin the toolchain, check that the theorem matches the stated claim, and audit its transitive axioms. Accepted formal proofs use only standard Lean axioms (`propext`, `Classical.choice`, and `Quot.sound`) where needed. A proof with `sorry`, a custom axiom, or a native-computation axiom does not qualify as verified. Describe remaining hypotheses and uncovered steps. An independently reviewed written proof can be published with its current Lean status.

## Publish and reconcile

1. Use `research` for public work in progress, including candidate arguments, experiments, audits, and intermediate formalizations. Use `main` for the published catalogue. Public preprints and partial results carry their precise scope and review status.
2. Before publishing, recheck novelty, scope, credits, and the current catalogue. Prepare a focused pull request based on the latest `main` with the result, proof, and relevant checks. Promote the reviewed package without merging unrelated research.
3. Update the [front-page index](README.md), [full catalogue](CONTENTS.md), [verification guide](docs/verification.md), and [history](HISTORY.md) with the package. Order completed results by mathematical significance. Mark partial results and preprints clearly. Validate links and rendered Markdown and rerun the applicable verifiers on the candidate revision. Record the checks actually run.
4. After publication, verify the files on `main` and link the commit, proof, and checks from the tracking issue. Close a discovery issue only when its stated question has been resolved or a prior resolution has been established. Keep open questions and outstanding review work tracked with their exact scope.
5. If a later audit finds an error or prior resolution, correct the affected claims, verification labels, and catalogue entries. Document the reason, source, and revision in the history.

The catalogue and publication workflow draw on [solved-conjectures](https://github.com/1337isnot1337/solved-conjectures).
