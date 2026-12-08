---
title: "4. Exercises"
linkTitle: "Exercises"
weight: 4
math: true
---

<details>
<summary>1. 20,000 genes are tested; you want an FDR of 10%. The 1,000th smallest p-value is 4 × 10⁻³. Is it significant?</summary>

The BH threshold at rank 1,000 is $(1000/20000) \times 0.10 = 5 \times 10^{-3}$. Since $4 \times 10^{-3} \le 5 \times 10^{-3}$, yes — and so is everything ranked above it.
</details>

<details>
<summary>2. A collaborator sequenced all 12 cases in March and all 12 controls in September. What can you still do?</summary>

Nothing that separates batch from group: the two are perfectly confounded. You can describe the data, and you can propose re-sequencing a balanced subset to estimate the batch effect. Say so plainly rather than adjusting for a variable that is the comparison.
</details>

<details>
<summary>3. Why is "reproduce a published figure from public data" a better first project than a new analysis?</summary>

It has a known answer, so every discrepancy is informative; it exercises the whole chain (download, process, analyse, plot); and it teaches how incompletely methods are usually described.
</details>

<details>
<summary>4. In the stage 4 project, the causal variant explains 1% of variance and <i>n</i> = 2,504. A colleague runs the GWAS once, finds nothing at 5 × 10<sup>−8</sup> and concludes the pipeline is broken. What do you say?</summary>

The expected power is about 0.34 (non-centrality $2504 \times 0.01/0.99 = 25.3$ against a threshold of $\chi^2_1 = 29.7$), so a miss is the expected outcome in about two runs out of three. Check the pipeline with a larger effect (2%, power about 0.96) or a larger sample before concluding that it is broken; also check $\lambda_{GC}$ and the QQ plot for signs of a real fault.
</details>

<details>
<summary>5. A collaborator in another country asks for the individual-level genotypes of your Vietnamese cohort by e-mail "for a quick check". What do you do?</summary>

Do not send them. Check the consent categories, the data access agreement and the cross-border transfer rules; route the request through the data access committee or the cohort's governance process, with a project description and a named list of users. If the need is a quick check, offer summary statistics or a run inside your own environment (the workflow travels, the data stay), after confirming that these are permitted.
</details>

<details>
<summary>6. Why does the Data Use Ontology matter for a lab that is not itself a data repository?</summary>

It lets you record consent limits in a machine-readable form on each dataset, so that a later request (new project, new collaborator, commercial partner) can be checked against the limit before any data move, rather than depending on someone's memory of a consent form.
</details>
