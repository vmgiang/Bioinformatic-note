---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

A GWAS estimates a small average effect for a common variant; interpretation asks whether one rare variant is *sufficient* to cause disease in one person. They share tools:

- **Reference panels.** The panels used for imputation and PRS ([genetic variation](../../genetic-variation/3-advanced/#38-asian-and-vietnamese-reference-data)) also supply frequency evidence; a panel that imputes rare Vietnamese variants well gives better BA1, BS1 and PM2 evidence.
- **Burden tests.** Gene-based rare-variant tests in large population cohorts (SKAT-O, REGENIE) are the statistical sibling of section 3.13.
- **Bayes factors.** Fine-mapping posterior inclusion probabilities and the points model use the same logic: prior odds times a likelihood ratio.
- **Penetrance.** The denominator of section 1.5 can be estimated from carriers in large population cohorts, and a polygenic background modifies the risk of a monogenic variant.
- **QTLs.** RNA outlier calls (section 3.9) are the individual-level version of expression-QTL logic.
