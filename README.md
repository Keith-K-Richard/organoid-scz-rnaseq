# organoid-scz-rnaseq

An R pipeline for asking one question of bulk RNA-seq from human brain
organoids: which compound moves the schizophrenia line back toward the
healthy line, and do the data actually support an answer?

The design it is built for: organoids from a healthy donor line (CONT) and a
schizophrenia donor line (SCZ), grown as autonomic or cerebral organoids, and
treated with saline, ketamine, or one of two ketamine analogues. Five
organoids per condition.

```
A_SCZ_KT_3
│  │   │  └ replicate
│  │   └ treatment: S (saline), KT (ketamine), HD, GD (analogues)
│  └ line: CONT (healthy) or SCZ
└ region: A (autonomic) or C (cerebral)
```

The example data in `data/example/` is **simulated**. It has the same shape
as the real experiment and a planted answer, so anyone can run the pipeline
and check that it finds what was put there. No patient or lab data is in
this repository.

## Quick start

```bash
# R 4.3+, DESeq2, ggplot2, yaml, matrixStats, testthat
Rscript scripts/simulate_data.R            # writes data/example/
Rscript scripts/run_pipeline.R             # autonomic region
Rscript scripts/run_pipeline.R config/config.yaml cerebral
Rscript tests/testthat.R                   # unit tests
```

To run on your own counts, point `config/config.yaml` at them. The counts file
needs gene IDs in the first column and one column per library, named as above.

## What it does

1. **Checks the inputs.** Refuses non-integer counts (a TPM matrix passed by
   mistake will otherwise "work"), duplicated genes, and sample sheets that
   disagree with the sample names.
2. **Library QC.** Depth per library and per group, how many genes are seen
   in every library, and which libraries fall under a depth cutoff.
3. **One DESeq2 model** on all groups, `~ group`, healthy saline as
   reference, defaults untouched. Ten contrasts, all written as linear
   combinations of group means:
   - disease: `SCZ_S vs CONT_S`
   - drug within the SCZ line: `SCZ_X vs SCZ_S`
   - lines compared under the same drug: `SCZ_X vs CONT_X`
   - drug by line interaction: `(SCZ_X − SCZ_S) − (CONT_X − CONT_S)`
4. **Hit support.** For every gene that passes FDR, how many libraries in each
   involved group have any reads at all. Hits that rest on a group of all
   zeros are flagged.
5. **Depth sensitivity.** The whole model is refit without shallow libraries.
   A result that appears or vanishes here is about depth, not biology.
6. **Compound ranking**, two ways (see below), and a plain-language verdict
   that will say "cannot rank" when there is no disease signature to reverse.

Outputs land in `results/<region>/`: `library_qc.csv`, `group_depth.csv`,
`de_summary.csv`, `fdr_hits.csv`, `compound_ranking.csv`, figures, a run
log, and `sessionInfo.txt`.

## How compounds are scored

**Strict:** the number of disease signature genes whose drug by line
interaction is significant and opposite in sign to the disease change. Easy
to interpret, but it needs a lot of power.

**Graded (persistence):** regress `SCZ_X vs CONT_X` on `SCZ_S vs CONT_S`
across the signature genes, through the origin. The slope is the fraction of
the disease difference still there when both lines get the drug. Lower is
more rescue.

I started with the obvious graded score, correlating the disease change with
the drug change inside the SCZ line (`SCZ_X vs SCZ_S`), and it was wrong. Both
of those comparisons contain the SCZ saline group, once with each sign, so
noise in those five organoids alone makes them anti-correlated. On simulated
data an inert drug scored a "reversal" of 0.69 with p = 1e-4. The persistence
score compares four separate groups, so there is no shared noise. There is a
regression test for this in `tests/testthat/test-reversal.R`.

One caveat remains. Signature genes are chosen because they were significant,
so their saline fold changes are inflated, and every drug's persistence comes
out below 1. Compare the drugs with each other. Better still, supply an
external schizophrenia gene set (`gene_set:` in the config) so the genes are
not selected on the same data.

## Result on the simulated data

The simulation plants a 150-gene disease signature. HD reverses 60% of it
strongly, KT 30% weakly, GD nothing.

| Drug | Strict reversals | Persistence (95% CI) |
|------|-----------------:|----------------------|
| HD   | 3 of 27          | 0.27 (0.08 to 0.45)  |
| KT   | 0                | 0.45 (0.34 to 0.57)  |
| GD   | 0                | 0.55 (0.40 to 0.71)  |

The order matches the truth. Only 27 of 150 signature genes are recovered at
FDR 0.05, and only 3 strict reversals, which is a fair picture of what five
noisy organoids per group can resolve.

## Layout

```
R/            io, qc, de, reversal, plots  (all functions, no side effects)
scripts/      run_pipeline.R, simulate_data.R
config/       config.yaml
tests/        testthat suite
docs/         METHODS.md: the decisions and why
data/raw/     ignored by git; put real data here
```

## License

MIT
