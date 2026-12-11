# Methods and decisions

Notes on the choices behind the pipeline, written so a reviewer can disagree
with a specific one rather than with the whole thing.

## Why one model instead of one per comparison

Fitting each pair of groups separately gives each model ten libraries to
estimate dispersion from. Pooling all eight groups gives forty. With
organoids, where replicate to replicate variability is large, that difference
decides whether anything passes FDR. It also means every contrast shares one
set of size factors, so results are comparable across contrasts.

The cost is that a few very bad libraries in one group can inflate the
shared dispersion trend. That is what the depth sensitivity refit is for.

## Why DESeq2 defaults are left alone

Median of ratios size factors, parametric dispersion trend, Wald tests,
default Cook's distance handling, unshrunk fold changes. Each default can be
argued with, but changing one is a choice that has to be justified and
reported. Leaving them fixed means the numbers can be reproduced from the
DESeq2 documentation alone.

Fold changes are unshrunk because the reversal scores compare fold changes
across contrasts, and shrinkage is contrast specific. Shrinking would make
noisier contrasts look smaller for reasons unrelated to biology.

## Why "genes tested" excludes NA padj

Genes removed by independent filtering or flagged by Cook's distance have
no adjusted p value. They were never in the multiple testing correction, so
counting them as tested would overstate the search space.

## Hits on an all-zero group

In sparse libraries a gene can be absent from every library in one group and
present at modest levels in another. DESeq2 will happily report a large fold
change with a small p value. That is a detection difference. It can come
from depth, from cell composition, or from real silencing, and the counts
alone cannot tell which. These genes are flagged in `fdr_hits.csv` and left
out of the disease signature by default.

## The 10,000 count cutoff

It is a sensitivity rule, not a claim about the right threshold. The point
is to show which results depend on the shallowest libraries. Change
`low_depth` in the config and rerun.

## Interaction contrast

`(SCZ_X − SCZ_S) − (CONT_X − CONT_S)` asks whether the drug does something
different in the SCZ line than in the healthy line. A drug that shifts the
same genes in both lines is not correcting a disease state, so the
within-line effect alone is not enough.

## Persistence score

See the README for why the naive correlation is biased. The slope is fitted
through the origin because a gene with no disease difference should, under
any drug that does not create new line differences, have no difference in
the drug pair either.

The confidence interval treats genes as independent, which they are not
(co-regulated genes move together). Read it as a rough guide, and do not
rank two drugs whose intervals overlap heavily.

## What this pipeline does not do

- No cell type deconvolution. Organoids vary in composition between batches,
  and a composition shift can look like regulation. If marker genes for
  progenitors, neurons or stressed cells separate the groups on the PCA, this
  needs addressing before any ranking is trusted.
- No batch term. The sample sheet can carry a batch column, but the design is
  fixed at `~ group`. Add `batch + group` if differentiation batches are
  unbalanced across groups.
- No bundled gene set. Which schizophrenia genes to use (common variant,
  rare variant, or expression based) is a scientific choice, and the source
  and version belong in the report.
