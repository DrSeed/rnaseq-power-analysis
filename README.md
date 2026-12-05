# RNA-seq Power Analysis

> Three replicates per group isn't a design. It's a habit.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated negative binomial counts by `demo.py`: power against replicates for different fold changes, expression levels and biological variability.

## Why This Exists

"How many replicates do I need?" has an answer, but it depends on three things people rarely write down: the smallest fold change you care about, how highly the gene is expressed, and how variable your biological replicates are (the dispersion). This repo estimates power by simulation, the honest way. Draw counts many times, test each draw, count the hits.

## The Three Levers

| Lever | Effect on power | Cost |
|-------|-----------------|------|
| More replicates | Large, at every expression level | Samples, library preps |
| Deeper sequencing | Helps low-count genes, then plateaus | Sequencing only |
| Lower dispersion | Large (better-controlled biology) | Experimental discipline |

The demo's right-hand panel is the key one. Once a gene is well expressed, more reads stop helping and only more replicates or less variable samples do.

## Typical Dispersions

| Sample type | Dispersion (roughly) |
|-------------|----------------------|
| Technical replicates / cell lines | 0.01-0.05 |
| Inbred animals | 0.05-0.2 |
| Human tissue / patients | 0.2-0.6 |

## Usage

```python
from power import simulate_power, replicates_needed
simulate_power(mean_count=100, fold_change=2, n_per_group=4, dispersion=0.1, alpha=0.001)
replicates_needed(100, 1.5, dispersion=0.4, alpha=0.001)
```

Use an alpha around 0.001 as a rough stand-in for a genome-wide FDR threshold.

## When NOT to Use This

- **Dispersion is treated as known.** Real tools estimate it from your few replicates, which costs extra power at small n. Treat these numbers as best-case.
- **Library sizes are assumed equal**, and there are no covariates or batch effects.
- **For a full design study**, use pilot data with dedicated tools such as RNASeqPower or PROPER.

## The Uncomfortable Truth

With human-tissue variability and a 1.5-fold change, the demo doesn't reach 80% power even with 40 replicates per group. Three per group finds the big effects and misses the rest. That's acceptable only if you say so.

## Further Reading

- Schurch N. J. et al. "How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use?" RNA (2016).
- Hart S. N. et al. "Calculating sample size estimates for RNA sequencing data." Journal of Computational Biology (2013).
- Love M. I., Huber W. & Anders S. "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2." Genome Biology (2014).
