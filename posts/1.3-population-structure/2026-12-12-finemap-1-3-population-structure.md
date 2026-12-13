---
title: "Statistical fine-mapping, post 1.3: population structure and relatedness, how ancestry confounds association, and how to correct for it"
date: 2026-12-12
type: method
series: finemap
part: "1.3"
summary: "Why people of different ancestry, and people from the same family, can fool an association scan, and the standard tools for seeing both: Fst, KING kinship and principal component analysis. We plant a family and a trait with a real cause, then watch a scan find false hits and lose them again as we correct for ancestry."
tags: ["fine-mapping", "population structure", "relatedness", "PCA", "kinship", "confounding", "statistical genetics", "tutorial"]
draft: false
---

[![Code](https://img.shields.io/badge/code-GitHub-181717?logo=github)](https://github.com/vivekruhela/statistical-genetics/tree/main/posts/1.3-population-structure)
[![Languages](https://img.shields.io/badge/code-R%20%2B%20Python-2f6f9f)](https://github.com/vivekruhela/statistical-genetics)
[![License](https://img.shields.io/badge/license-MIT-blue)](https://github.com/vivekruhela/statistical-genetics/blob/main/LICENSE)

## Contents

- [A gene for eating with chopsticks](#a-gene-for-eating-with-chopsticks)
- [Two kinds of hidden structure](#two-kinds-of-hidden-structure)
- [How far apart are our populations? Fst](#how-far-apart-are-our-populations-fst)
- [Who is related? Kinship](#who-is-related-kinship)
- [Where does each person sit? PCA](#where-does-each-person-sit-pca)
- [What ancestry does to a scan](#what-ancestry-does-to-a-scan)
- [How many PCs, and other fixes](#how-many-pcs-and-other-fixes)
- [A short checklist](#a-short-checklist)
- [Try it yourself](#try-it-yourself)
- [Concepts in this post](#concepts-in-this-post)
- [References](#references)

## A gene for eating with chopsticks

Here's an old thought experiment that every geneticist hears sooner or later [@1,2]. Suppose you
collect a few hundred people in San Francisco, ask each one whether they eat with chopsticks, and
run an association scan. You will find a "chopsticks gene", and it will be wildly significant.

It isn't a gene for chopsticks, of course. Some of your volunteers have East Asian ancestry and
grew up eating with chopsticks, others don't, and *any* variant whose allele frequency differs
between East Asians and Europeans will line up with the trait. The scan isn't wrong about the
correlation. It's wrong about what the correlation means. Ancestry is quietly sitting behind both
the genotype and the trait.

That is **population structure**, and it's the most famous way an association study fools itself.
The trait doesn't have to be cultural. Diet, climate, how a clinic measures blood pressure, who
gets referred to which hospital: anything that differs between groups of different ancestry will
do it. In this post we'll measure the structure in our own cohort, see how badly it can mislead a
scan, and fix it.

## Two kinds of hidden structure

People in a study are not independent draws from one big population. Two things break that:

- **Ancestry.** Our 443 people come from five populations: Utah residents with northern and
  western European ancestry (CEU), British (GBR), Finnish (FIN), Tuscan (TSI) and Yoruba from
  Nigeria (YRI). Each has its own allele frequencies, a little different for the Europeans, more
  different between Europe and Africa.
- **Family.** Two siblings share half their DNA; a parent and child share exactly one copy at
  every variant. If both are in your study, they count twice, and with them any shared
  environment.

The two are the same thing at different scales. Everyone is related to everyone else if you go
back far enough; ancestry is distant relatedness spread across a whole population, family is
recent relatedness between a few people. The tools differ, though, so we'll take them one at a
time.

## How far apart are our populations? Fst

The classic measure of how different two populations are is **Fst**: the share of the variation
in allele frequencies that lies *between* the populations rather than within them. Zero means the
two are one population; one means every variant is fixed for different alleles. Human populations
are close to zero, because we are a young species and we move around.

I computed Hudson's version of Fst [@7,6] for every pair of our populations, from the variants
we'll use for the rest of the post (common ones, thinned so that no two are strongly correlated):

| | British | Finnish | Tuscan | Yoruba |
|---|---|---|---|---|
| **Utah (CEU)** | 0.0003 | 0.0060 | 0.0033 | 0.098 |
| **British** | | 0.0065 | 0.0037 | 0.099 |
| **Finnish** | | | 0.011 | 0.100 |
| **Tuscan** | | | | 0.096 |

Two things to notice. Between any two European groups Fst is tiny, about 1% at most (Finns
against Tuscans), and Utah and British are practically one population. The Finns stand a little
apart from the rest (a small founding population, long ago). Between Europeans and Yoruba it is
about 10%, many times larger than any gap inside Europe. These numbers sound small, but across hundreds of thousands
of variants they are more than enough to sink a scan, as we'll see.

## Who is related? Kinship

To find relatives, we compare every pair of people. The number we want is the **kinship
coefficient**: the probability that an allele picked at random from one person and one from the
other are copies of the same ancestral allele, inherited from a recent common ancestor. A person
with themselves (or an identical twin) is 0.5; parent and child, and full siblings, are 0.25;
grandparent, aunt or half-sibling 0.125; first cousins 0.0625.

The textbook way to estimate it standardises each variant by its allele frequency and averages
over the genome. That is the **genetic relationship matrix** (GRM), and it works beautifully in
one population. In a mixed cohort it has a problem: which allele frequency? If you use everyone
pooled, two Yoruba share more alleles than the pooled frequencies predict, simply because they
are both Yoruba, and the GRM calls them relatives.

KING-robust kinship [@5] sidesteps the question. It needs no allele frequencies at all, just two
counts for each pair: the variants where both are heterozygous, and the variants where one has two
copies of an allele and the other has none (**opposite homozygotes**). Relatives share a lot of the
first and almost none of the second, because a parent always passes one of their two alleles to a
child. And unlike the GRM, these counts are not thrown off by a shared ancestry.

To check it works, I planted a small family in our data, built from real people's genotypes by
passing one allele per variant from each parent:

- a **duplicate** of one Yoruba person, with 0.1% of genotypes miscalled, the way a sample run
  twice by mistake would look;
- two **children** of a British couple, so each is a child of the couple and the two are full
  siblings;
- a **grandchild**, the child of the first child and a Tuscan person, so that the British couple
  are grandparents and the second child an aunt or uncle.

That gives 11 related pairs with known answers. Here is every pair in the cohort, by the two
measures:

<iframe src="/finemap/1.3/relatives.html" title="Kinship of every pair of people: KING kinship against opposite homozygotes, and the GRM against KING" width="100%" height="500" style="border:0;" loading="lazy"></iframe>

On the left, KING kinship against the share of opposite homozygotes. The strangers are a dense
cloud at zero. The planted family sits exactly where it should: the duplicate at 0.5, the four
parent-child pairs at 0.25 with *no* opposite homozygotes at all, the full siblings at 0.25 too
but with a few percent of opposite homozygotes (siblings can inherit different alleles from both
parents), and the three second-degree pairs at 0.125. KING found all 11 planted pairs and put each
in the right degree: 11 out of 11.

On the right, the GRM built from pooled frequencies against KING. For the European pairs the two
agree. For the Yoruba pairs, the GRM floats up: all 3,916 pairs of our 89 Yoruba look like
third-degree relatives or closer, every single one, against 3 real pairs that KING flags in the
whole cohort. That's population structure masquerading as family.

Among our real people, KING found three pairs of third-degree relatives, all British, with
kinship 0.081, 0.074 and 0.048, about what first cousins share. For the rest of the post I keep one
person from every pair that is second-degree or closer (KING above 0.0884). None of our real
people are that close, so nobody is dropped and `keep_unrelated.txt` holds all 443. Why second
degree? Closer relatives distort PCA and inflate a scan; more distant ones are many and their
effect is small, and a mixed model (below) handles them better than removing people. The three
cousin pairs stay in, and we'll meet them again in a minute.

## Where does each person sit? PCA

Now ancestry, person by person. **Principal component analysis** takes every person's genotypes at
the thinned variants and finds the few directions along which people differ most [@3,4]. Each
person gets a score on each axis, a **principal component** (PC). In genetics the top PCs nearly
always trace ancestry, because ancestry shifts thousands of variants in the same direction at once.

Two details matter. First, I fit the PCA on the unrelated people only. A family is a group of
people with very similar genotypes, and PCA happily spends an axis on it. Anyone dropped as a
relative is then *projected* onto the axes the others defined, so they get scores too (here that is
nobody, since nobody was dropped). Second, the variants
are thinned and a few long stretches of the genome where variants travel together for unusual
reasons are left out (the MHC, two inversions on chromosomes 8 and 17, and the lactase region),
otherwise a PC can end up describing one region instead of ancestry [@10].

<iframe src="/finemap/1.3/pca.html" title="Principal components of the whole cohort, and of the Europeans alone" width="100%" height="500" style="border:0;" loading="lazy"></iframe>

On the left, everyone. PC1 is Africa against Europe: the Yoruba on one side, all four European
groups on the other, and it alone explains 5.7% of the variation the PCA sees, eight times more
than PC2. PC2 then starts to pull the Europeans apart, Finns at one end and Tuscans at the other,
and PC3 separates the British and Utah groups from both. On the right, the same analysis with the
Europeans alone. With Africa out of the way, the axes show finer structure: the Finns separate
along PC1, and PC2 runs roughly from north (British and Utah) to south (Tuscan). With a large enough
sample, PCs within Europe famously draw a recognisable map of the continent [@9].

Then something the plot doesn't show. In the whole cohort, PCs 4, 5 and 6 each belong to one of
our three British cousin pairs: the two cousins score about 0.5 and everyone else sits near zero.
In the Europe-only PCA they take PCs 3, 4 and 5. Three pairs of cousins among 443 people were
enough to claim their own axes, ahead of any real ancestry. That's why many studies remove
relatives down to third degree (KING above 0.0442) before the PCA, even when they keep them for the
scan. In our scan it does no harm, as we'll see: ten PCs include those three, which cost three
degrees of freedom and nothing else. But if you only used five PCs, three of them would be
describing families.

## What ancestry does to a scan

Now the experiment. I made up a trait for our unrelated people with two ingredients:

- **A non-genetic difference between populations:** the Yoruba average one standard deviation
  higher, the Finns half higher, the Tuscans half lower. Think of diet, climate, or a clinic that
  measures differently.
- **One real causal variant** that explains 10% of the trait's variance. I picked it at random
  among variants that are common in both Europeans and Yoruba, *with the same frequency in both*,
  so that it is not itself tied to ancestry. It is chr1:101808392:G:T, at 57% in our Europeans
  and 56% in our Yoruba.

Then I ran the same linear association scan across every common variant in the genome, about
5.7 million of them, first with no correction at all:

<iframe src="/finemap/1.3/manhattan.html" title="Manhattan plots of the scan with no correction and with ten principal components" width="100%" height="620" style="border:0;" loading="lazy"></iframe>

The top panel is the chopsticks gene, many times over. With no correction, the scan finds 56,571
genome-wide hits, and 56,548 of them are nowhere near the causal variant; they fall in 314
separate places across the genome. Every one of them is a variant whose frequency differs between
the Yoruba and the Europeans, or among the Europeans. The real causal variant, in orange, is there, at
$p \approx 1.5 \times 10^{-12}$, but it's one peak among 315, with nothing to tell it apart from
the false ones.

The bottom panel is the same scan with the first ten PCs as covariates. The false hits are gone:
all 13 hits
left sit at the causal variant, which stands alone at $p \approx 2 \times 10^{-13}$.

A good single number for how much a scan is distorted is the **genomic inflation factor**,
$\lambda$: the median of the scan's test statistics divided by the median we'd expect if nothing
were associated [@8]. A clean scan has $\lambda$ close to 1. Structure pushes up *every* variant
that differs between groups, so it lifts the median.

## How many PCs, and other fixes

<iframe src="/finemap/1.3/lambda.html" title="Genomic inflation as principal components are added, and QQ plots of four scans" width="100%" height="470" style="border:0;" loading="lazy"></iframe>

On the left, $\lambda$ and the number of false loci as we add PCs:

| Correction | $\lambda$ | Genome-wide hits | False loci | Causal variant $-\log_{10} p$ |
|---|---|---|---|---|
| none | 5.99 | 56,571 | 314 | 11.8 |
| PC1 | 1.20 | 13 | 0 | 13.8 |
| PC1–2 | 1.02 | 13 | 0 | 12.6 |
| PC1–3 | 1.01 | 13 | 0 | 12.9 |
| PC1–5 | 1.01 | 13 | 0 | 12.7 |
| PC1–10 | 1.02 | 13 | 0 | 12.7 |
| population labels | 1.01 | 13 | 0 | 13.0 |
| genomic control | 1.00 | 0 | 0 | 2.4 |

PC1 alone, the Africa–Europe axis, removes most of the damage: $\lambda$ falls from 6 to 1.2 and
every false locus disappears. A couple more mop up the differences
among Europeans, and after that extra PCs change almost nothing. They cost almost nothing either: a
few degrees of freedom out of several hundred. That is why "the first ten PCs" is a common default.
In a bigger study with finer structure you'd look at the plot of the PCs themselves and at $\lambda$,
and add PCs until both settle.

Using the population labels as covariates works here too, because in our cohort the labels capture
the structure exactly. In a real study they rarely do: labels are self-reported, coarse, and blind
to mixed ancestry. PCs measure ancestry from the genotypes themselves.

The last row is the oldest fix, **genomic control** [@8]: run the uncorrected scan, and divide every
test statistic by $\lambda$. It makes the median right by construction, and the QQ plot on the
right looks well behaved. But it treats every variant alike, when structure hits the most
differentiated variants hardest. Dividing by one number is too much for the many innocent variants
and too little for the worst ones. In our scan it does remove every false hit, but it takes the
real one with it: the causal variant falls to $p \approx 0.004$, nowhere near genome-wide
significance. Genomic
control is still useful as a check, but not as the correction.

The modern approach, and the one most large studies use, is a **linear mixed model** [@11,15].
Instead of a few PCs, it uses the whole relationship matrix between people to model how similar
everyone's trait should be because of shared ancestry and shared family. It corrects for fine
structure and cryptic relatives at once, so you can keep relatives in. Tools such as REGENIE [@14]
make it fast at biobank scale. With a few hundred unrelated people, PCs do the job, which is why
this post stops there.

## A short checklist

1. **Prune first.** Use common, thinned variants for kinship and PCA, and leave out the long-range
   LD regions.
2. **Kinship with KING.** It isn't fooled by ancestry. Look at every pair closer than second
   degree; duplicates are almost always mistakes.
3. **Remove one of each close pair** before PCA, or use a mixed model that keeps them.
4. **PCA on the unrelated people**, then project the rest. Plot PC1 against PC2, and look. Check
   the later PCs too: one that only two or three people load on is a family, not ancestry.
5. **Correct the scan.** Add PCs as covariates (ten is a fine default) or use a mixed model.
6. **Check $\lambda$ and the QQ plot.** Close to 1 means the correction worked; a real polygenic
   trait in a big study can push it a little above 1 honestly (post 2.1 explains why).
7. **Never trust a hit that only shows up uncorrected.**

## Try it yourself

The whole post runs on the playground from post 0, in a few minutes on a compute node:

```bash
conda activate statgen-r
bash posts/1.3-population-structure/run_all.sh data results/post-1.3               # R
TRACK=python bash posts/1.3-population-structure/run_all.sh data results/post-1.3  # Python
```

and `bash posts/1.3-population-structure/check.sh data` runs both and checks that R and Python
keep the same people and give the same numbers.

KING-robust kinship is a few lines once the genotypes are in a matrix. In R, with the pruned
genotypes as variants × people:

```r
source("lib/statgen.R")
g <- read_bed("results/post-1.3/pruned")             # counts of one allele: 0, 1, 2 or NA
het <- 1 * (!is.na(g) & g == 1)
hom0 <- 1 * (!is.na(g) & g == 0); hom2 <- 1 * (!is.na(g) & g == 2)
hethet <- crossprod(het)                              # both heterozygous
opposite <- crossprod(hom0, hom2) + crossprod(hom2, hom0)
nhet <- colSums(het)
king <- (hethet - 2 * opposite) / outer(nhet, nhet, "+")
```

And a PCA in Python:

```python
import sys
import numpy as np
sys.path.insert(0, "lib")
import statgen as sg

g = sg.read_bed("results/post-1.3/pruned")         # variants x people
p = np.nanmean(g, 1) / 2
ok = (p > 0) & (p < 1)
z = (g[ok] - 2 * p[ok, None]) / np.sqrt(2 * p[ok, None] * (1 - p[ok, None]))
z[np.isnan(z)] = 0
K = z.T @ z / ok.sum()                              # people x people
eigenvalues, pcs = np.linalg.eigh(K)
pc1, pc2 = pcs[:, -1], pcs[:, -2]                   # eigh sorts smallest first
```

For a real study you'd use PLINK: `--indep-pairwise` to prune, `--make-king-table` for KING
kinship, `--king-cutoff` to drop relatives, `--pca` (with `approx` for big samples), and covariates
in `--glm` [@13]. Our scripts do the same arithmetic in the open.

A few things to try:

1. In `04_confounding`, set every population shift to zero and rerun step 4. What is $\lambda$
   with no correction now?
2. Give the shift only to the Finns, and see how many PCs it takes to fix the scan, and whether the
   Europe-only PCs would have been enough.
3. In `02_relatives`, add a first cousin to the planted family (a child of the grandchild's
   parent's sibling is one route) and see where it lands, and whether the GRM can tell it from
   two unrelated Yoruba.

<details>
<summary><strong>For the curious</strong>: the formulas, and a few caveats</summary>

**Hudson's Fst.** For two populations with sample allele frequencies $p_1, p_2$ from $n_1, n_2$
sampled alleles, each variant contributes a numerator
$N = (p_1 - p_2)^2 - \frac{p_1(1-p_1)}{n_1 - 1} - \frac{p_2(1-p_2)}{n_2 - 1}$ and a denominator
$D = p_1(1 - p_2) + p_2(1 - p_1)$, and Fst is $\sum N / \sum D$, a ratio of averages. Bhatia and
colleagues [@6] showed why this beats averaging per-variant ratios: rare variants otherwise
dominate.

**KING-robust.** For people $i$ and $j$,
$\hat\phi_{ij} = \frac{N_{Aa,Aa} - 2\,N_{AA,aa}}{N^{(i)}_{Aa} + N^{(j)}_{Aa}}$, where $N_{Aa,Aa}$
counts variants where both are heterozygous, $N_{AA,aa}$ those where they are opposite homozygotes,
and $N^{(i)}_{Aa}$ person $i$'s heterozygous variants. The cutoffs 0.354, 0.177, 0.0884 and 0.0442
sit halfway (on a log scale) between the expected values of successive degrees. KING also has a
"between-family" form for pairs from different populations [@5]; the robust form assumes the two
people share an ancestry, and it can underestimate kinship for a pair of mixed ancestry, but it
never invents relatives out of ancestry, which is what matters here.

**Parent-offspring versus siblings.** Both have kinship 0.25. A parent and child always share at
least one allele, so they have essentially no opposite homozygotes; siblings can have them
wherever both parents are heterozygous. The share of opposite homozygotes (IBS0) separates them,
with a cut around 0.005.

**Projected PCs.** If $K = Z^\top Z / m$ for the unrelated people, with eigenvectors $U$ and
eigenvalues $\lambda$, a new person with standardised genotypes $z$ gets scores
$(z^\top Z / m)\,U / \lambda$. Because $z$ was not used to fit the axes, its scores shrink toward
zero, by an amount that grows with the ratio of people to variants [@4].

**Our planted family is a simplification.** Each child gets one allele from each parent at every
variant independently. Real inheritance passes on long chunks of chromosome, so real siblings vary
more around 0.25 than ours do. For variants pruned to be nearly independent, the averages are the
same.

</details>

## Concepts in this post

- **Population structure:** allele frequencies that differ between groups of people within a study.
- **Confounding:** a third factor, here ancestry, that drives both the genotype and the trait.
- **Fst:** the share of allele frequency variation that lies between populations.
- **Kinship coefficient:** the chance that alleles drawn from two people are inherited copies of the same one.
- **KING-robust kinship:** a kinship estimate from shared heterozygotes and opposite homozygotes, unaffected by ancestry.
- **Genetic relationship matrix (GRM):** average genotype similarity between people, standardised by allele frequency.
- **Principal component analysis:** a few axes that summarise genome-wide variation; in genetics they trace ancestry.
- **Genomic inflation factor ($\lambda$):** how much a scan's median test statistic exceeds what chance would give.
- **Genomic control:** dividing every test statistic by $\lambda$.
- **Linear mixed model:** an association model that accounts for how related everyone is.

## References

1. Lander ES, Schork NJ. Genetic dissection of complex traits. *Science* 265, 2037–2048 (1994).
   [doi:10.1126/science.8091226](https://doi.org/10.1126/science.8091226)
2. Hamer D, Sirota L. Beware the chopsticks gene. *Molecular Psychiatry* 5, 11–13 (2000).
   [doi:10.1038/sj.mp.4000662](https://doi.org/10.1038/sj.mp.4000662)
3. Price AL, Patterson NJ, Plenge RM, Weinblatt ME, Shadick NA, Reich D. Principal components
   analysis corrects for stratification in genome-wide association studies. *Nature Genetics* 38,
   904–909 (2006). [doi:10.1038/ng1847](https://doi.org/10.1038/ng1847)
4. Patterson N, Price AL, Reich D. Population structure and eigenanalysis. *PLoS Genetics* 2, e190
   (2006). [doi:10.1371/journal.pgen.0020190](https://doi.org/10.1371/journal.pgen.0020190)
5. Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM. Robust relationship inference
   in genome-wide association studies. *Bioinformatics* 26, 2867–2873 (2010).
   [doi:10.1093/bioinformatics/btq559](https://doi.org/10.1093/bioinformatics/btq559)
6. Bhatia G, Patterson N, Sankararaman S, Price AL. Estimating and interpreting FST: the impact of
   rare variants. *Genome Research* 23, 1514–1521 (2013).
   [doi:10.1101/gr.154831.113](https://doi.org/10.1101/gr.154831.113)
7. Hudson RR, Slatkin M, Maddison WP. Estimation of levels of gene flow from DNA sequence data.
   *Genetics* 132, 583–589 (1992). [doi:10.1093/genetics/132.2.583](https://doi.org/10.1093/genetics/132.2.583)
8. Devlin B, Roeder K. Genomic control for association studies. *Biometrics* 55, 997–1004 (1999).
   [doi:10.1111/j.0006-341X.1999.00997.x](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
9. Novembre J et al. Genes mirror geography within Europe. *Nature* 456, 98–101 (2008).
   [doi:10.1038/nature07331](https://doi.org/10.1038/nature07331)
10. Price AL et al. Long-range LD can confound genome scans in admixed populations. *American
    Journal of Human Genetics* 83, 132–135 (2008).
    [doi:10.1016/j.ajhg.2008.06.005](https://doi.org/10.1016/j.ajhg.2008.06.005)
11. Yang J, Zaitlen NA, Goddard ME, Visscher PM, Price AL. Advantages and pitfalls in the
    application of mixed-model association methods. *Nature Genetics* 46, 100–106 (2014).
    [doi:10.1038/ng.2876](https://doi.org/10.1038/ng.2876)
12. Koenig Z et al. A harmonized public resource of deeply sequenced diverse human genomes.
    *Genome Research* 34, 796–809 (2024). [doi:10.1101/gr.278378.123](https://doi.org/10.1101/gr.278378.123)
13. Chang CC et al. Second-generation PLINK: rising to the challenge of larger and richer datasets.
    *GigaScience* 4, 7 (2015). [doi:10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)
14. Mbatchou J et al. Computationally efficient whole-genome regression for quantitative and binary
    traits. *Nature Genetics* 53, 1097–1103 (2021).
    [doi:10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7)
15. Sul JH, Martin LS, Eskin E. Population structure in genetic studies: confounding factors and
    mixed models. *PLoS Genetics* 14, e1007309 (2018).
    [doi:10.1371/journal.pgen.1007309](https://doi.org/10.1371/journal.pgen.1007309)

*Every figure was made for this post with the code in `posts/1.3-population-structure/`. The
genotypes are from the HGDP + 1000 Genomes panel [@12]; the family and the trait were planted by
the scripts.*
