# exploratory_pca_clustering_ilia

[Leer en español](README.es.md)

Exploratory PCA and clustering of the **ILIA 2026 subindicators** (126 subindicators × 20 Latin American and Caribbean countries).
The study looks at how countries behave on the raw subindicators, **before any aggregation into the index**:
which directions separate them, whether they form groups, and how much of that depends on imputed data.

## Questions

1. What are the main directions of variation across countries, and which subindicators drive them?
2. Do countries form distinct groups (typologies), and how stable are those groups?
3. How much do the results change when imputed values are left out, or when redundant subindicators are removed?
4. Do single countries drive the results?

## Summary

* **The gaps are not random.** Countries with more imputed cells score lower on what is observed (Spearman ρ = −0.79).
* **PC1 is overall level** (36–39% of variance). Only PC1 and PC2 stand out from noise.
* **PC2 contrasts national AI strategy and institutions with infrastructure, data, talent and adoption.**
  Cuba, El Salvador and the Dominican Republic lean to strategy; Trinidad and Tobago, Paraguay, Panama and Chile lean to capabilities.
  **This axis depends heavily on Cuba:** without it, the strategy side remains but the connectivity side disappears (section 6).
* **The robust grouping is a split by level:** upper {ARG, BRA, CHL, COL, CRI, ECU, MEX, PER, URY} and lower
  {BOL, CUB, SLV, GTM, HND, JAM, PRY, TTO, VEN}. The Dominican Republic and Panama are borderline.
* **With real data only, four groups appear:** leaders (BRA, CHL, URY), upper-middle, lower, and
  *strategy ahead of capabilities* (CUB, SLV, DOM). The last group is essentially **Cuba plus two borderline countries**:
  without Cuba it dissolves.
* **There are no distinct profile types.** Once level is removed, countries form a gradient, not clusters.
* **Imputation and pruning barely change the level picture.** At k = 2, real-data-only and imputed data give identical groups.
* **Brazil, although extreme on several subindicators, has almost no influence;** Cuba shapes PC2 and the profile view.
  PC1 and the upper/lower split do not depend on either country.

---

## Data

`data/raw/ilia_2026_resultados_consolidados.xlsx` has three aligned sheets:

* `bruto`: raw values, with empty cells where no data exists;
* `normalizado`: an intermediate normalization step;
* `final`: 0–100 scores, with the empty cells imputed using MICE with Bayesian ridge and auxiliary predictors
  (GDP, population, 10-year GDP growth and others).

A `final` value is imputed exactly when the same `bruto` cell is empty. **All 20 countries are kept in every analysis.**

## Configurations

|  | **all subindicators** | **pruned** (redundancy removed at Spearman \|ρ\| ≥ 0.9) |
|---|---|---|
| **A: real data only** (subindicators with no gaps) | A-full: 86 | A-pruned: 70 |
| **I: MICE-imputed `final` sheet** | I-full: 126 | I-pruned: 106 |

Each configuration is analysed in two views:

* **level**: standardized scores (z-scores);
* **profile**: each country's mean z-score removed, leaving its pattern of relative strengths and weaknesses.

Subindicators are referred to by short codes `<DIM>.<SUBDIM>.<nn>` (e.g. `FH.INF.19`); [`data/processed/codebook.csv`](data/processed/codebook.csv)
maps them to names. Dimensions: **FH** enabling factors, **GOB** governance, **IDA** R&D and adoption.

## Method

This section explains each technique and how to read its numbers. The results sections use these terms without explaining them again.

### Preparing the data

* **Masking imputed values.** A `final` value is treated as imputed when the same cell in `bruto` is empty. A keeps only the subindicators
  with no imputed cell for any country; I keeps everything as it is in `final`.
* **z-scores.** Each subindicator is rescaled across the 20 countries as z = (value − mean) / standard deviation (population standard
  deviation). Every subindicator then has mean 0 and standard deviation 1, so none weighs more in the analysis just because its scores
  are more spread out. A z-score of +2 means two standard deviations above the regional mean. Standardizing changes centre and spread,
  not shape: a skewed subindicator stays skewed. With 20 countries the largest possible z-score is √19 ≈ 4.36 (one country at one end,
  the other 19 tied at the other).
* **Level and profile views.** See [Configurations](#configurations).

### Removing redundant subindicators (pruning)

* **Spearman correlation (ρ)** measures how similarly two subindicators *rank* the countries, from −1 (opposite order) to +1 (same order).
  Ranks make it robust to outliers and to curved but monotonic relationships. It is computed on real data only, using the countries
  observed on both subindicators (at least 10).
* **Grouping by complete linkage.** The distance between two subindicators is 1 − |ρ|, so strongly correlated ones are close, whatever
  the sign. Complete linkage only merges groups when *every* pair in the result stays within the cut, so cutting at 0.1 guarantees
  |ρ| ≥ 0.9 between all members of a group.
* **Choosing a representative.** One subindicator per group is kept: the one observed for the most countries, then, on a tie, the one
  least correlated with subindicators outside the group (it adds the most distinct information), then code order. The same list is
  applied to A and I, so the pruned versions stay comparable. Groups at 0.85 and 0.8 are reported but not used.

### Principal component analysis (PCA)

* **What it does.** PCA finds new axes, the **principal components**, each a weighted combination of all subindicators. PC1 is the direction
  along which countries differ most, PC2 the direction of largest remaining variation at right angles to PC1, and so on. With 20
  countries there are at most 19 components.
* **Scores** are the countries' positions on each component; they are the points in the maps.
* **Loadings** are the correlations between each subindicator and each component (−1 to 1); they are the arrows in the biplots.
  A subindicator with a loading near +1 on PC1 rises almost one-for-one with the country's PC1 score.
* **Explained variance** is the share of the total variation a component captures. Its raw size is the **eigenvalue**.
* **How many components to keep** is decided by Horn's parallel analysis, which compares each eigenvalue with what shuffled, structureless
  data produce. It is explained in detail in [How many components are real?](#how-many-components-are-real-parallel-analysis).
* **Signs.** A component's direction is arbitrary: flipping all its signs describes the same axis. For readability, PC1 is oriented so
  that its average loading is positive (higher = better overall), and every other component so that its largest loading is positive.
  The same component can therefore appear mirrored between two runs.

### Clustering

Countries are clustered on their scores on the retained components only, which leaves out the directions that are indistinguishable from noise.

* **Ward hierarchical clustering** (the main method) starts with each country on its own and repeatedly merges the two groups whose merger
  increases the within-group spread (sum of squared distances to the group centre) the least. The full sequence of merges is the
  **dendrogram**; cutting it gives k groups. With 20 countries the dendrogram shows the structure at every level, which is why Ward is the main method.
* **k-means** (the check) places k centres, assigns every country to its nearest centre, moves each centre to the mean of its countries, and
  repeats until nothing changes. The result depends on the starting centres, so it is run from 200 random starts with a fixed seed and the
  best solution is kept.
* **Cluster numbers.** Clusters are numbered by size (1 = largest). k-means clusters are renumbered to match Ward's as closely as possible
  (Hungarian matching), so the same number means the same group. When following clusters from k = 2 to 6, each solution is matched to its
  neighbour, so a group keeps its number and colour while it persists.
* **Silhouette** scores how well each country sits in its cluster. With *a* its average distance to the other members of its cluster and
  *b* its average distance to the members of the nearest other cluster, the silhouette is (b − a) / max(a, b), from −1 to 1.
  Near 1: well inside its cluster. Near 0: between two clusters. Negative: closer on average to another cluster, a **borderline** country.
  The mean over countries rates the whole partition; a common reading is above 0.5 reasonable structure, 0.25–0.5 weak, below 0.25 little.
* **Choosing k.** k = 2 to 6 is tried, and the k with the highest mean Ward silhouette is chosen among the solutions in which no cluster has
  a single country. The full table is in each `results/<configuration>_<view>/k_evaluation.csv`.
* **Gap statistic.** The silhouette cannot say whether there should be groups at all: it is not defined for k = 1. The gap statistic
  (Tibshirani, Walther and Hastie, 2001) can. For each k it measures how tight the clusters are (within-cluster spread, on a log scale) and
  compares that with clustering **structureless data**: 200 sets of random points spread uniformly over the same range as the countries'
  scores. The gap is how much tighter the real clusters are than the random ones. The rule picks the smallest k whose gap is at least the
  next k's gap minus one standard error. **If it picks k = 1, the countries are no more clustered than random points**: they form a
  gradient, and any partition is a convenient cut rather than a discovered typology.
* **Adjusted Rand Index (ARI)** measures how similar two partitions of the same countries are. It looks at every pair of countries and
  asks whether both partitions agree on it (together in both, or apart in both). The plain Rand index is the share of agreeing pairs;
  the adjusted version subtracts the agreement expected by chance from random partitions with the same group sizes. ARI = 1 means identical
  partitions, 0 means no more agreement than chance, and it can be slightly negative. Cluster numbers do not matter, only who is grouped
  with whom. It is used to compare Ward with k-means, configurations with each other, and runs with and without a country.

### Stability (bootstrap)

* **Resampling.** 1,000 times, 20 countries are drawn **with replacement**, so some appear twice and about 7 are left out each time.
  Each resample is clustered again with Ward and the same k.
* **Jaccard per cluster** (Hennig, 2007). For each original cluster, the resample cluster that overlaps it most is found, and their
  overlap is measured with the Jaccard index: shared countries divided by countries in either (1 = same members, 0 = none shared),
  counting only countries present in the resample. The average over resamples says how reproducible the cluster is:
  above 0.75 **stable**; 0.6–0.75 a **pattern**, real but with uncertain membership; below 0.5 it **dissolves**.
* **Co-membership.** For every pair of countries, the share of resamples containing both in which they land in the same cluster. The
  heatmaps show which countries move together and which switch groups; a country's average co-membership with its own cluster flags the borderline ones.

### Comparing results

* **Procrustes alignment.** Two PCA maps can describe the same picture with axes rotated or mirrored. Procrustes analysis centres both
  maps, scales them to the same size, and rotates or reflects one to best match the other. The **disparity** is the remaining sum of
  squared differences: 0 = identical maps, 1 = unrelated. The **displacement** of a country is how far it moves between the aligned maps.
* **Tucker congruence** compares two components through their loadings on the subindicators they share. It is the cosine of the angle
  between the two loading vectors, taken in absolute value because signs are arbitrary. Above 0.95 the components are the same,
  0.85–0.95 similar, below 0.85 they describe different things.
* **ARI** between partitions, as described above.
* **Leaving one country out** reruns everything without Cuba or without Brazil, to see which results depend on a single country.
  The method and results are in [section 6](#6-do-single-countries-drive-the-results-leaving-out-cuba-and-brazil).

---

## Results

### 1. Where the gaps are, and why it matters

141 of the 2,520 cells (5.6%) are imputed. 86 of the 126 subindicators are complete for all 20 countries; these form A-full.

![Missingness map](figures/01_missingness_map.png)

* **By country:** five countries have no gaps (ARG, BRA, CHL, MEX, PER). Cuba has 34 (27% of its row), then Trinidad and Tobago 17,
  Jamaica 15 and Venezuela 14.
* **By dimension:** the gaps sit in FH (84 cells) and IDA (49); governance has only 8. A therefore leans towards governance:
  34 of its 86 subindicators (40%), against 37 of 126 (29%) in I. Of the 37 governance subindicators, 24 are categorical
  (2–3 values, typically whether a strategy, budget or institution exists).

![Imputed cells per country and dimension](figures/01_missing_by_country_dimension.png)

**The gaps are not random.** Countries with more imputed cells score lower on the 86 subindicators that are observed for everyone
(Spearman ρ = −0.79, p < 0.001). The missing information belongs to the lower-scoring countries. A leaves it out; I fills it with values
predicted partly from GDP, population and growth. Neither choice is neutral, which is why both are analysed.

![Level vs missingness](figures/01_level_vs_missing.png)

> English proficiency for Jamaica and Trinidad and Tobago is empty in `bruto` and was set to 100 by hand in `final`.
> It counts as imputed here, so it is absent from A and present in I.

### 2. Redundant subindicators

![Correlation heatmap](figures/02_correlation_heatmap.png)

Correlations are mostly positive: countries that score well on one subindicator tend to score well on others.
**A few subindicators run against the general level** (the blue stripes): researcher productivity (IDA.INV.03),
relative IXP interconnection (FH.INF.25), English proficiency (FH.TAL.04/05), open-source productivity (IDA.IDI.08)
and the share of women AI authors (IDA.INV.06). These are mostly ratios where small or low-output countries score high.
The values were checked against the source data and kept.

![Threshold summary](figures/02_threshold_summary.png)

**At |ρ| ≥ 0.9, 20 subindicators fall into 13 redundant groups**, leaving 106 (I-pruned), 70 of them with no gaps (A-pruned).
Lower thresholds remove much more (91 kept at 0.85, 78 at 0.8). The groups are intuitive:

* GPU memory, capacity and count, with CPU capacity;
* AI adoption in large, medium and small firms (ρ = 1.00, effectively one variable);
* English proficiency overall and for women;
* consistent AI research overall and by women authors;
* AI publications and active AI researchers;
* the yes/no national-strategy topic flags, which collapse into a few groups.

One group crosses dimensions: AI master's programmes (FH.TAL.12) with participation in side tracks (IDA.INV.10).
The full lists are in [`results/pruning/`](results/pruning/).

### 3. Principal components

| configuration | subindicators | PCs above noise | PC1 | PC2 | PC1+PC2 |
|---|---:|---:|---:|---:|---:|
| A-full · level | 86 | 2 | 39.5% | 11.5% | 51.0% |
| A-pruned · level | 70 | 2 | 35.6% | 11.3% | 46.9% |
| I-full · level | 126 | 2 | 39.3% | 10.2% | 49.5% |
| I-pruned · level | 106 | 2 | 37.5% | 10.1% | 47.6% |
| A-full · profile | 86 | 4 | 17.2% | 12.3% | 29.4% |
| I-full · profile | 126 | 4 | 15.5% | 13.0% | 28.4% |

![Scree plot, A-full level](figures/03_A-full_level_scree.png)

**PC1 is each country's overall level.** About 95% of subindicators load positively on it, and its scores correlate 0.997–0.998 with
the country's mean z-score in every configuration. Ordering countries on PC1 is essentially ranking them by their average.
**Only two components stand out from noise**: after PC2, components are indistinguishable from what shuffled data produce with 20 countries.

#### How many components are real? Parallel analysis

**What an eigenvalue measures.** Every subindicator is standardized, so each contributes about one unit of variance; A-full has about 90
in total (86 subindicators, slightly more because of the n − 1 convention). A component's **eigenvalue** is how many subindicators' worth
of that variance it captures. Equivalently, it is the variance of the countries' scores along that axis, or roughly the sum of its squared
loadings. The eigenvalues add up to the total, so eigenvalue / total is the share of variance explained.

**Why a benchmark is needed.** With 20 countries, two unrelated subindicators still correlate at about ±0.23 by chance. With 86–126
subindicators there are thousands of such chance correlations, and PCA lines them up into components that look substantial. The rule
"keep eigenvalues above 1" fails badly here: random-matrix theory puts the largest pure-noise eigenvalue near (1 + √(p/n))², which is
about 9.5 for A-full and 12.3 for I-full. The problem comes from the ratio of subindicators to countries, and it is severe when that ratio is
large, as here.

**Why shuffle.** Parallel analysis builds the "nothing is related" case from the data themselves. Each subindicator's column is shuffled
independently, so its 20 values are reassigned to countries at random. Every column keeps its exact distribution, including skew, ties,
the 0–100 bounds and the categorical 0/50/100 governance flags, but the link between columns, which country is high on what, is destroyed.
The shuffled data differ from the real data in one respect only, so a real component that beats them can only reflect genuine relationships
between subindicators. This permutation version is preferred over Horn's original random-normal benchmark because many columns here are
far from normal.

**Procedure.**

1. Shuffle every column independently, run PCA and record the eigenvalues, sorted.
2. Repeat 1,000 times. For each position (PC1, PC2, …) this gives a distribution of noise eigenvalues: `null_mean` is its average, the
   typical size of that component when nothing is related, and `null_q95` the value 95% of shuffles stay below.
3. Compare each real component with the noise **at the same position**, and keep it while it beats `null_q95`.
4. Stop at the first failure, so only the leading run is kept. At least two components are always used for clustering, so that there is a plane
   to work on; this never had to be applied.

| A-full | level: eigenvalue | level: noise mean | level: noise 95th | profile: eigenvalue | profile: noise 95th |
|---|---:|---:|---:|---:|---:|
| PC1 | 35.8 | 9.2 | 10.1 | 10.5 | 7.5 |
| PC2 | 10.5 | 8.3 | 8.9 | 7.5 | 6.4 |
| PC3 | 6.8 | 7.6 | 8.1 | 6.6 | 5.7 |
| PC4 | 6.0 | 7.0 | 7.4 | 5.5 | 5.1 |

Pure noise alone produces a PC1 of about 9, around 10% of the variance, so a "PC1 explains 10%" would mean nothing here. The real level
PC1 is 3.5 times that. The full tables are in `results/<configuration>_<view>/parallel_analysis.csv`.

**Profile view.** Removing each country's mean takes out about a third of the variance (A-full: 90.5 → 61.3), and leaves every country's
row averaging exactly zero. The null has to obey the same two facts. So the profile matrix is shuffled, and each shuffled matrix is
re-centred per country. Shuffling the raw scores and removing the level afterwards would keep the variance the real profile data have lost,
and would reject nearly every profile component. Four profile components pass, by narrower margins than in the level view.

**Caveats.**

* After a dominant PC1 the test is **conservative**. The real PC1 uses up variance that is then missing from PC3 and later components, while
  the noise components are not reduced the same way. Level-view PC3 and PC4 may hold some signal (I-full: 9.7 and 9.3 against 10.9 and 10.3),
  so "two components" is a cautious count.
* Shuffling treats the 20 countries as interchangeable within each column, which is reasonable here.
* Each loading is a correlation over 20 countries and can move by about ±0.2 by chance, so blocks of subindicators pointing the same way
  are more trustworthy than any single arrow.

![Biplot, A-full level](figures/03_A-full_level_biplot.png)

**PC2 contrasts national AI strategy and institutions with capabilities.** The arrows show the 12 subindicators most associated with the
plane. The strategy topic flags (GOB.VIS) point up; R&D and adoption (consistent research, software developers, digital government) point down.
Cuba is the extreme on the strategy side, followed by El Salvador and the Dominican Republic. Trinidad and Tobago, Paraguay, Panama and Chile
lean to the capabilities side. **Much of this axis is Cuba's own pattern** (strong strategy, weak connectivity): leaving Cuba out
changes PC2 substantially, while leaving Brazil out does not (section 6).

![Mean loading by subdimension, A-full level](figures/03_A-full_level_subdim_loadings.png)

By subdimension, every block loads positively on PC1. On PC2, strategy and institutions (GOB.VIS +0.37) are set against
infrastructure (−0.32), data (−0.35) and talent (−0.24).

The imputed data give the same structure; the sign of PC2 is arbitrary and flips:

![Biplot, I-full level](figures/03_I-full_level_biplot.png)

**Profile view.** With the overall level removed, the variance spreads out (PC1 15–17%, 3–4 components above noise). The main axis is again
strategy against capabilities, here basic connectivity and its affordability: 3G coverage, fixed latency, and the cost of fixed and mobile broadband.
In the real data (A-full) the second axis is **research depth** (consistent AI research), which pulls Brazil, Chile and Uruguay away from the rest.

![Clusters on the profile map, A-full](figures/04_A-full_profile_cluster_map.png)

With the imputed data (I-full), PC1 is the same strategy-versus-connectivity axis, with its sign flipped (strategy now points right).
**PC2 is different.** It sets digital government (IDA.ADO.07) and data subindicators (FH.DAT) against software relevance (IDA.IDI.11),
researcher productivity (IDA.INV.03) and English proficiency (FH.TAL.04, .05). Research depth (IDA.INV.07) moves to PC3.
Cuba stands far out in the strategy/PC2 corner. This is the low PC2 congruence (0.52) reported in section 5: the 40 subindicators
that exist only in I change the second axis of the profile view, while the first axis holds.

![Clusters on the profile map, I-full](figures/04_I-full_profile_cluster_map.png)

### 4. Clusters

| configuration | k chosen | k by gap rule | Ward silhouette | mean Jaccard | sizes |
|---|---:|---:|---:|---:|---|
| A-full · level | 4 | 2 | 0.53 | 0.83 | 8/6/3/3 |
| A-pruned · level | 2 | 2 | 0.52 | 0.95 | 10/10 |
| I-full · level | 2 | 2 | 0.51 | 0.91 | 11/9 |
| I-pruned · level | 2 | 1 | 0.49 | 0.86 | 11/9 |
| A-full · profile | 2 | 1 | 0.24 | 0.66 | 11/9 |
| A-pruned · profile | 2 | 1 | 0.53 | 0.81 | 19/1 |
| I-full · profile | 2 | 1 | 0.20 | 0.62 | 11/9 |
| I-pruned · profile | 2 | 1 | 0.19 | 0.57 | 11/9 |

#### Level view: a robust split by overall level

In all four configurations the countries divide into an **upper half** {ARG, BRA, CHL, COL, CRI, ECU, MEX, PER, URY} and a
**lower half** {BOL, CUB, SLV, GTM, HND, JAM, PRY, TTO, VEN}. k-means agrees with Ward (ARI 0.62–1.00).

![Cluster profiles, I-full level](figures/04_I-full_level_cluster_profiles.png)

The two halves differ on every subdimension at once, as expected from a split driven by PC1. The gap is widest in international
engagement (GOB.VIN), adoption (IDA.ADO), data (FH.DAT) and national strategy (GOB.VIS).

**Borderline countries:** the Dominican Republic (negative silhouette in A-full and I-full; it joins the upper half in both pruned versions)
and Panama (upper half in I-pruned).

#### A finer reading with real data only: four groups

A-full gives its best silhouette at k = 4 (0.53 against 0.50 at k = 2). The margin is small and the gap rule prefers 2, but the four groups are readable:

![Dendrogram, A-full level](figures/04_A-full_level_dendrogram.png)

![Cluster profiles, A-full level](figures/04_A-full_level_cluster_profiles.png)

| cluster | countries | profile | stability (Jaccard) |
|---|---|---|---:|
| 3 · leaders | BRA, CHL, URY | above average everywhere, especially adoption (+1.60), research and infrastructure | 0.92 |
| 2 · upper-middle | ARG, COL, CRI, ECU, MEX, PER | above average and fairly even | 0.83 |
| 1 · lower | BOL, GTM, HND, JAM, PAN, PRY, TTO, VEN | below average everywhere, weakest on national strategy (−0.98) | 0.91 |
| 4 · strategy ahead of capabilities | CUB, SLV, DOM | above average on strategy (GOB.VIS +0.53), below on infrastructure (−0.76) and data | 0.67 |

The strategy group is the **second split** of the dendrogram: it separates from the lower half before the leaders separate from the upper-middle group.
Following the clusters from k = 2 to k = 6 shows the order in which groups split:

![Membership across k, A-full level](figures/04_A-full_level_membership_by_k.png)

The bootstrap shows the leaders, upper-middle and lower groups are solid. The strategy group holds Cuba and El Salvador together,
while the Dominican Republic often moves to the upper-middle group:

![Bootstrap co-membership, A-full level](figures/04_A-full_level_comembership.png)

The group is anchored by Cuba. Without Cuba, the Dominican Republic joins the upper-middle group and El Salvador is left on its own
(section 6).

#### Profile view: a gradient, not clusters

The gap statistic prefers **k = 1** in every profile run, silhouettes are 0.19–0.24 and Jaccard is about 0.6. The k = 2 split still has a
readable content, the same strategy-versus-capabilities contrast as PC2: relatively stronger on strategy
{ARG, BRA, COL, CRI, CUB, ECU, SLV, PER, DOM}, against relatively stronger on capabilities {BOL, CHL, GTM, HND, JAM, MEX, PAN, PRY, TTO, URY, VEN}.
It is best read as a position along a continuum. In A-pruned, Cuba alone separates from everyone else (19/1).

![Cluster profiles, A-full profile](figures/04_A-full_profile_cluster_profiles.png)

### 5. Real vs imputed data, full vs pruned

**What A → I measures.** The 86 subindicators in A have no imputed cells, so they are identical in I. The difference between A and I is the effect of
**adding the 40 subindicators that have gaps**, new variables and their imputed values together.

| comparison | Procrustes disparity | ρ(displacement, imputed cells) | PC1 congruence | PC2 congruence |
|---|---:|---:|---:|---:|
| A-full → I-full · level | 0.035 | −0.23 | 0.998 | 0.949 |
| A-pruned → I-pruned · level | 0.035 | 0.01 | 0.999 | 0.962 |
| A-full → A-pruned · level | 0.029 | 0.03 | 0.996 | 0.940 |
| I-full → I-pruned · level | 0.022 | 0.13 | 0.998 | 0.955 |
| A-full → I-full · profile | 0.224 | 0.14 | 0.857 | 0.521 |
| A-pruned → I-pruned · profile | 0.101 | 0.13 | 0.798 | 0.627 |

Disparity: 0 = identical maps, 1 = unrelated. Congruence: > 0.95 same component, 0.85–0.95 similar, < 0.85 different.

![Procrustes, A-full to I-full level](figures/05_procrustes_A-full_level.png)

* **Level view: imputation barely changes the picture.** The aligned maps are almost the same and the components keep their meaning.
* **How far a country moves does not depend on how much of its row is imputed.** Venezuela and El Salvador move most (about 0.07),
  but Costa Rica, with one imputed cell, moves almost as much. Cuba, with 34 imputed cells, stays at the strategy extreme.

![Displacement vs imputed cells, level view](figures/05_displacement_vs_imputed_level.png)

* **At a common k = 2 the partitions agree:** A-full and I-full are identical (ARI 1.00). The pruned versions differ only on the
  Dominican Republic (both) and Panama (I-pruned). The matrix below compares each run at its own chosen k, so A-full (k = 4) looks less similar than it is.

![ARI between runs](figures/05_ari_between_runs.png)

* **Pruning changes even less** (disparity 0.02–0.03 in the level view).
* **The profile view is more sensitive.** The 40 added subindicators are mostly FH and IDA, so they shift each country's balance between
  strategy and capabilities. Profile clusters were not supported anyway, so these results remain exploratory.

### 6. Do single countries drive the results? Leaving out Cuba and Brazil

Cuba and Brazil are among the countries that most often sit far from all the others, more than 3 standard deviations from the mean.
In A-full this happens on 5 subindicators for Cuba and 4 for Brazil (Uruguay also has 5); in I-full, on 5 for Cuba and 7 for Brazil, the most.
Some of these values reach 4.3 standard deviations, close to the maximum of √19 ≈ 4.36 possible with 20 countries (one country at one end,
the other 19 tied at the other).
Each country was removed **before** standardization, and the other 19 went through the same chain: z-scores, PCA, parallel analysis
and Ward clustering. The reduced run is then compared with the full run on the countries they share. This is done for A-full and I-full,
in both views; bootstrap stability is not recomputed. Code: [`notebooks/06_leave_one_out.ipynb`](notebooks/06_leave_one_out.ipynb);
tables in [`results/leave_one_out/`](results/leave_one_out/).

![Leave one country out: loading congruence](figures/06_loo_congruence.png)

| run | left out | PCs above noise | PC1 congruence | PC2 congruence | PC2 explained | Procrustes disparity | clusters vs all 20 (ARI) |
|---|---|---:|---:|---:|---:|---:|---:|
| A-full · level | none | 2 | — | — | 11.5% | — | — |
| A-full · level | Cuba | 2 | 0.996 | **0.75** | 9.7% | 0.028 | 0.90 |
| A-full · level | Brazil | 2 | 0.997 | 0.997 | 11.9% | 0.001 | 1.00 |
| I-full · level | none | 2 | — | — | 10.2% | — | — |
| I-full · level | Cuba | 2 | 0.996 | **0.54** | 8.4% | 0.081 | 0.79 |
| I-full · level | Brazil | 2 | 0.997 | 0.977 | 10.4% | 0.004 | 1.00 |
| A-full · profile | Cuba | 4 | **0.78** | 0.83 | 12.7% | 0.112 | 0.60 |
| A-full · profile | Brazil | **3** | 0.995 | 0.88 | 12.4% | 0.066 | 0.79 |
| I-full · profile | Cuba | 4 | **0.74** | **0.45** | 11.8% | 0.328 | 1.00 |
| I-full · profile | Brazil | **3** | 0.92 | 0.88 | 12.4% | 0.018 | 0.04 |

Congruence compares the loadings with the full run (> 0.95 the same axis, < 0.85 a different one). ARI compares the clusters at the full
run's k on the 19 shared countries. With all 20 countries, 4 profile components pass in both configurations.

**PC1 does not depend on either country.** Its loadings keep a congruence of 0.996 or more in the level view, and the shared countries'
PC1 scores correlate at 1.000 with the full run. The overall-level factor, and the ranking it implies, is not an outlier effect.

**Brazil has almost no influence,** although it is the most extreme country on several subindicators. Its extremes point the same way as
the common factor: Brazil is a leader on the things leaders are good at, so it does not create a direction of its own. Without Brazil
the level-view clusters are identical (ARI 1.00), and Chile and Uruguay remain the leading group.

**Cuba drives the level-view PC2.** With all 20 countries, PC2 sets strategy (GOB.VIS) against basic connectivity: 3G coverage
(FH.INF.02), fixed latency (FH.INF.05, where Cuba is 4.3 sd below the mean) and broadband affordability (FH.INF.12, .13). Without Cuba:

* **A-full:** the strategy side remains, now led by evaluation mechanisms (GOB.VIS.03) and legal initiatives (GOB.REG.01). The
  connectivity side disappears, and strategy is set against a mix of infrastructure, talent and research (AI publications and researchers,
  share of software developers).
* **I-full:** PC2 becomes a different axis. English proficiency and talent (FH.TAL.04, .05, .14, .15), led by Trinidad and Tobago and
  Jamaica, stand against governance. The English scores of those two countries were assigned by hand (section 1), so this axis
  rests partly on imputed values.

![A-full level without Cuba](figures/06_A-full_level_without_CUB_cluster_map.png)

**The *strategy ahead of capabilities* group is anchored by Cuba.** In A-full at k = 4, the Dominican Republic joins the upper-middle
group and El Salvador is left on its own; the other three groups are unchanged. In I-full at k = 2, only the Dominican Republic changes
side, and it was already the least stable country.

![I-full level without Cuba](figures/06_I-full_level_without_CUB_cluster_map.png)

**Profile view: Cuba shapes even the main axis.** Its own profile, strategy far ahead of connectivity, is extreme enough to define much
of PC1 (congruence 0.74–0.78 without it), and the I-full PC2 becomes a different axis (0.45). Without Brazil one profile component fewer
passes parallel analysis, but research depth (IDA.INV.07) remains an axis through Chile and Uruguay. Profile clusters reshuffle
(ARI as low as 0.04), which is what the gap rule predicted: profiles form a gradient, so any 2-group split of them is arbitrary.

**Reading the earlier results in this light:**

* *PC1 = overall level* and the *upper/lower split* are solid.
* *PC2 = strategy versus capabilities* is real in its strategy side, but its connectivity side is largely Cuba. It is better
  described as one country's pattern than as a dimension that organizes the whole region.
* The *strategy ahead of capabilities* cluster is best read as **Cuba plus two borderline countries** (El Salvador and the Dominican Republic).
* Cuba's pattern is genuine information, and Cuba stays in every analysis. The point is to know which results rest on it.

---

## Repository layout

```
data/raw/            original workbook (unchanged)
data/processed/      codebook, masked and imputed scores, the four configuration matrices
src/ilia_explore/    data.py · pruning.py · pca.py · clustering.py · pipeline.py · influence.py · plots.py
notebooks/           01_data_and_missingness · 02_correlation_pruning · 03_pca · 04_clustering · 05_real_vs_imputed
                     06_leave_one_out
figures/             every figure as PNG, prefixed by notebook number and configuration
results/             tables behind every figure; one folder per configuration and view, plus pruning/, comparisons/ and leave_one_out/
```

The README shows a selection of figures; [`figures/`](figures/) has all 103, including every configuration and view.

## Reproducing

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
cd notebooks
for f in 0*.ipynb; do ../.venv/bin/jupyter nbconvert --to notebook --execute --inplace "$f"; done
```

Notebooks must run in order (each reads what the previous one wrote). All random steps are seeded, so results are identical between runs.
Notebook 04 takes about 4 minutes because of the bootstrap.
