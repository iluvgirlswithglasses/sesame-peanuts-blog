
#import "../components.typ": *

= Methods

== Input data

The inputs of sesame-peanuts are:

- *Transcripts list* $cal(T) = {(bold(x)_i, g_i)}_(i=1)^M$, where $bold(x)_i in bb(R)^2$ is the position (in microns) and $g_i in {1, ..., G}$ is the gene
- *Nuclei segmentation*, a set of polygons
- (Optionally) *membrane segmentation*, another set of polygons

Given this input and the arm's modeling, there are two main groups of unknown variables:
- $sigma, ell, phi, w$ -- kernel representing the arm's reach and its strength by position.
- Gene expression of individual cells.

=== Sources

The two segmentations are first merged into a list of *sources* $c = 1, ..., C$, the candidate cells a transcript can come from. Each source has a cell body $B_c$, and optionally a nucleus $N_c$:

+ Each nucleus is matched to the membrane polygon that covers the largest share of its area, provided that share is at least $50%$.
+ A membrane polygon holding a single nucleus becomes one source, with $B_c$ being the polygon (united with the nucleus).
+ A membrane polygon holding $k > 1$ nuclei is split between them by the Voronoi tessellation of the nuclei centroids. Each part keeps its own nucleus and gives up the others'.
+ A nucleus without a membrane polygon becomes a source whose body is the nucleus dilated by a small margin (about $1.5 thin upright(mu)"m"$).
+ A membrane polygon without a nucleus becomes a nucleus-free source, $N_c = emptyset$.

Without the membrane segmentation, every source falls in case (4). Throughout this chapter, the *kind* of a source (nucleus+cell, nucleus, or cell) refers to this case analysis.

=== Pipeline

#figure(
  table(
    columns: (auto, 1fr),
    align: (left, left),
    stroke: none,
    table.hline(),
    [*Step*], [*What it does*],
    table.hline(stroke: 0.5pt),
    [1. Sources], [Merge segmentations into sources (above).],
    [2. Tiling], [Split the slide into square tiles of $600 thin upright(mu)"m"$, each read with $20 thin upright(mu)"m"$ of context around it.],
    [3. Kernel calibration], [On the tile with the most transcripts, fit the model with the kernel $(sigma, ell, phi, w)$ free.],
    [4. Per tile], [Seed cell types, then fit the expression by EM, with the kernel fixed to step 3.],
    [5. Decision], [Give each transcript to one source, or to background.],
    [6. Merge], [Sum the counts of every source over the tiles into one CELL#sym.times;GENE matrix.],
    table.hline(),
  ),
  caption: [The pipeline of sesame-peanuts.],
) <tab_ch03_pipeline>

The kernel is a property of the chemistry and of the tissue, not of an individual tile, so it is learned once and shared. Everything else -- the expression of each cell, its cell type, and the background -- is fitted per tile. The following sections describe the model (@sec_ch03_model) and then steps 3 to 6 of @tab_ch03_pipeline.

== Cloud model <sec_ch03_model>

=== Spatial factor: the arm's reach

We model the displacement of a transcript from where it was made by a radial kernel with a Gaussian core and an exponential tail:

$
  k(bold(d)) = (1 - phi) underbrace(1 / (2 pi sigma^2) exp(- norm(bold(d))^2 / (2 sigma^2)), G_sigma (bold(d)) "core")
  + phi underbrace(1 / (2 pi ell^2) exp(- norm(bold(d)) / ell), E_ell (bold(d)) "tail")
$ <eq_ch03_kernel>

The core $G_sigma$ accounts for the transcripts sitting right where they were captured, give or take a micron of imaging noise. The tail $E_ell$ accounts for the transcripts spread farther away, which is what the 2D projection of a 3D cell produces. $phi in (0, 1)$ is the share of the tail.

Each source spreads its mass over its nucleus and its body. Let $u^N_c$ and $u^B_c$ be the uniform densities on $N_c$ and $B_c$, i.e. $u^N_c (bold(x)) = bb(1)[bold(x) in N_c] \/ abs(N_c)$. The *footprint* of source $c$ is

$
  u_c = w_c u^N_c + (1 - w_c) u^B_c, quad
  w_c = cases(w & "if" N_c != emptyset, 0 & "otherwise")
$

where $w in (0, 1)$ is the share of a nucleated cell's mRNA found in its nucleus. Finally, the *cloud* of source $c$ is its footprint blurred by the kernel, a probability density over the slide:

$
  f_c (bold(x)) = (u_c * k)(bold(x)) = integral u_c (bold(y)) k(bold(x) - bold(y)) dif bold(y)
$ <eq_ch03_cloud>

$f_c$ is the arm of @fig_ch01_macrophage_arms: it is high on the cell's polygon and decays away from it, at a rate set by $sigma, ell, phi$. The four numbers $(sigma, ell, phi, w)$ are shared by all sources.

=== Expression factor: the arm's strength

Transcripts are modelled as a marked Poisson process over the slide, whose intensity at position $bold(x)$ for gene $g$ is

$
  Lambda(bold(x), g) = underbrace(lambda_0 theta_(0 g), "background") + sum_(c=1)^C underbrace(N_c, "size") dot underbrace(f_c (bold(x)), "reach") dot underbrace(theta_(c g), "expression")
$ <eq_ch03_intensity>

- $N_c$ is the expected number of transcripts of source $c$.
- $bold(theta)_c in Delta^(G-1)$ is the expression profile of source $c$, a distribution over genes.
- $lambda_0$ and $bold(theta)_0$ are the density and the profile of the background: transcripts that belong to no segmented cell (unsegmented cells, free-floating mRNA, mis-called probes).

The pull of source $c$ on a transcript of gene $g$ at $bold(x)$ is $N_c f_c (bold(x)) theta_(c g)$: it is strong when the transcript is near ($f_c$), when the cell is large ($N_c$), and when the cell expresses that gene ($theta_(c g)$). This is the tug of war of the introduction.

A single cell has too few transcripts for $bold(theta)_c$ to be estimated on its own -- tens to a few hundred counts spread over hundreds of genes. So the profiles are tied together through cell types. There are $K$ *components* with profiles $bold(psi)_1, ..., bold(psi)_K$, and each source mixes them with weights $q_(c k)$:

$
  bold(theta)_c tilde "Dirichlet"(alpha bold(mu)_c), quad
  bold(mu)_c = sum_(k=1)^K q_(c k) bold(psi)_k
$ <eq_ch03_prior>

The concentration $alpha$ sets how far a cell is allowed to drift from its type ($alpha -> infinity$ makes each cell exactly its type). Components are grouped into cell types: several components can be sub-states of one type (@sec_ch03_seeding). We write $tau(k)$ for the cell type of component $k$.

=== The weight of a source for a transcript

Each transcript $i$ has a latent source $z_i in {0, 1, ..., C}$, where $0$ means background. Integrating out $N_c$ (under a flat prior with pseudo-count $a$) and $bold(theta)_c$ (under @eq_ch03_prior), the probability that source $c$ produced transcript $i$, given every other transcript's source, is proportional to

$
  w_(i c) = underbrace(f_c (bold(x)_i), "reach") dot underbrace((n_c^(-i) + a), "size") dot underbrace((n_(c g_i)^(-i) + alpha mu_(c g_i)) / (n_c^(-i) + alpha), "expression"),
  quad quad
  w_(i 0) = lambda_0 theta_(0 g_i)
$ <eq_ch03_weight>

where $n_(c g)$ is the number of transcripts of gene $g$ held by source $c$, $n_c = sum_g n_(c g)$, and the superscript $-i$ means "without transcript $i$". The expression factor is the posterior mean of $theta_(c g_i)$: the cell's own counts, shrunk towards its type by $alpha$ pseudo-counts. A macrophage holding many AIF1 transcripts pulls AIF1 strongly; one holding a few stray CAPN8 transcripts barely pulls CAPN8, because its type says macrophages do not make CAPN8.

In practice we only consider the sources within $15 thin upright(mu)"m"$ of a transcript; we write $cal(C)_i$ for this candidate set. Beyond that distance $f_c$ is negligible.

== Expression seeding <sec_ch03_seeding>

EM needs a starting point for the components $bold(psi)_k$. It is taken from the transcripts inside nuclei, which are the least contaminated by neighbours. This step is unsupervised; no marker genes are needed.

+ *Nuclear counts.* $n^"nuc"_(c g)$ is the number of transcripts of gene $g$ inside $N_c$ (inside $B_c$ for nucleus-free sources). Negative-control probes are left out.
+ *Filter.* Keep the sources with $n^"nuc"_c >= 10$.
+ *Cluster.* Embed each kept source by its log-proportions $z_(c g) = log max(n^"nuc"_(c g) \/ n^"nuc"_c, 10^(-4))$, build a $15$-nearest-neighbour graph, and partition it with Leiden (modularity, resolution $1$). Drop the clusters with fewer than $5$ sources.
+ *Profiles.* Each cluster $k$ becomes a component, $psi_(k g) prop sum_(c in k) n^"nuc"_(c g) + beta macron(psi)_g$, where $macron(bold(psi))$ is the profile of all nuclear transcripts and $beta = 10$ pseudo-counts.
+ *Cell types.* Leiden tends to over-split a cell type into several sub-states. So clusters whose profiles are close are grouped into one cell type: average-linkage hierarchical clustering on the Hellinger distance
  $
    H(bold(psi)_k, bold(psi)_(k')) = sqrt(1 - sum_g sqrt(psi_(k g) psi_(k' g)))
  $
  cut at $H = 0.35$. Each resulting group is a cell type $t$, and $tau(k)$ is the group of component $k$.

A source that took part in the clustering is *seeded*: its weights start at $q_(c k) = 1$ for its own cluster, and during EM it may only move among the components of its own cell type, $cal(A)_c = {k : tau(k) = tau(k_c)}$. A source with too few nuclear counts starts with uniform weights and may take any component, $cal(A)_c = {1, ..., K}$. The restriction matters: without it, EM can invent a component for "macrophage + the tumour transcripts it leaked into", and the mixing problem comes back.

If a tile has fewer than $10$ sources passing the filter, there is nothing to seed from, and the tile is fitted on the spatial and size factors alone (the expression factor of @eq_ch03_weight is dropped).

== Expression fitting <sec_ch03_em>

Given the kernel and the seed, we fit the soft assignments $r_(i c) = P(z_i = c)$ by expectation--maximization. The counts in @eq_ch03_weight become expected counts:

$
  n_(c g) = sum_(i : g_i = g) r_(i c), quad
  n_c^(-i) = n_c - r_(i c), quad
  n_(c g_i)^(-i) = n_(c g_i) - r_(i c)
$

*Initialization.* The first responsibilities come from the clouds alone: $r_(i c) prop f_c (bold(x)_i)$, with the background set to $5%$ of the transcripts and a uniform $bold(theta)_0$. The counts $n_(c g)$ are computed from these, and $q, bold(psi)$ from the seed.

*Each iteration* then repeats:

+ *E step.* Compute $w_(i c)$ by @eq_ch03_weight for every $c in cal(C)_i$ and normalize, including the background:
  $
    hat(r)_(i c) = w_(i c) / (w_(i 0) + sum_(c' in cal(C)_i) w_(i c')), quad
    hat(r)_(i 0) = w_(i 0) / (w_(i 0) + sum_(c' in cal(C)_i) w_(i c'))
  $
  To keep the iterations stable, the update is damped: $r <- (1 - delta) r + delta hat(r)$ with $delta = 0.5$.
+ *Counts and background.* Recompute $n_(c g)$ from $r$. The background is re-estimated from the transcripts it holds: $lambda_0 = sum_i r_(i 0) \/ A$, with $A$ the area of the tile, and $theta_(0 g) prop sum_(i : g_i = g) r_(i 0)$.
+ *Cell types.* Update each source's component weights by how well its counts fit each component, under the Dirichlet-multinomial likelihood:
  $
    q_(c k) prop pi_k dot (Gamma(alpha)) / (Gamma(n_c + alpha)) product_g (Gamma(n_(c g) + alpha psi_(k g))) / (Gamma(alpha psi_(k g))) quad "for" k in cal(A)_c, quad
    q_(c k) = 0 "otherwise"
  $
  with $pi_k$ the average of $q_(c k)$ over sources.
+ *Type profiles.* Pool the counts of each component's sources, $psi_(k g) prop sum_c q_(c k) tilde(n)_(c g) + beta macron(psi)_g$. The pooled counts $tilde(n)_(c g)$ are _type-weighted_: a transcript only counts towards a source's type as much as it is believed to come from that type,
  $
    tilde(n)_(c g) = sum_(i : g_i = g) r_(i c) dot m_(i, t(c)), quad
    m_(i, t) = sum_(c' in cal(C)_i : t(c') = t) r_(i c')
  $
  where $t(c)$ is the cell type of source $c$'s main component. A transcript that is half macrophage, half tumour only adds a quarter of a count to the macrophage profile. Without this, the macrophage profile slowly absorbs the tumour transcripts its members partly hold, which in turn makes macrophages pull harder on tumour genes. After weighting, each gene is rescaled so that its total over the components equals its unweighted total, so genes shared by several types are not depleted.

The iterations stop when the mean change of the responsibilities, $1/M sum_i (abs(hat(r)_(i 0) - r_(i 0)) + sum_c abs(hat(r)_(i c) - r_(i c)))$, falls below $2 times 10^(-4)$, or after $30$ iterations.

== Kernel calibration <sec_ch03_kernel>

The kernel parameters are fitted with the same EM, on the tile with the most transcripts, for $100$ iterations. The objective is the leave-one-out pseudo-log-likelihood of the transcripts, which is the normalizer of the E step:

$
  cal(L)(sigma, ell, phi, w) = sum_(i=1)^M log (w_(i 0) + sum_(c in cal(C)_i) w_(i c))
$ <eq_ch03_pseudo>

Only the reach $f_c$ in $w_(i c)$ depends on the kernel; the size and expression factors are held at their current values. Between E steps the parameters are updated one at a time, each by maximizing @eq_ch03_pseudo along that coordinate with a 1-D golden-section search:

- *Shares* $phi$ and $w$: every $5$ iterations, searched in logit space within $plus.minus 2$ of the current value.
- *Scales* $sigma$ and $ell$: every $10$ iterations, searched in log space within $sigma in [0.3, 3] thin upright(mu)"m"$ and $ell in [1, 10] thin upright(mu)"m"$. After the first search, the bracket narrows to a factor of $1.6$ around the current value.

The starting point is $sigma = 1 thin upright(mu)"m"$, $ell = 4 thin upright(mu)"m"$, $phi = 0.3$, $w = 0.3$. The learned values are then fixed for every tile of the slide (step 4 of @tab_ch03_pipeline). Alternatively, a kernel learned on another slide of the same chemistry can be given directly, skipping this step.

== Output data <sec_ch03_output>

=== Decision

EM gives each transcript a distribution over its candidate sources and the background. To produce counts, each transcript goes to exactly one of them. Rather than picking the single most probable source, the transcript first chooses the cell type, then the cell of that type. Let $hat(t)(c) = op("arg max", limits: #true)_t sum_(k : tau(k) = t) q_(c k)$ be the cell type of source $c$. For transcript $i$:

$
  t_i^* = op("arg max", limits: #true)_t s_(i, t), quad
  s_(i, t) = sum_(c in cal(C)_i : hat(t)(c) = t) r_(i c)
$

$
  z_i = cases(
    op("arg max", limits: #true)_(c in cal(C)_i : hat(t)(c) = t_i^*) r_(i c) quad & "if" s_(i, t_i^*) > r_(i 0),
    0 & "otherwise",
  )
$ <eq_ch03_decision>

Choosing the type first keeps two neighbouring tumour cells from splitting a CAPN8 transcript's vote and losing it to a nearby macrophage. Transcripts with $z_i = 0$ are left unassigned.

=== Tiles and the final matrix

Each tile is fitted on its core plus its $20 thin upright(mu)"m"$ context, so cells on a tile border see their whole neighbourhood. But only transcripts inside the core are counted, so every transcript is counted by exactly one tile. A source on a border can collect transcripts from two tiles; its counts are summed over them, and it is kept if its centroid lies in some tile's core. Tiles with fewer than $20$ segmented polygons are not fitted, and their transcripts stay unassigned.

The output is a CELL#sym.times;GENE matrix of raw counts $n_(c g) = abs({i : z_i = c, g_i = g})$, with one row per source. Each row is indexed by the nucleus id (the membrane id for nucleus-free sources), and carries its kind from the source construction and the id of its membrane polygon. Since nucleated sources keep their nucleus id, the matrix can be compared row by row with a nucleus-polygon count matrix: the two differ only in which transcripts each cell receives. The fitted kernel $(sigma, ell, phi, w)$ is reported alongside.

=== Hyperparameters

#figure(
  table(
    columns: (auto, auto, 1fr),
    align: (left, right, left),
    stroke: none,
    table.hline(),
    [*Symbol*], [*Default*], [*Meaning*],
    table.hline(stroke: 0.5pt),
    [$alpha$], [$300$], [How far a cell's profile may drift from its type],
    [$a$], [$1$], [Pseudo-count on a source's size],
    [$beta$], [$10$], [Pseudo-counts smoothing each type profile],
    [--], [$15 thin upright(mu)"m"$], [Candidate radius around a source's footprint],
    [--], [$10$], [Least nuclear counts for a source to seed the types],
    [--], [$5$], [Least sources for a seeded cluster],
    [--], [$1$], [Leiden resolution],
    [--], [$0.35$], [Hellinger distance under which clusters are one type],
    [$delta$], [$0.5$], [Damping of the responsibilities],
    [--], [$100$ / $30$], [EM iterations for calibration / per tile],
    [--], [$600 thin upright(mu)"m"$ / $20 thin upright(mu)"m"$], [Tile side / context around a tile],
    table.hline(),
  ),
  caption: [Default hyperparameters.],
) <tab_ch03_hyperparameters>
