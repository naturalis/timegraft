# How timegraft works

This page explains the method without code. For settings and commands, see the [technical documentation](../technical/configuration.md).

## The problem in one paragraph

Metabarcoding tells us which organisms are in a sample. To measure how much evolutionary history a sample holds, or how different two samples are, we need a tree that connects those organisms and whose branch lengths mean something, ideally time. DNA barcodes are short (about 650 bases for COI, a few hundred for ITS). They are good at telling close relatives apart, but they lose track of how far apart distant groups are: after enough time, mutations pile up on the same positions and the differences stop growing (saturation). Older approaches tried to build the whole tree from barcodes anyway, and failed at the deep end.

## The idea: let each source do what it is good at

```mermaid
flowchart LR
    subgraph external["Published knowledge"]
        otol["Open Tree of Life:<br/>how genera are related"]
        timetree["TimeTree:<br/>when lineages split"]
    end
    subgraph barcodes["Barcode libraries"]
        bold["BOLD (COI) or UNITE (ITS):<br/>reference sequences, grouped<br/>into BINs or species hypotheses"]
    end
    otol --> backbone["Dated backbone:<br/>one tip per genus,<br/>ages in millions of years"]
    timetree --> backbone
    bold --> genus["Within each genus:<br/>a small dated tree<br/>of its BINs"]
    backbone --> graft["Graft each genus tree<br/>onto its tip in the backbone"]
    genus --> graft
    graft --> tree["One dated tree with<br/>a BIN at every tip"]
```

- **Above genus level**, the tree comes from published knowledge: the branching order from the Open Tree of Life, which synthesises thousands of published phylogenies, and the ages of the branching points from TimeTree, which synthesises published divergence times.
- **Within each genus**, the barcodes decide: which BINs are most closely related, and how long ago they split. This is the range in which barcodes are reliable.
- **Grafting** joins the two: each genus tip in the backbone is replaced by the genus's own small tree.

Because everything is expressed in millions of years, the pieces fit together without any rescaling, and a tree for COI and a tree for ITS measure diversity in the same unit. They do not cut the tree of life into the same pieces, though: a BIN and a fungal species hypothesis are delimited differently, so diversity values from the two markers are best compared as patterns, not as numbers ([limitations](limitations.md#comparing-pd-across-markers)).

## Step 1: reference units

Barcode libraries hold many sequences per species. BOLD groups them into BINs, clusters that correspond roughly to species; UNITE does the same for fungi with species hypotheses. timegraft keeps one representative sequence per BIN (the one most similar to the others), after removing sequences that are too short, too ambiguous, or that cannot be read as a protein-coding gene. Each BIN is assigned to the genus that most of its records are identified as.

Some BINs do not fit the genus they are assigned to: the records were misidentified, the sample was contaminated, or the genus is not a natural group. Because the differences between the BINs of a genus set how old the genus is taken to be (step 3), one such BIN can make a genus look much older than it is. Every BIN is therefore compared with every other, and a BIN is set aside when it is clearly more similar to a BIN of another genus than to any of its own genus, or when it is unlike all the others of its genus. A set-aside BIN is not thrown away: it is attached to the tree next to its closest relative, or, if it resembles nothing, on the branch leading to its own genus, so that it still counts in diversity but no longer sets the age of the genus. Every decision is written down with its reason. For COI, each BIN is also compared codon by codon with its closest relative: when most of the differences change the protein, the BIN may be a nuclear copy of the gene (a NUMT) or a poor sequence. Such BINs are flagged, but by default not set aside.

## Step 2: the dated backbone

The backbone is a tree of genera with known ages:

1. All genera in the data are looked up in the Open Tree of Life, which gives how they are related. Their names are also looked up in the Catalogue of Life, which links each genus to the identifiers that TimeTree and the Open Tree of Life use; where the Open Tree of Life holds several identifiers for a genus, or none, the Catalogue's decides which one TimeTree is asked about.
2. A genus that is not a branching point of the Open Tree of Life is put at the smallest clade that holds most of its species, rather than at the common ancestor of all of them, so that one misplaced species cannot drag the genus deep into the tree.
3. Each genus's place is checked in three independent ways: does the Open Tree of Life put it in the same class and phylum as the Catalogue of Life (or its own records) does; do the identifiers attached to it all point to the same kind of animal; and are its closest barcodes in the same phylum as its neighbours in the tree. When two of the three fail, or the first alone finds a different class or phylum, the genus is moved to its family before anything is dated. This is how the gastropod *Onchidella*, which the Open Tree of Life had merged with a sea urchin of the same name, ends up among the molluscs. When only one check fails otherwise (the lineage check below class level, or one of the other two), the genus is listed for review.
4. For each branching point, TimeTree is asked when the lineages on either side split. TimeTree does not know every genus, so it is also asked about species within the genera and, as a last resort, about the families or orders they belong to.
5. TimeTree's ages do not always agree with each other: a branching point can come out older than the one above it. All ages are therefore fitted together, each weighted by how much evidence stands behind it (how many studies, how wide their range), under the rule that ages decrease towards the present. An age far from what the rest of the tree supports counts for less, and is reported. Where the conflict is large, TimeTree is asked again with other species, and the two answers are compared and recorded.

   TimeTree's own tree sometimes differs from the Open Tree of Life, and then its answer can date another branching point than the one asked about. Such an age may only serve as a limit, or not at all ([principle](calibration-principle.md)). The pipeline does not follow this yet: it records the mismatch, but still uses the age.
6. Branching points that TimeTree cannot date are placed between the nearest dated points above and below by a pure-birth model: the more genera a clade holds in the Open Tree of Life, the older its expected age. The count includes genera that are not in the data, so the age of a clade does not depend on which other genera happen to be sampled ([results](results/2026-11-interpolation.md)). When those counts are not available, the points are spread evenly instead.

Each genus in the backbone then has a **stem age**: when it split from its closest relatives. Every age in the backbone can be traced to its source: the TimeTree answer and the studies behind it, the fit, or the interpolation.

How much these steps change, and how well they hold up against injected errors and noise in TimeTree, was measured on the Iberian run before they became the default ([benchmark](../../data/iberia/consistency/benchmark/REPORT.md)).

**In a tree set** ([#143](https://github.com/naturalis/timegraft/issues/143)), the backbone is not one tree but many, each drawn from the uncertainty of steps 5 and 6 and of the Open Tree of Life's unresolved branching points. Three sources can be switched on separately, so that their share of the spread in the results can be read off:

- **TimeTree's ages.** TimeTree gives two times for most branching points: its summary of the studies, and a time adjusted so that its own tree runs forwards in time. Where they differ, each replicate picks one: mostly the summary when the two are close, more and more often the adjusted time the further apart they are, and either as often at a factor 1.5, where the single tree switches to the adjusted time. It then draws an age around the chosen time, as far off as the evidence behind it allows, and fits all ages together again as in step 5.
- **Interpolated ages.** Each branching point TimeTree cannot date gets an age around its pure-birth position, about as far off as interpolation was found to be on ages TimeTree does give (a typical error of a factor 1.3), and always between the points above and below it.
- **Unresolved branching points.** Where the Open Tree of Life does not say in which order three or more lineages split, each replicate resolves them at random, every order of splitting as likely as under a pure-birth model. The new branching points are dated as in step 6, by the number of genera they hold; every other age stays as it was.

Every value drawn is recorded, and with all three switched off every replicate is the single tree. How wide the first two spreads are is set by a test ([#145](https://github.com/naturalis/timegraft/issues/145)): hide half of TimeTree's ages, draw the tree from the other half, and see how often the hidden ages fall within the range the drawn trees predict for them. As TimeTree's ages are estimates themselves, that range allows for their own error as well as for the spread of the drawn trees. With the settings chosen, 94% of the hidden ages fall within the 95% range. That needed TimeTree's own intervals to be widened by three quarters: they treat the studies behind an age as independent, while studies often share data and calibrations.

## Step 3: a small tree per genus

```mermaid
flowchart TB
    bins["The genus's BINs<br/>+ ten BINs from<br/>the closest related genera"] --> align["Line up the barcodes<br/>codon by codon"]
    align --> tree["Build the tree: maximum<br/>likelihood, or for very large<br/>genera by joining the most<br/>similar step by step"]
    tree --> root["Find the root:<br/>where the related genera<br/>attach"]
    root --> drop["Remove the related genera"]
    drop --> crown["How old is the genus?<br/>(crown age, see below)"]
    crown --> date["Stretch the tree so its<br/>root sits at that age and<br/>all tips at the present"]
```

The barcodes are lined up codon by codon, so that gaps never split a codon, and the overhangs of the few records that cover the whole gene rather than the barcode are cut off. Genera of up to 100 sequences then get a maximum-likelihood tree, with a choice of substitution model and a hundred bootstrap trees that tree sets can draw from; larger genera are joined step by step on barcode distances, as are all genera when the tree is built from fungal ITS. The lengths of the branches are always measured as barcode distances, the scale on which the crown ages below were set ([#148](https://github.com/naturalis/timegraft/issues/148)).

**Fungi (ITS)** are handled in the same frame with three differences ([#113](https://github.com/naturalis/timegraft/issues/113)). The ITS region is first cut out of each UNITE record (ITS2 by default, to match the stretch metabarcoding primers cover), and records that look stitched together from two templates are rejected. ITS cannot be lined up across distant fungi, so within a genus the sequences are compared by the short words they share (k-mers of eight bases) rather than base by base. And ITS has no rate of change that holds across fungi, so the barcodes give no minimum age: a genus's crown is TimeTree's age where there is a usable one, and otherwise half the age of its stem. In the first fungal run, all of Boletales from UNITE, that was the case for nine in ten genera, so fungal crown ages rest mostly on the backbone ([run](../../data/boletales/README.md)).

A genus and its relatives are rarely separated perfectly by barcodes: a few BINs of the genus may fall among the related genera, or the other way round. The root is therefore put where the fewest BINs are on the wrong side; BINs of the genus that end up among the relatives stay in the tree as its earliest branches and are listed in the provenance, as some of them will be misidentified. When several places are equally good, the one that makes the genus tree most clock-like decides (minimal ancestor deviation, which is also used when there are no relatives to root with). Because the root is often uncertain, the provenance also says, per genus, how many other places are nearly as good, and how much the crown age and the genus's PD would change if the root were put there or if the genus's BINs among the relatives were left out. It also lists BINs that are much further from the root than the rest of their genus (a long branch can stretch the crown age); by default they are only listed.

The **crown age** is when the living members of the genus last shared an ancestor. Barcodes alone cannot give it. They say how much the BINs of a genus differ, and that difference stops growing after a while (saturation), also within genera: in half of the Iberian genera, the two most different BINs of the genus differ as much as the genus differs from its relatives. What the sources can give is a range:

```mermaid
flowchart LR
    q{"Crown age in the<br/>literature table?"} -->|"yes"| use1["use it"]
    q -->|"no"| low["at least: how much the BINs<br/>differ, at the rate of change<br/>measured on young splits"]
    q -->|"no"| up["at most: 90% of the stem age,<br/>and TimeTree's age for the genus"]
    low --> pick["choose within the range:<br/>TimeTree's age if it has a<br/>plausible one, otherwise<br/>the midpoint"]
    up --> pick
```

- **The barcodes give a minimum.** Dividing the difference between BINs by the rate at which COI changes over a few million years gives the age the genus must at least have. Saturation hides older change, so the true age can be much higher but not lower.
- **TimeTree's age for a genus is a maximum, and where it is below the stem and plausible, the answer.** TimeTree combines the dated trees published for a group, which is the best information there is. timegraft asks it for the common ancestor of the species of the genus that are in the data (or, where too few are, of all species it knows under the genus name). For a natural group that is about right; for a genus that is not a natural group it can span a much older split, hundreds of millions of years. It is therefore never allowed to raise a crown age above the stem age. Below that it is used as the crown age, unless the barcodes cannot account for it: a genus would have to change more than ten times more slowly than the rate, allowing for saturation, to be that old with so little difference between its BINs. Such an age only limits the range from above. An age far younger than the barcodes allow (TimeTree knew too few of the species asked about) is not used at all.
- **Where TimeTree has no age, the crown age is the middle of the range.** For about three quarters of genera TimeTree has no usable age. Their crown age is then the midpoint of the range on a logarithmic scale, between the barcode minimum and 90% of the stem age. Tested against the genera TimeTree does date, this midpoint was within a factor of two for three quarters of them; the barcode minimum for only a quarter.
- **The range is kept.** Both limits are recorded for every genus, and diversity is also computed with every genus at its minimum and at its maximum, so that the effect of this uncertainty on a result can be read off.
- **Limits rather than cut-offs, with one test.** An earlier version used TimeTree's age outright unless it was more than three times the barcode estimate, so a small change in the data could move a crown age by a factor of three. Now the age moves smoothly between its limits as the data change. The plausibility test above is the one place where a threshold remains: it is set wide (a factor of ten in rate), and applies only where the barcodes and TimeTree are far apart.

Below the crown, the tree is stretched so that its root sits at the crown age and all tips at the present, assuming that the BINs of a genus change at about the same rate (mean path length, or LSD2). Methods that let the rate vary over the tree (penalised likelihood) were tested and are available, but are not the default: within a genus they gave nearly the same branch lengths, and they cannot estimate the crown age itself. The [dating results](results/2026-11-dating.md) give the evidence.

**In a tree set** ([#144](https://github.com/naturalis/timegraft/issues/144)), each genus is redrawn in every replicate. Its crown age is always worked out again as above, under the stem age that replicate's backbone gives the genus, so a younger stem also lowers the most a crown can be. Three sources can then be switched on:

- **Crown ages.** Where the crown age is the middle of the range, a replicate takes any age in that range, so that the single tree's age is the median: by default with the likelihood falling off from the barcode minimum, as BEAST users often assume for a calibration with a firm minimum, which fits where TimeTree's ages for genera fall better than taking every factor of the range as equally likely (still available). Where it is TimeTree's age, a replicate takes an age around it, never above 90% of the stem.
- **Roots.** Where other places for the root are nearly as good, a replicate takes one of them or the chosen one, each as likely, and works out the crown age from that tree.
- **The rate of COI.** Every replicate takes one rate for all genera, from about 1.2% to 4.4% difference per million years, the range of published rates for arthropods (the 2.3% used for the single tree in the middle). A faster rate makes every barcode minimum younger at once, which is how an error in the rate would act on real data.

The tree below the crown keeps its shape and is stretched or shrunk to the age drawn. Trees from bootstraps (instead of the one tree per genus) come with [#149](https://github.com/naturalis/timegraft/issues/149).

## Step 4: grafting

```mermaid
flowchart LR
    subgraph before["Backbone"]
        p1(("split at<br/>S million<br/>years ago")) --- g["genus"]
        p1 --- s["sister genus"]
    end
    subgraph after["After grafting"]
        p2(("split at S")) ---|"stem: S minus C"| c(("crown at C"))
        c --- b1["BIN 1"]
        c --- b2["BIN 2"]
        c --- b3["BIN 3"]
        p2 --- s2["sister genus"]
    end
    before ==> after
```

The genus tip is replaced by a stem of length S − C (stem age minus crown age), followed by the genus tree, whose tips all end at the present. Every genus is handled independently, so the work runs in parallel and scales to tens of thousands of BINs.

## Step 5: samples

```mermaid
flowchart TB
    asv["A sequence from a sample"] --> search["Compare with all<br/>reference sequences"]
    search --> m{"How similar is<br/>the best match?"}
    m -->|"97% or more"| bin["It is that BIN"]
    m -->|"80 to 97%"| place["Add it to the tree<br/>next to its closest BIN,<br/>as far back in time as<br/>the difference suggests"]
    m -->|"below 80%"| out["Leave it out<br/>(reported)"]
    bin --> div["Diversity of the sample"]
    place --> div
```

With every sequence of a sample on the tree, diversity follows directly:

- **Faith's phylogenetic diversity**: the total length of the branches that connect a sample's organisms, in millions of years of evolutionary history.
- **Mean pairwise distance**: how long ago, on average, two organisms in the sample shared an ancestor.
- **UniFrac and PhyloSor**: how much of their branch length two samples share.

## Step 6: checking where barcodes stop being reliable

The method relies on barcodes being informative within genera. That can be checked: take pairs of BINs at increasing taxonomic distance (same genus, same family, same order), compare their barcode difference with their distance in a trusted tree built from other data, and see where the barcode difference stops growing. This is built into timegraft as a validation step, and it is the subject of planned work per animal phylum.

## What comes out

A dated tree with a BIN (or species hypothesis) at every tip, diversity values per sample and per pair of samples, and tables that record, for every genus and every branching point, where its age came from: TimeTree, a family-level stand-in, interpolation, the barcodes with the rate that was used and any limit that was applied, or a literature value. That record matters, because the ages are only as good as their sources; see [assumptions and limitations](limitations.md).

## What changes next

The steps above describe the pipeline as it runs now, on one region and one tree per run. The [roadmap](../technical/roadmap.md) takes it to dated tree sets for all of BOLD and UNITE. Step by step, what changes and where it is tracked:

| Step | What changes | Where |
| --- | --- | --- |
| 1. Reference units | All of BOLD (about a million BINs) and all of UNITE, with a quality report per release and feedback of errors to the sources | [#152](https://github.com/naturalis/timegraft/issues/152), [#155](https://github.com/naturalis/timegraft/issues/155), [#153](https://github.com/naturalis/timegraft/issues/153) |
| 2. Dated backbone | TimeTree's own tree matched node by node instead of queried; per-class thresholds from groups set aside for calibration; every age drawn from its uncertainty in a tree set | [#118](https://github.com/naturalis/timegraft/issues/118), [#123](https://github.com/naturalis/timegraft/issues/123), [#83](https://github.com/naturalis/timegraft/issues/83), [#143](https://github.com/naturalis/timegraft/issues/143) |
| 3. A small tree per genus | Maximum-likelihood trees under the best-fit model where sequences align, k-mers otherwise, chosen per genus; bootstrap trees, roots and crown ages sampled; genera that are not natural groups split | [#148](https://github.com/naturalis/timegraft/issues/148), [#149](https://github.com/naturalis/timegraft/issues/149), [#144](https://github.com/naturalis/timegraft/issues/144), [#151](https://github.com/naturalis/timegraft/issues/151) |
| 4. Grafting | About 100 trees per release instead of one, stored by parts and assembled on request | [#142](https://github.com/naturalis/timegraft/issues/142) |
| 5. Samples | Sequences grafted on the tree's own time scale, and above genus level when no genus matches; PD with intervals; subtrees for a list of taxa | [#21](https://github.com/naturalis/timegraft/issues/21), [#164](https://github.com/naturalis/timegraft/issues/164), [#146](https://github.com/naturalis/timegraft/issues/146), [#163](https://github.com/naturalis/timegraft/issues/163) |
| 6. Checking | Scores against fresh, independent published trees, including whether the intervals contain their ages, and against a tree with BINs as polytomies | [#132](https://github.com/naturalis/timegraft/issues/132) |

How we will know the method is good enough is set out under "How we will know we are there" in the [roadmap](../technical/roadmap.md#how-we-will-know-we-are-there).

