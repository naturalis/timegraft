# Guide to the BOLD COI research preview

> **Draft.** Text in `<angle brackets>` is filled in at the handover ([#265](https://github.com/naturalis/timegraft/issues/265), [#152](https://github.com/naturalis/timegraft/issues/152)).

For the first users of the preview: how to put your own COI samples on the tree set, what comes out, and how far to trust it.

## What it is

A dated tree of the animal BINs in BOLD (package `BOLD_Public.30-Oct-2026`), and 100 replicates of it that carry the uncertainty the method can express. It is meant for **exploratory analysis**: finding patterns and seeing whether they depend on the weak parts of the tree. It has not been validated against independent phylogenies, so it is not yet a basis for claims about the ages or relationships themselves.

**About 61% of the tips were placed after the tree was built.** These 771,394 of the 1,265,106 BINs have no usable genus name in most cases. They were put next to the most similar BIN, or on the stem of their genus, and never were in a genus tree of their own. Their places and ages are the least certain part of the tree.

| | |
| --- | --- |
| Where | srv-0002, `<folder of the build>`; read only. Now under the account that built it, as `~/data/bold1/repo7/results/bold_coi_1` |
| Made with | timegraft at commit `bcbb78e`; settings and inputs in `manifest.json` in the same folder |
| Analyse with | timegraft at commit `5fa5cd8`, **not** the commit of the build, whose tools stop on a tree this deep. All commands below were tried with it on this build, with [made-up samples](../../data/builds/bold-coi-1/acceptance/README.md#trial-of-the-guide) |
| Size | 1,265,106 of the 1,313,767 BINs: 493,712 in the subtrees of 55,072 genera, 767,388 placed afterwards by similarity and 4,006 on the stem of their genus ([#152](https://github.com/naturalis/timegraft/issues/152#issuecomment-8119474308)) |
| Quality | [checks of the build](../../data/builds/bold-coi-1/acceptance/README.md): all pass, which says that the trees are what their parts say, not that they are accurate; [check of your genera](../science/preview-criteria.md#outcome-of-step-1-conditional-go) |

## What you may use, and take with you

You may use the trees on srv-0002 for the research you came for, and write about it: the diversity values, statistics and figures you compute from your samples are yours to take home and publish, in a thesis chapter for instance (decided by Rutger Vos, 29 December 2026). Cite timegraft and TimeTree.

The tree files themselves, and tables of their ages, are not for passing on or publishing. The ages derive from TimeTree, whose terms do not allow redistribution, and the release of the trees is a separate question that is still open ([licences](licences.md), [#140](https://github.com/naturalis/timegraft/issues/140)).

## Getting started

Log in, and start a session that survives a lost connection:

```bash
ssh <your account>@<server>
tmux new -s preview          # later: tmux attach -t preview; leave it running with Ctrl-b, then d
conda activate timegraft
cd <your checkout of timegraft>
git checkout 5fa5cd8cb98edbddd09200627546700652ff3cff
export PYTHONPATH=src
BUILD=<folder of the build>
MANIFEST=$BUILD/manifest.json
OTOL=<Open Tree files of the build>
RECORDS=<record table of the build>
```

The environment `timegraft` has no R. If `Rscript -e 'library(ape)'` fails, make a second environment once, and add it behind the first in every session:

```bash
conda create -y -n timegraft-r -c conda-forge r-base r-ape
export PATH="$PATH:$(conda info --base)/envs/timegraft-r/bin"
```

Write your results in a folder of your own. Every command below refuses to overwrite earlier results, so give each analysis a new folder.

## Your samples

You need two files, and a third to compare places:

| File | Content |
| --- | --- |
| `asvs.fasta` | One sequence per ASV, in the direction of the gene, primers removed |
| `asv_table.tsv` | `sample`, `asv_id`, `reads`: raw counts, not rarefied |
| `samples.tsv` | `sample`, `site`, `position`, `replicate`, `date`, `marker`, `primers`, `batch` |

[The case-study instructions](../../data/cbma/README.md) show how to make the first two from a table of QIIME 2, DADA2 or Darwin Core. Check them, map them onto the trees and measure:

```bash
python -m timegraft.case_study check mydata --design cbma
python -m timegraft.sample_pd $BUILD --manifest $MANIFEST --asvs mydata/asvs.fasta \
    --asv-table mydata/asv_table.tsv --out results/mydata --threads 4 --trees --modes
python -m timegraft.case_study positions mydata results/mydata
```

**This takes hours.** With 1,114 ASVs in 16 libraries `sample_pd` took about two hours on all 100 replicates, and 10.4 GB of memory. To try something small first, add `--replicates 1-5`, which took 8 minutes. `--threads` hardly shortens it, since only the search of the sequences uses them. `--design cbma` holds the design against that of the stream study; leave it out for other samples.

VPD, Rao's quadratic entropy and Dnn come from an R script that reads the same folder. It needs R with the package `ape`:

```bash
Rscript examples/sample_diversity.R results/mydata
for way in results/mydata/mode_trees/*; do Rscript examples/sample_diversity.R "$way"; done
```

The second line does the same for each of the ways of measuring under point 4 below.

If you have BINs instead of sequences, give `--table` instead of `--asvs` and `--asv-table` ([format](running.md#diversity-of-other-samples)).

## A tree of your own taxa

One BIN, genus or species per line in `taxa.txt`; species also need `--records $RECORDS`:

```bash
python -m timegraft.subtree $BUILD --manifest $MANIFEST --taxa taxa.txt --out results/mytree --allow-missing
```

For 300 BINs that took 9 minutes on all 100 replicates, and 3.4 GB of memory. It gives `point.tre`, `replicates.tre` and `taxa.tsv`, which says what was found. In R, `ape::read.tree("results/mytree/replicates.tre")` reads all replicates. The trees have a root edge, the path to the root of the whole tree, which Faith's PD and UniFrac here include and many programs leave out.

Take a subtree rather than the whole tree where you can. The whole tree is 2,931 levels deep, and programs that read trees by recursion may stop on it. The tools of timegraft are made for this depth and tested on Python 3.10 and 3.12. For other programs, cut out a subtree with the command above, and do not raise Python's recursion limit by hand: too high a limit makes Python crash instead of stopping with an error.

## Before you interpret samples

The genus list gave a *conditional GO* (see below). It says nothing about your samples, so for these step 2 of the [criteria](../science/preview-criteria.md#step-2-the-samples-once-they-are-in) comes first. **Interpret no pattern between samples before it is done.** It judges four measures, each by itself: MPD, Faith's PD, unweighted and weighted UniFrac. An outcome for one says nothing about another.

[`timegraft.robustness`](running.md#do-patterns-survive-without-the-affected-genera) does this. It has run on made-up samples only. It needs all 100 replicates and a complete `samples.tsv`:

```bash
# the genera of all samples, not only those of the first list, and which of them are affected
python -m timegraft.robustness genera mydata results/mydata $BUILD --out results/genera_of_samples.txt
python -m timegraft.genera_check $BUILD --genera results/genera_of_samples.txt --otol $OTOL \
    --manifest $MANIFEST --out results/genera_check
# the tests and the outcome per measure
python -m timegraft.robustness test mydata results/mydata $BUILD --genera-check results/genera_check \
    --out results/robustness
# the same analysis with all taxa and without the affected genera
for t in all without; do
  python -m timegraft.sample_pd $BUILD --manifest $MANIFEST --asvs mydata/asvs.fasta \
      --asv-table results/robustness/asv_table_$t.tsv --out results/mydata_$t --threads 4 --trees --modes
done
```

- **Technical replicates are pooled first.** Libraries with the same site, position, date and `replicate` in `samples.tsv` are one sample. The program does that, also in the two tables it writes. The first run of `sample_pd` above still has a row per library: use it to look at the data, not to compare places.
- **`outcome.tsv` has the outcome per measure.** With a GO you may use all taxa, and state the limits. With a conditional GO, interpret only the results without the affected genera. With a NO-GO, do not interpret that measure: Gate 1b ([#257](https://github.com/naturalis/timegraft/issues/257)) comes first.
- **Show both results in any case**, with all taxa and without the affected genera, because the genus list was no full GO. Compare them on the same replicate, in the two `replicates.tsv.gz`.
- **ASVs without a genus count as not affected.** Those nearest to a BIN without a genus are among them. The program warns how many there are: if they are many, the shares of affected taxa may be underestimated.
- **`--modes` is no substitute.** It leaves out what was placed by similarity, or flattens every genus, and keeps the affected genera.

The last step runs `sample_pd` twice more, so it takes about four hours for samples of the size above. The tests before it take a few minutes.

What stays manual: filling in `samples.tsv`, judging whether the libraries it calls replicates are, and the comparison of the two results beyond the tests of the criteria.

## Reading the results

Look at the files in this order:

1. **`where.tsv`: what do my samples consist of?** An ASV can match a BIN with a known genus, match a BIN that was itself only placed by similarity, be placed by itself, or not be in the tree. The first is the firmest. If these shares differ between places, so may PD, whatever lives there. `positions.tsv` compares them, and shows where libraries came out empty. Its shares describe libraries: do not test with them as if each were a replicate.
2. **`missing.tsv` and `coverage.tsv`: what is left out?** The measures count only what is in the tree.
3. **`diversity.tsv`: the measures.** Report `median`, `lower` and `upper`, which are over the replicates. `point` is the value on the main tree, and can lie above that interval, because the main tree has many stems that are too long (the fourth limit below). `pd_ranks.tsv` says in which share of the replicates one sample has more PD than another.
4. **`modes.tsv`: does the pattern need the weak parts?** The same samples without anything placed by similarity (`grafted`), with every genus as a polytomy, and without a tree. To see how much two of these ways differ, subtract their values on the same replicate, in `modes_replicates.tsv.gz`, and look at the spread of the differences. Whether their intervals overlap does not answer that.

A pattern that stays in all modes is also there without the placed sequences, and without relationships within genera. That does not prove that it is right, or that placement has no part in it: the modes with a tree share the backbone and its ages, and `grafted` leaves out other taxa than it keeps. One that appears only with everything included may come from placed sequences. One that Bray-Curtis shows just as well does not need the tree. Bray-Curtis is here of BINs and ASVs in the tree, not of the ASV table.

## Limits to keep in mind

- **Accuracy is unknown.** No independent tree has been compared yet. That is Gate 2 ([#161](https://github.com/naturalis/timegraft/issues/161)).
- **The 95% intervals are of the model.** They cover the sources of uncertainty that the replicates vary, not errors in the topology of the backbone, wrong names or missing taxa. Against TimeTree ages that were held out they covered 95.4% on the Iberian data and 91.3% over the calibration groups, but only 82.1%, over 14 nodes, when the one very large group is left out. Do not count on 95% for every animal group.
- **Placed sequences are dated too shallow** ([#21](https://github.com/naturalis/timegraft/issues/21)), so they add too little to PD. Compare `all` with `grafted` in `modes.tsv`.
- **Some stems are far too old**, where the Open Tree of Life leaves a node unresolved ([#199](https://github.com/naturalis/timegraft/issues/199)). A sample with such a genus gets too much PD on the main tree. The replicates resolve these nodes at random, and there the stems are shorter: in this build the median replicate stem at such a node is 0.29 of the one in the main tree, and the median genus crown 0.51 (at resolved nodes 1.05 and 1.01). So report PD and ages from the replicates, with their interval, since the main tree shows none of this uncertainty. That does not make the ages of the replicates right: a random resolution is not the true one, and neither set of ages has been validated. Nor does it touch the next two points, which hold in every replicate.
- **Every genus is one clade in the tree**, also where published phylogenies say otherwise ([#151](https://github.com/naturalis/timegraft/issues/151)). All replicates share this.
- **Some ages may belong to another node.** Where TimeTree's tree differs from the Open Tree of Life, its age can be that of an older or younger split than the one it dates here. The build checks for this (`timetree_node_check` in `backbone/node_ages.tsv`), but uses the age anyway. In this build about 28% of the 9,012 TimeTree answers that date a backbone node are flagged, mostly as the age of a wider group. A few flags only say that the age is an outlier among the others, which is no sign of another node ([counts](../../data/builds/bold-coi-1/acceptance/README.md#how-many-timetree-answers-are-flagged-as-dating-another-node)). The flag is a label of a heuristic check: a sign that the age may be of another node, not proof of it, and it does not say how far off the age is. An answer without a flag is no proven match either. Which ages may calibrate which node is set out in the [calibration principle](../science/calibration-principle.md), which this build does not follow yet. The replicates do not cover this error, and crown ages of genera that come from TimeTree are not checked for it.
- **COI saturates.** Relationships and ages within old genera say little.

**Your genera.** Of the 1,834 names in the first list, 1,392 have BINs in genus subtrees. The fourth and fifth points affect 195 of these, with 14.1% of their BINs, in a way that better data could mend. That gives a *conditional GO* by the [criteria](../science/preview-criteria.md) fixed beforehand: show every analysis without these genera as well. `genera.tsv` of the check (`<folder of the check>`) names them. More widely, 73.8% of the BINs of your genera hang from a node that nobody has resolved, or are in a genus that is not one clade. The replicates show how uncertain those stems are, which the main tree does not. They do not correct them.

The full list is in [assumptions and limitations](../science/limitations.md).

## When something looks wrong

Open an issue at [naturalis/timegraft](https://github.com/naturalis/timegraft/issues) with the command, the message and the names of the BINs or ASVs. The repository is public, so leave out unpublished sequences, localities and trees.
