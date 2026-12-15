# How much does Open Tree add to TimeTree? A cheap first estimate

timegraft takes its backbone topology above genus level from the Open Tree of Life synthesis and its ages from TimeTree. TimeTree's authors see Open Tree as largely a taxonomy, with real resolution only in places. If that holds, Open Tree adds little that TimeTree's own tree does not already give, and TimeTree could supply the topology as well. This is an internal review of that question: how complementary the two are, estimated cheaply from data we already have, before any explicit comparison of the two trees.

Two steps, neither of which needs anything from TimeTree beyond the answers already cached:

1. **An upper bound, globally.** TimeTree's tree is the NCBI taxonomy (pruned to its species), refined by its source timetrees; it overrides NCBI only where at least five source trees, 80% of them, agree against it (TimeTree 6 preprint, Methods). So Open Tree can only add to TimeTree where its phylogeny-supported nodes go beyond NCBI. Counting those bounds what Open Tree can add.
2. **What TimeTree actually has, on the Iberian backbone.** Every backbone node carries Open Tree support (`synth_supported_by` in `node_ages.tsv`), and the node check of #108 records, for each TimeTree answer, whether TimeTree dated that clade or a wider or narrower one. Crossing the two with the node's relation to NCBI shows how many of Open Tree's resolutions TimeTree shares.

## Step 1: Open Tree 16.1 against NCBI

`otol_support.py` counts the internal nodes of the annotated synthesis that a source tree supports (`supported_by` with a source other than the taxonomy). A node collapsed by pruning counts as supported if any node in its chain was. Output: `otol_support.txt`.

| Scope | Tips | Internal nodes | Supported by a phylogeny | Resolution from phylogeny alone |
| --- | --- | --- | --- | --- |
| Whole synthesis | 2,385,875 | 339,807 | 139,293 (41%) | 5.8% |
| Induced on tips that are NCBI species | 547,499 | 153,765 | 115,755 (75%) | 21% |
| Same, nodes spanning two or more genera | | 50,329 | 45,067 (90%) | 55% of 81,340 |

"Mostly a taxonomy" is fair for the whole synthesis, but not for the part that overlaps with TimeTree (NCBI species), and least of all above genus level, which is the part timegraft uses.

`otol_vs_ncbi.py` classifies every internal node of the synthesis induced on NCBI species (544,171 tips, one per NCBI id) against the current NCBI taxonomy: **equal** (the same tips as an NCBI taxon), **refines** (compatible with NCBI but not a taxon: it resolves an NCBI polytomy) or **conflict** (incompatible with NCBI). Output: `otol_vs_ncbi.txt`.

| Nodes | Equal | Refines | Conflict | Total |
| --- | --- | --- | --- | --- |
| All, phylogeny-supported | 10,615 | 72,105 | 32,248 | 114,968 |
| All, taxonomy only | 29,914 | 3,125 | 5,253 | 38,292 |
| Above genus, phylogeny-supported | 2,725 | 13,120 | 29,246 | 45,091 |
| Above genus, taxonomy only | 3,706 | 1,297 | 5,142 | 10,145 |

Above genus, about 42,000 of the 45,000 phylogeny-supported nodes go beyond NCBI. That is the upper bound on what Open Tree can add there. The conflict count overstates the number of separate disagreements: one misplaced species or non-monophyletic genus makes every node between it and its taxon conflict, and some conflicts are OTT differing from NCBI rather than phylogeny. "Above genus" means the NCBI common ancestor of the node's tips lies above genus rank.

## Step 2: the Iberian backbone

`iberia_crosstab.py` classifies the 784 internal nodes of the backbone the node check was run on (`../../agefit/`, the build of #108 step 1 with `replace`; its 454 answers join one to one on `n_genera` and `example_genera`) by:
- Open Tree support: `synth_supported_by` > 0;
- relation to NCBI, as in step 1 but with the backbone's genera as tips (NCBI ids from `../../backbone/genera.tsv`, 1,146 of 1,186 genera);
- the node check outcome of `../results_108/node_check.tsv`, or "no age" for the 330 nodes TimeTree was not asked about in that run (all interpolated).

Output: `crosstab.tsv` (per node) and `crosstab.txt`.

| Open Tree | NCBI | match | probed_outside | wider | narrower | unchecked | no age | Total |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| phylogeny | equal | 165 | 0 | 0 | 9 | 0 | 54 | 228 |
| phylogeny | **refines** | 0 | **75** | **36** | 4 | 12 | 82 | 209 |
| phylogeny | **conflict** | 6 | **16** | **49** | 6 | 5 | 38 | 120 |
| phylogeny | no NCBI ids | 2 | 1 | 0 | 0 | 0 | 7 | 10 |
| taxonomy only | equal | 49 | 0 | 1 | 0 | 0 | 105 | 155 |
| taxonomy only | refines | 0 | 2 | 8 | 0 | 1 | 23 | 34 |
| taxonomy only | conflict | 1 | 0 | 5 | 0 | 0 | 16 | 22 |
| taxonomy only | no NCBI ids | 1 | 0 | 0 | 0 | 0 | 5 | 6 |

How to read the node check here (see `../results_108/README.md`): a named answer is an NCBI taxon, so for a node that is not an NCBI taxon only an unnamed answer can show TimeTree has the clade. `probed_outside` is that case: TimeTree's node holds none of up to three genera from just outside the clade, and no coverage probe found a genus of the clade missing, so TimeTree very probably has the clade. `wider` means TimeTree dated a deeper node, so it does not have the clade.

**Open Tree resolutions that go beyond NCBI (329 phylogeny-supported nodes):**
- **Refinements of NCBI (209).** Of the 115 TimeTree answered with a clear outcome, it very probably has 75 (65%) and dated a deeper node for 36 (31%); 4 are narrower. 82 had no TimeTree age and 12 are unchecked.
- **Conflicts with NCBI (120).** Of the 77 with a clear outcome, TimeTree has 22 (29%, `match` or `probed_outside`) and dated a deeper node for 49 (64%), as expected from its rule of keeping NCBI unless the evidence against it is strong. 38 had no TimeTree age.

**So Open Tree is not redundant on this backbone.**
- **At least 85 nodes (11% of 784)** rest on an Open Tree resolution that TimeTree demonstrably lacks (`wider` among refinements and conflicts).
- **At most about 230 nodes (30%)**, if all the refinements and conflicts with no TimeTree age, unchecked or narrower are also absent from TimeTree.
- **Conversely,** about two thirds of Open Tree's checkable refinements are also in TimeTree. Where they agree, Open Tree adds topology but no new information.
- **TimeTree's authors are right about part of it:** 217 nodes (28%) are taxonomy only in Open Tree, most of them (155) identical to NCBI taxa. There Open Tree adds nothing that TimeTree's NCBI backbone does not have.

## Limits

- One region and one taxon set, rich in marine invertebrates, which are poorly covered by both resources. The global numbers of step 1 are only an upper bound.
- The node check was run on the answers of one build. Nodes that build did not ask TimeTree about (330) have no outcome, and they are a large share of the refinements and conflicts.
- `probed_outside` rests on at most three outside probes, which can miss a deeper TimeTree node (the outside probe was validated on named `wider` answers: 31 of 31 decided correctly).
- NCBI is today's (taxdump of 15 December 2026); TimeTree refines a somewhat older release (#108 step 2.1), and OTT 3.7.3 maps to an older one still.

## Reproducing

Inputs not in the repository: the annotated synthesis (`opentree16.1_tree.tgz`) and OTT 3.7.3 from files.opentreeoflife.org, and the NCBI taxdump (`nodes.dmp`, `merged.dmp`) from ftp.ncbi.nlm.nih.gov/pub/taxonomy. From the repository root:

```
python3 -I data/iberia/consistency/benchmark/otol_complementarity/otol_support.py SYNTH_DIR OTT_DIR
python3 -I data/iberia/consistency/benchmark/otol_complementarity/otol_vs_ncbi.py SYNTH_DIR OTT_DIR NCBI_DIR
python3 -I data/iberia/consistency/benchmark/otol_complementarity/iberia_crosstab.py \
    data/iberia/consistency/agefit data/iberia/consistency/backbone/genera.tsv \
    data/iberia/consistency/benchmark/results_108/node_check.tsv NCBI_DIR crosstab.tsv
```

Each takes under half a minute on two cores. They use the standard library only.
