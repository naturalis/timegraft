# How much does Open Tree add to TimeTree? A cheap first estimate

timegraft takes its backbone topology above genus level from the Open Tree of Life synthesis and its ages from TimeTree. Both resources start from a taxonomic scaffold and resolve it with published trees, so it is a fair question how much of Open Tree's resolution TimeTree's own tree already provides. If most of it, TimeTree could supply the topology as well. This is an internal review of that question: how complementary the two are, estimated cheaply from data we already have, before any explicit comparison of the two trees.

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

Across the whole synthesis, most internal nodes come from the taxonomy alone. That is not so for the part that overlaps with TimeTree (NCBI species), and least of all above genus level, which is the part timegraft uses.

`otol_vs_ncbi.py` classifies every internal node of the synthesis induced on NCBI species (544,171 tips, one per NCBI id; a chain collapsed by pruning is one node, supported if any node in it is) against the current NCBI taxonomy: **equal** (the same tips as an NCBI taxon), **refines** (compatible with NCBI but not a taxon: it resolves an NCBI polytomy) or **conflict** (incompatible with NCBI). Output: `otol_vs_ncbi.txt`.

| Nodes | Equal | Refines | Conflict | Total |
| --- | --- | --- | --- | --- |
| All, phylogeny-supported | 11,027 | 72,143 | 32,321 | 115,491 |
| All, taxonomy only | 29,502 | 3,087 | 5,180 | 37,769 |
| Above genus, phylogeny-supported | 2,773 | 13,133 | 29,315 | 45,221 |
| Above genus, taxonomy only | 3,658 | 1,284 | 5,073 | 10,015 |

Above genus, about 42,400 of the 45,200 phylogeny-supported nodes go beyond NCBI. That is the upper bound on what Open Tree can add there. The conflict count overstates the number of separate disagreements: one misplaced species or non-monophyletic genus makes every node between it and its taxon conflict, and some conflicts are OTT differing from NCBI rather than phylogeny. "Above genus" means the NCBI common ancestor of the node's tips lies above genus rank.

## Step 2: the Iberian backbone

`iberia_crosstab.py` classifies the 784 internal nodes of the backbone the node check was run on (`../../agefit/`, the build of #108 step 1 with `replace`; its 454 answers join one to one on `n_genera` and `example_genera`) by:
- Open Tree support: `synth_supported_by` > 0;
- relation to NCBI, as in step 1 but with the backbone's genera as tips (NCBI ids from `../../backbone/genera.tsv`, 1,146 of 1,186 genera);
- the node check outcome of `../results_108/node_check.tsv`, or "no age" for the 330 nodes TimeTree was not asked about in that run (all interpolated);
- query provenance: a `wider` answer becomes **`wider (enclosing query)`** when an id TimeTree recognised is an NCBI taxon holding backbone genera outside the node (`enclosing_query_ids` in `crosstab.tsv`). Such a query, typically from the `higher_taxa` fallback, forces a wider answer whether or not TimeTree has the clade, so it does not show the clade is absent. 13 answers are affected (for example `n1243` and `n1373`, which query taxon 105389, the MRCA returned). The 11 other `higher_taxa` answers that came back `wider` queried only taxa inside the node and still count.

Output: `crosstab.tsv` (per node) and `crosstab.txt`.

| Open Tree | NCBI | match | probed_outside | wider | wider (enclosing query) | narrower | unchecked | no age | Total |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| phylogeny | equal | 165 | 0 | 0 | 0 | 9 | 0 | 54 | 228 |
| phylogeny | **refines** | 0 | **75** | **36** | 0 | 4 | 12 | 82 | 209 |
| phylogeny | **conflict** | 6 | **16** | **36** | 13 | 6 | 5 | 38 | 120 |
| phylogeny | no NCBI ids | 2 | 1 | 0 | 0 | 0 | 0 | 7 | 10 |
| taxonomy only | equal | 49 | 0 | 1 | 0 | 0 | 0 | 105 | 155 |
| taxonomy only | refines | 0 | 2 | 8 | 0 | 0 | 1 | 23 | 34 |
| taxonomy only | conflict | 1 | 0 | 5 | 0 | 0 | 0 | 16 | 22 |
| taxonomy only | no NCBI ids | 1 | 0 | 0 | 0 | 0 | 0 | 5 | 6 |

How to read the node check here (see `../results_108/README.md`): a named answer is an NCBI taxon, so for a node that is not an NCBI taxon only an unnamed answer can show TimeTree has the clade. `probed_outside` is that case: TimeTree's node holds none of up to three genera from just outside the clade, and no coverage probe found a genus of the clade missing, so TimeTree very probably has the clade. `wider` means TimeTree dated a deeper node, so it does not have the clade.

**Open Tree resolutions that go beyond NCBI (329 phylogeny-supported nodes):**
- **Refinements of NCBI (209).** Of the 115 TimeTree answered with a clear outcome, it very probably has 75 (65%) and dated a deeper node for 36 (31%); 4 are narrower. 82 had no TimeTree age and 12 are unchecked.
- **Conflicts with NCBI (120).** Of the 64 with a clear outcome, TimeTree has 22 (34%, `match` or `probed_outside`) and dated a deeper node for 36 (56%), as expected from its rule of keeping NCBI unless the evidence against it is strong; 6 are narrower. 13 are unresolved because of an enclosing query, and 38 had no TimeTree age.

**So Open Tree is not redundant on this backbone.**
- **At least 72 nodes (9% of 784)** rest on an Open Tree resolution that TimeTree demonstrably lacks (`wider` among refinements and conflicts, excluding enclosing queries).
- **At most about 230 nodes (30%)**, if all the refinements and conflicts with no TimeTree age, an enclosing query, unchecked or narrower are also absent from TimeTree.
- **Conversely,** about two thirds of Open Tree's checkable refinements are also in TimeTree. Where they agree, Open Tree adds topology but no new information.
- **Where Open Tree adds nothing:** 217 nodes (28%) are taxonomy only in Open Tree, most of them (155) identical to NCBI taxa. There Open Tree adds nothing that TimeTree's NCBI backbone does not have.

## Step 3: asking TimeTree again about the open nodes

Step 2 left 150 of the 329 nodes open: 120 TimeTree was never asked about successfully in the run of #108, 17 unchecked, and 13 answered only through an enclosing query. `requery_open.py` asks TimeTree again about each of them, with ids from inside the node only, and checks the answers as the backbone build does (`timegraft.ttcheck`, with outside and coverage probes). Output: `requery.tsv` (per node: old and new outcome, query, ids found, probes); the answers are in `requery_cache.json.gz` (gunzip to `requery_cache.json` to rerun without the network).

**A quirk of TimeTree's MRCA endpoint.** A genus id sent together with other ids can be dropped, and with it that genus's own species: `13675+75033+94948` (*Scomber*, *Pomatomus* and *P. saltatrix*) finds only *Scomber*, while `13675+94948` finds both and `75033+9606` finds *Pomatomus*. timegraft's queries send genus ids alongside their species (`backbone_build._side`), so some of the run's "no answer" nodes come from the query, not from TimeTree's data. `requery_open.py` therefore sends species ids (lowest NCBI ids first, up to 8 genera per child clade and 3 species each, in three disjoint attempts, then 25 genera with one species), and genus ids only for genera without NCBI species. If that does not reach two child clades, it searches every NCBI species of each clade (up to 2,000, in chunks of 40), then each genus id on its own. With the search capped at 400 species, sending genus ids alongside species, as the build does, left 88 nodes without taxa on two sides, and species first left 73; raising the cap to 2,000 found no further species TimeTree recognises.

| Open Tree vs NCBI | Re-asked | has the clade | deeper node | narrower node | no taxa on one side | unchecked |
| --- | --- | --- | --- | --- | --- | --- |
| refines, no answer | 82 | 11 | 17 | 0 | 54 | 0 |
| refines, unchecked | 12 | 4 | 1 | 0 | 2 | 5 |
| conflict, no answer | 38 | 0 | 25 | 0 | 11 | 2 |
| conflict, unchecked | 5 | 0 | 2 | 1 | 0 | 2 |
| conflict, enclosing query | 13 | 0 | 8 | 0 | 4 | 1 |

"No taxa on one side": TimeTree recognises none of the NCBI species (nor genus ids) of one child clade, so it has no data to resolve the node at all (for example *Ophelina* in `n1237`). Two of the conflicts (`n1138`, `n1268`) have a child clade with more than 2,000 NCBI species, none of the 2,000 searched recognised; they are counted as unchecked (`unchecked (search truncated)` in `requery.tsv`), since a species beyond the cut-off could still be in TimeTree.

**All 329 phylogeny-supported Open Tree nodes beyond NCBI**, step 2's settled outcomes with step 3's for the open ones:

| | TimeTree has the clade | lacks it: deeper node | lacks it: narrower node | no taxa on one side | unchecked | Total |
| --- | --- | --- | --- | --- | --- | --- |
| Refines NCBI | 90 | 54 | 4 | 56 | 5 | 209 |
| Conflicts with NCBI | 22 | 71 | 7 | 15 | 5 | 120 |
| **Total** | **112** | **125** | **11** | **71** | **10** | **329** |

**The range of step 2 is closed:**
- **207 of the 784 backbone nodes (26%)** rest on an Open Tree resolution that TimeTree does not provide. For 136 of them TimeTree's tree is resolved differently (a deeper or narrower node); for the other 71 it has no data for one side.
- **Only 10 nodes (1%) stay unchecked,** so the share is 26 to 28%.
- **112 of Open Tree's 329 resolutions beyond NCBI (34%) are also in TimeTree.** Most of these are refinements of NCBI (90), not conflicts with it (22).
- **Conflicts with NCBI:** TimeTree rarely shares them (22 of 120). Where it has data, it mostly keeps the taxonomy or resolves differently (78). These 78 are the nodes an explicit comparison of the two trees would have to decide.

## Limits

- One region and one taxon set, rich in marine invertebrates, which are poorly covered by both resources. The global numbers of step 1 are only an upper bound.
- The node check was run on the answers of one build, and some of its answers come from the `higher_taxa` fallback; those with an enclosing query were left unresolved in step 2 and asked again in step 3.
- Step 3 picks species by NCBI id, not by what TimeTree holds; the exhaustive search covers up to 2,000 species per clade; the two nodes with larger unrecognised clades are counted as unchecked. Step 3's lineages come from today's NCBI taxdump, step 2's from ChecklistBank's NCBI. Nodes that build did not ask TimeTree about (330) have no outcome, and they are a large share of the refinements and conflicts.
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

Each takes under half a minute on two cores and uses the standard library only.

Step 3 (needs network unless `requery_cache.json` is present; about seven minutes):

```
PYTHONPATH=src python3 data/iberia/consistency/benchmark/otol_complementarity/requery_open.py \
    data/iberia/consistency/agefit data/iberia/consistency/backbone/genera.tsv \
    data/iberia/consistency/benchmark/otol_complementarity/crosstab.tsv NCBI_DIR \
    requery_cache.json requery.tsv
```
