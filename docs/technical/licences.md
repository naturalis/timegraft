# Licences and rights

What timegraft takes from each source, under which terms, and what that means for what the repository and its releases may contain ([#140](https://github.com/naturalis/timegraft/issues/140)). Checked on 4 December 2026 against each source's published terms. This page records what the terms say; it is not legal advice, and where a term's reach is unclear (as for TimeTree's "transformations") that is said rather than resolved.

## Sources

| Source | What timegraft uses | Published terms | What follows for timegraft |
| --- | --- | --- | --- |
| **TimeTree** ([timetree.org](https://timetree.org)) | Node ages for the backbone and crown ages of genera, through its API; cached answers (`data/iberia/timetree_cache.json` and the other caches below) | Data and syntheses are provided openly for personal research and teaching use; requests for other purposes go to info@timetree.org; "Redistribution of TimeTree data and its transformations are not permitted." | Querying TimeTree and building trees for research is within the terms. Publishing cached answers, and releasing trees whose ages derive from them, need TimeTree's permission. Requested; see "TimeTree" below |
| **Open Tree of Life** (synthesis 16.1, OTT 3.7.3) | The topology above genus level; the taxonomy for matching | "Where not limited by pre-existing terms of use, all data are published with a CC0 public domain dedication" ([data rights](https://tree.opentreeoflife.org/about/licenses)) | No restriction. Cite the synthesis and OTT |
| **UNITE** (releases such as 19.02.2025) | ITS reference sequences and species hypotheses | CC BY 4.0 (DataCite record of the release DOI) | Reuse, redistribution and derived works are allowed with attribution. Released ITS trees cite the UNITE release by its DOI |
| **Catalogue of Life** (COL XR, such as COL26.10 XR) | Identifiers and classification for matching across sources | CC BY 4.0, "unless otherwise indicated" | As for UNITE: attribution, with the release DOI |
| **BOLD** (BCDM data packages, such as 02-OCT-2026) | COI records, BINs and taxonomy | CC BY-SA 4.0, as stated on each data package's page (for example [doi.org/10.5883/DP-BOLD_Public.02-Oct-2026](https://doi.org/10.5883/DP-BOLD_Public.02-Oct-2026)); the DataCite records of the packages carry no rights statement | Reuse, redistribution and adapted material are allowed with attribution, but adapted material has to be shared under CC BY-SA 4.0 (or a compatible licence), without further restrictions. Released COI trees, and tables built from BOLD records, are therefore CC BY-SA 4.0. Confirm with the Centre for Biodiversity Genomics (Guelph), through BGE+ Task 5.3, how they see trees built from the packages |

## What the repository holds from TimeTree

These files contain TimeTree answers, or ages taken directly from them:

- `data/iberia/timetree_cache.json`, the cache that lets the Iberian runs be repeated without querying TimeTree;
- `data/iberia/consistency/benchmark/timetree_cache.json.gz`, the cache of the benchmark runs;
- the run archives in `data/iberia/` (`iberia-reference.tar.gz` and the earlier runs): their `backbone/node_ages.tsv` and the provenance tables carry TimeTree's ages next to the fitted ones;
- tables under `data/iberia/consistency/` with `timetree_age` or `timetree_crown` columns, and the numbers in the manuscript that report them.

Files named `timetree` under `data/validation/trees/` (cand21, cand52) are the authors' own dated trees from their deposits, not TimeTree data.

**Decision (Rutger Vos, 4 December 2026):** these files stay where they are while TimeTree is asked specifically for permission to publish them for reproducibility (below). If TimeTree declines, they are removed from the current tree and kept in a non-public Naturalis location, and this page records it. The copies in the git history are not rewritten unless TimeTree asks for that.

## TimeTree

The full TimeTree dataset was requested from info@timetree.org on 23 November 2026, without a reply so far. Sudhir Kumar has been asked as well; he was supportive and is discussing it with Blair Hedges. A narrower request is now being made:

1. to keep publishing the cached TimeTree answers of a run, so that the run can be repeated and checked without querying TimeTree again;
2. to release trees whose node ages are derived from TimeTree answers (fitted, interpolated and bounded, as `docs/technical/provenance.md` describes), with TimeTree cited in each release and in the metadata of every tree, under the licence the trees need: CC BY-SA 4.0 for COI trees (BOLD's ShareAlike condition), CC BY 4.0 for ITS trees.

The answer is recorded in #140 and here. The decision on the fallback is due by 31 January 2027 (Gate 0, [#141](https://github.com/naturalis/timegraft/issues/141), metric 5).

## Licence of what timegraft produces

**Code:** Apache-2.0.

**Trees and tables.** Whether a tree built from barcodes counts as adapted material under a Creative Commons licence is not settled; timegraft takes the cautious reading that it does. Until TimeTree has answered:

- **COI (built from BOLD):** trees and tables are released under **CC BY-SA 4.0**, as BOLD's ShareAlike condition requires, with attribution to BOLD (the data package DOI), the Catalogue of Life and the Open Tree of Life. In `data/iberia/` this covers the outputs that hold no TimeTree data, which were declared CC0 before 4 December 2026; the BOLD input records stay under the package's own licence (also CC BY-SA 4.0), and the TimeTree material there falls under the last bullet.
- **ITS (built from UNITE):** trees and tables are released under **CC BY 4.0**, with attribution to UNITE (the release DOI) and the Catalogue of Life.
- **timegraft's own outputs that hold no source data** (diagnostics, benchmarks on simulated data) stay CC0 1.0.
- Each release names the sources, their versions and DOIs, and their terms ([#154](https://github.com/naturalis/timegraft/issues/154)).
- **TimeTree material** (cached answers, TimeTree's ages, and trees whose ages derive from them) is not offered under any licence until TimeTree has granted permission. The copies in this repository are kept only so that the published runs can be repeated, and may not be redistributed outside it.

**BOLD and TimeTree together.** CC BY-SA 4.0 does not allow further restrictions on adapted material. A COI tree whose ages derive from TimeTree can therefore only be released if TimeTree's permission allows those ages to be shared under CC BY-SA 4.0 as part of the tree. A permission that, for instance, forbids commercial use or further redistribution would not be enough. The request to TimeTree says so.

When TimeTree answers, this section is updated, and with it the README and the release metadata.

## Fallback

Unless TimeTree has granted permission on compatible terms by 31 January 2027, timegraft is released without TimeTree data. This covers no answer, a refusal, and a permission with conditions the trees cannot carry (such as one that is incompatible with CC BY-SA 4.0 for COI trees):

1. **The pipeline, not the trees.** Each release ships the code, the configuration, the provenance format and a build script that queries TimeTree with the user's own requests and caches the answers locally. A user who rebuilds with the same inputs and source versions (the BOLD data package or UNITE release, Open Tree synthesis and OTT, Catalogue of Life release) gets the same tree as the authors, up to changes in TimeTree's answers. A change in any of these can change the result; the provenance records each version and each TimeTree answer, so differences can be traced.
2. **A list of queries, not answers.** The release lists the TimeTree queries a build makes (the identifier sets of `mrca:` keys), so that a rebuild can be checked for completeness without publishing the answers.
3. **Ages from elsewhere where licences allow.** Backbone nodes covered by published timetrees with open licences (CC0 or CC BY) can be dated from those instead, with the rest interpolated as now. The reference trees of `data/validation/` are not used for this, since they are kept for testing (#24). This is a different tree, and would be reported as such.
4. **Repository caches.** The caches and run archives listed above are removed from the current tree.

Shipping dated trees with BOLD and UNITE releases (roadmap, part 2) depends on TimeTree's permission; the fallback keeps the method usable but cannot deliver released trees.
