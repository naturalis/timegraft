# Manuscript

A draft preprint describing timegraft. This is a separate activity from the documentation: it describes the method as it stands when the manuscript is submitted, which may differ from the code at any given time.

| File | Content |
| --- | --- |
| `manuscript.src.md` | The text, in Pandoc Markdown with citations as `[@key]`, and every number from the reference run as a placeholder such as `{{n_records}}`. **Edit this file** |
| `manuscript.md` | The text with the numbers filled in: generated, do not edit |
| `manuscript_numbers.py` | Computes the numbers from the reference run into `numbers.tsv` and renders `manuscript.md` |
| `numbers.tsv` | Every number of the results: key, value, and what it is |
| `references.bib` | BibTeX references |

## Numbers

Every number in the results comes from the reference run, `data/iberia/iberia-reference.tar.gz` ([#77](https://github.com/naturalis/timegraft/issues/77)), through `manuscript_numbers.py` ([#138](https://github.com/naturalis/timegraft/issues/138)), so that the text cannot drift from the run again. From the repository root:

```bash
python docs/manuscript/manuscript_numbers.py            # recompute numbers.tsv (about 15 s), then render
python docs/manuscript/manuscript_numbers.py --render   # after editing manuscript.src.md only
python docs/manuscript/manuscript_numbers.py --check    # recompute and compare, change nothing
```

`tests/test_manuscript.py` checks that `manuscript.md` is `manuscript.src.md` rendered with `numbers.tsv`, and that `numbers.tsv` is what the archive gives. The script reads the archive, its input records, the literature crown ages and the run times measured when the run was made (`data/iberia/consistency/benchmark/results_108/gate/runtime.tsv`). The run predates the saturation cap of [#136](https://github.com/naturalis/timegraft/issues/136), so crown age decisions are recomputed with the current code from each genus's provenance; the crown ages are those of the run, and the bounds those of the current code. When a new reference run replaces the archive, rerun the script and read the changed numbers against the text.

The methods also quote a few numbers from tests on an earlier run of the same data (penalised likelihood); these are labelled as such, and their record is `docs/science/results/2026-11-dating.md`.

## Building

With [Pandoc](https://pandoc.org) 2.11 or later:

```bash
cd docs/manuscript
pandoc manuscript.md --citeproc -o manuscript.pdf     # needs a LaTeX engine
pandoc manuscript.md --citeproc -o manuscript.docx    # for co-authors who prefer Word
```

A journal style can be added with `--csl` and a CSL file from the [Zotero style repository](https://www.zotero.org/styles).

## Status

- **Draft**: introduction, methods and results describe the pipeline on `main` and its reference run; the discussion is in outline; figures 1 and 3 and Table 1 are placeholders.
- **Authors**: to be agreed.
- **References**: entries with a `note` starting "Check:" have details that still need verifying against the source.
- **Where it is going**: the manuscript will become part of a consortium paper on dated tree sets for all of BOLD and UNITE ([roadmap](../technical/roadmap.md), part 7).

Open points are marked `[TODO]` in the text.

## Figures

Each figure in `figures/` is drawn by a script next to it. For Figure 2:

```
cd figures
python fig2.py                                    # writes fig2.svg
rsvg-convert -f pdf -o fig2.pdf fig2.svg
rsvg-convert -d 300 -p 300 -o fig2.png fig2.svg
```
