# eFORGE-320K

A Python version of [eFORGE](https://github.com/charlesbreeze/eFORGE) for the Horvath MammalMethyl 320K array. It tests whether a list of mouse probes is enriched at DNase I hypersensitive sites across 197 mouse tissue and cell profiles (mm10).

## Run eFORGE

Use Python 3.10 or later with SQLite. Put one full Illumina probe ID per line in `probes.txt`. At least five probes must remain after filtering.

```sh
python3 mouse/eforge.py probes.txt --reference build/mouse --out results
```

Open `results/results.html` for the ranked results and Manhattan plot PDF. The output also includes `results.tsv`, background counts and a record of filtering and matching in `run.json`.

## Reference files

If you already have the eFORGE-320K reference, point `--reference` to the directory containing `eforge_1.2.db`. To build it locally, place the following files in `inputs/` and run `python3 mouse/build_320.py --inputs inputs` from the repository root. This creates `build/mouse/`.

- Clock Foundation A1 manifest `HorvathMammalMethyl320_A1.csv` and the two v1.3 annotation files `HorvathMammalChip_SpeciesGenomeCoordsUnique_v1.3.csv` and `HorvathMammalChip_SpeciesSourcesTaxonomyAndKeys_v1.3.csv`
- [Illumina Mouse A2 manifest](https://support.illumina.com/downloads/infinium-mouse-methylation-manifest-file.html) saved as `illumina-mouse-manifest.zip`
- [Mouse atlas File S1](https://www.biorxiv.org/content/biorxiv/early/2020/06/28/2020.06.26.172718/DC6/embed/media-6.gz?download=true) saved as `mouse-atlas-mm10.bed.gz`
- [UCSC mm10 genome](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/) files `mm10.2bit` and `mm10.chrom.sizes`, plus [RefSeq](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz) and [islands](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/cpgIslandExt.txt.gz) saved as `mm10.refGene.txt.gz` and `mm10.cpgIslandExt.txt.gz`

## Defaults

Each genomic position counts once. In lexicographic order of mapped probe IDs, eFORGE skips probes within 1,000 bp of a retained probe. Use `--noproxy` to disable this distance filter.

The full reference contains 282,744 unique probe positions. Each of 1,000 background sets matches the retained counts in 21 bins defined by RefSeq gene region and island context. Sampling excludes retained probes and proceeds without replacement within a set. Background probes have no distance filter.

For each profile, eFORGE adds one to the total background hits, divides by the total background probes drawn and rounds to six decimals for a one-sided binomial test. Benjamini–Yekutieli correction is applied across the 197 profiles. Use `--correction BH` for Benjamini–Hochberg or `--help` for other options.
