# eFORGE-320K

[eFORGE](https://github.com/charlesbreeze/eFORGE) tests whether a list of DNA methylation probes overlaps DNase I hypersensitive sites more often than expected by chance. This Python version supports the [Mammal320K array](https://clockfoundation.org/horvath-mammalian-array/) (HorvathMammalMethylChip320). It compares your probes with matched background sets across 197 mouse tissue and cell profiles (mm10).

## HPC quick start 

The [32 MB download](https://raw.githubusercontent.com/charlesbreeze/eFORGE-320K/main/dist/eFORGE-320K-hpc.tar.gz) includes the code, a liver example with 195 hypomethylated probes and the **prebuilt SQLite database**. You only need Python 3.10 or later with SQLite support. No pip, Conda or database build is required.

Run these commands in a fresh directory on the cluster. Use a compute node for the analysis if your cluster requires it.

```bash
wget https://raw.githubusercontent.com/charlesbreeze/eFORGE-320K/main/dist/eFORGE-320K-hpc.tar.gz
tar -xzf eFORGE-320K-hpc.tar.gz
cd eFORGE-320K
python3 --version
python3 mouse/eforge.py liver_hypomethylated_tDMPs_limma_BH_adjP_lt_1e-30_generated_from_Wanding_Zhou_et_al_Cell_Genomics_2022_GSE184410.txt --out liver_results
```

**Expected result.** Of 195 input probes, all 195 are recognized and unique. The 1 kb filter removes 19 and retains 176 for analysis. The terminal shows timestamped progress. The probe summary, HTML report and `run.json` show every step. Repeated IDs and aliases of the same position count as duplicates. Unknown or excluded rows are counted separately. With the default seed and 1,000 replicates, 14 of 197 profiles pass BY q ≤ 0.05. All 14 are liver profiles (`mLiver`). The leading profile, `mLiver-DS14605`, has 68 overlaps versus 18.336 expected. Open `liver_results/results.html` for the ranked results and Manhattan plot PDF.

The program automatically reads `build/mouse/eforge_1.2.db` (150 MiB unpacked). It stores precomputed overlaps for 282,744 probe positions across all 197 profiles, so you do not need the original DNase files. [SHA-256 checksum](https://raw.githubusercontent.com/charlesbreeze/eFORGE-320K/main/dist/eFORGE-320K-hpc.tar.gz.sha256)

If you cloned the repository, run this from the repository root instead of downloading the package again.

```bash
tar -xzf dist/eFORGE-320K-hpc.tar.gz --strip-components=1 \
  eFORGE-320K/build/mouse/eforge_1.2.db
```

## Liver example

We generated [these liver tissue-specific differentially methylated positions (tDMPs)](liver_hypomethylated_tDMPs_limma_BH_adjP_lt_1e-30_generated_from_Wanding_Zhou_et_al_Cell_Genomics_2022_GSE184410.txt) from [Wanding Zhou et al., *Cell Genomics* (2022)](https://doi.org/10.1016/j.xgen.2022.100144), [GEO GSE184410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184410). The study used the MM285 array. Both mouse eFORGE examples use the same probes, which map to both arrays, and each version tests them against its own full array background. `example.txt` contains the same list for compatibility.

All **195 tDMPs are hypomethylated in liver** relative to each of the other 15 tissues. We included every probe with a tissue-specific **BH-adjusted P < 1e-30**. We chose this cutoff to give a compact example of 100–200 probes before testing DNase I enrichment. The [selection table](liver_tDMPs_selection.tsv) lists probes by adjusted P value and records the direction for each one. We applied no minimum methylation difference.

We analyzed 193 normal postnatal Tissue Biology arrays, including 12 liver arrays. We averaged passing measurements at each position within each array (β between 0 and 1, detection P < 0.05) and required data for at least 80% of arrays in every tissue. When several assay IDs mapped to the same position, we used the first ID in alphabetical order and listed them all in the table.

For each probe, we used limma 3.64.3 to compare liver with each of the other 15 tissues. We took the largest of the 15 one-sided moderated P values and applied Benjamini–Hochberg (BH) correction across all 233,905 eligible probes. These are array-level screening statistics because the metadata do not establish whether tissues came from independent animals.

eFORGE filters nearby probes after selection and applies Benjamini–Yekutieli (BY) correction across the 197 DNase I profiles by default. See `proximity_removed` in `liver_results/run.json` for the 19 probes filtered at runtime. To retain all 195, run `python3 mouse/eforge.py example.txt --noproxy --out liver_unfiltered`.

## Run your own analysis

Put one full Illumina probe ID per line in `probes.txt`. At least five probes must remain after filtering. Choose a new output directory for each run.

```bash
python3 mouse/eforge.py probes.txt --out my_results --correction BY --reps 1000
```

Use `--correction BH` for Benjamini–Hochberg. Each run writes the Manhattan PDF, `results.html`, `results.tsv`, background counts and a filtering and matching summary in `run.json`. Each successful run also prints the citations and saves the full references in `CITATIONS.txt` and `CITATIONS.bib` in the results directory.

For Slurm, submit the same analysis from the eFORGE-320K directory. Adjust resources and account settings for your cluster.

```bash
sbatch --cpus-per-task=1 --mem=4G --time=00:30:00 \
  --wrap="python3 mouse/eforge.py probes.txt --out slurm_results"
```

## Optional reference rebuild

To build a separate database, place the files below in `inputs/` and choose a new output directory. Use `--reference build/rebuilt` when running eFORGE with that database.

```bash
python3 mouse/build_320.py --inputs inputs --out build/rebuilt
```

- Clock Foundation A1 manifest `HorvathMammalMethyl320_A1.csv` and the two v1.3 annotation files `HorvathMammalChip_SpeciesGenomeCoordsUnique_v1.3.csv` and `HorvathMammalChip_SpeciesSourcesTaxonomyAndKeys_v1.3.csv`
- [Illumina Infinium Mouse Methylation BeadChip v1.0 A2 manifest](https://support.illumina.com/downloads/infinium-mouse-methylation-manifest-file.html) saved as `illumina-mouse-manifest.zip`
- [Mouse atlas File S1](https://www.biorxiv.org/content/biorxiv/early/2020/06/28/2020.06.26.172718/DC6/embed/media-6.gz?download=true) saved as `mouse-atlas-mm10.bed.gz`
- [UCSC mm10 genome](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/) files `mm10.2bit` and `mm10.chrom.sizes`, plus [RefSeq](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz) and [islands](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/cpgIslandExt.txt.gz) saved as `mm10.refGene.txt.gz` and `mm10.cpgIslandExt.txt.gz`

## Defaults

Each genomic position counts once. eFORGE skips probes within 1,000 bp of a retained probe. Use `--noproxy` to disable this distance filter.

The full reference contains 282,744 unique probe positions. The default `--sampling perl-v2` follows [human eFORGE v2.0](https://github.com/charlesbreeze/eFORGE/blob/eforge.v2.0/eForge/eForge.pm). In each of 1,000 replicates, every retained probe gets one independent draw from the same RefSeq gene region and island context bin. It cannot draw itself. It can draw another input probe in that bin. Repeated selections of the same control count once per replicate, so a replicate may contain fewer distinct controls than the input. A control can be used again in any later replicate.

The denominator is the sum of the distinct control counts across replicates. `run.json` records all set sizes, duplicate draws, eligible bin sizes and the sampling rule. Probe order is deterministic within each bin. Matching Perl numerically also requires the same seed, target order, bin order and data. A bin with only the probe being matched triggers an error.

For analyses done with the earlier mouse rule, specify `--sampling equal-size`. This excludes all retained probes and draws without replacement within each replicate. It requires enough non-input controls in every used bin. The sampling switch is independent of `--probability-mode`.

For each profile, eFORGE adds one to the total background hits, divides by the denominator above and rounds to six decimals for a one-sided binomial test. Benjamini–Yekutieli correction is applied across the 197 profiles. Use `--correction BH` for Benjamini–Hochberg or `--help` for other options.

## Background bin sizes

Counts are unique probe positions in the full reference, before any run-specific filtering. Shore and shelf form a single matching category.

| RefSeq gene region | Island | Shore + shelf | Open sea | Total |
|:---|---:|---:|---:|---:|
| TSS200 | 6,142 | 4,845 | 7,472 | 18,459 |
| TSS1500 | 5,554 | 12,080 | 7,385 | 25,019 |
| First exon | 7,190 | 3,283 | 8,843 | 19,316 |
| Body | 7,268 | 16,534 | 93,322 | 117,124 |
| 3′ UTR | 162 | 1,029 | 3,209 | 4,400 |
| 5′ UTR | 1,654 | 3,993 | 11,636 | 17,283 |
| Intergenic | 2,101 | 5,430 | 73,612 | 81,143 |
| **Total** | **30,071** | **47,194** | **205,479** | **282,744** |

## Citing eFORGE-320K

If you use eFORGE-320K in your research, please cite the [following works](CITATIONS.bib "BibTeX"):

- Breeze CE, Paul DS, van Dongen J, Butcher LM, Ambrose JC, Barrett JE, Lowe R, Rakyan VK, Iotchkova V, Frontini M, Downes K, Ouwehand WH, Laperle J, Jacques PÉ, Bourque G, Bergmann AK, Siebert R, Vellenga E, Saeed S, Matarese F, Martens JH, Stunnenberg HG, Teschendorff AE, Herrero J, Birney E, Dunham I, Beck S (2016). eFORGE: A Tool for Identifying Cell Type-Specific Signal in Epigenomic Data. Cell Reports 17(8):2137-2150. doi: 10.1016/j.celrep.2016.10.059 http://dx.doi.org/10.1016/j.celrep.2016.10.059

- Breeze CE, Reynolds AP, van Dongen J, Dunham I, Lazar J, Neph S, Vierstra J, Bourque G, Teschendorff AE, Stamatoyannopoulos JA, Beck S (2019). eFORGE v2.0: updated analysis of cell type-specific signal in epigenomic data. Bioinformatics doi: 10.1093/bioinformatics/btz456 https://doi.org/10.1093/bioinformatics/btz456

- Breeze, CE (2022). Cell Type-Specific Signal Analysis in Epigenome-Wide Association Studies. in Epigenome-Wide Association Studies: Methods and Protocols (ed. Guan, W.) 57-71 (Springer US). doi:10.1007/978-1-0716-1994-0_5 (bioRxiv preprint available at doi:10.1101/2021.05.21.445209) https://www.biorxiv.org/content/10.1101/2021.05.21.445209v1

- Breeze CE, Lazar J, Mercer T, Halow J, Washington I, Lee K, Ibarrientos S, Castillo A, Neri F, Haugen E, Rynes E, Reynolds A, Bates D, Diegel M, Dunn D, Kaul R, Sandstrom R, Meuleman W, Bender MA, Groudine M, Stamatoyannopoulos JA (2020). Atlas and developmental dynamics of mouse DNase I hypersensitive sites. bioRxiv, version 3. doi: 10.1101/2020.06.26.172718 https://www.biorxiv.org/content/10.1101/2020.06.26.172718v3

**[Download all references in BibTeX format](https://cdn.jsdelivr.net/gh/charlesbreeze/eFORGE-320K@main/CITATIONS.bib)**
