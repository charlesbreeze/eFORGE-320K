"""Build the mouse Mammal320 A1 reference. See README.md for files and commands."""

from pathlib import Path
import tempfile
import argparse, collections, csv, gzip, datetime
from genome import TwoBit
import reference_core as core

CANON = {"chr" + str(c) for c in range(1, 20)} | {"chrX", "chrY"}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--inputs",
        type=Path,
        required=True,
        help="Directory containing the reference files listed in the README",
    )
    ap.add_argument(
        "--out", type=Path, default=Path("build/mouse"), help="New reference directory"
    )
    ap.add_argument(
        "--perl", help="Optional Perl executable to export a Storable copy of the bins"
    )
    args = ap.parse_args()
    out = args.out
    require(not out.exists(), "Use a new build directory")
    args.a1 = args.inputs / "HorvathMammalMethyl320_A1.csv"
    args.coords = args.inputs / "HorvathMammalChip_SpeciesGenomeCoordsUnique_v1.3.csv"
    args.taxonomy = (
        args.inputs / "HorvathMammalChip_SpeciesSourcesTaxonomyAndKeys_v1.3.csv"
    )
    args.islands = args.inputs / "mm10.cpgIslandExt.txt.gz"
    args.genome = args.inputs / "mm10.2bit"
    source = dict(
        manifest=args.inputs / "illumina-mouse-manifest.zip",
        atlas=args.inputs / "mouse-atlas-mm10.bed.gz",
        refgene=args.inputs / "mm10.refGene.txt.gz",
        chrom_sizes=args.inputs / "mm10.chrom.sizes",
        mammal320=args.a1,
        unique_mouse=args.coords,
        taxonomy=args.taxonomy,
        cgi=args.islands,
        genome=args.genome,
    )
    missing = [f.name for f in source.values() if not f.is_file()]
    if missing:
        ap.error("Missing inputs: " + ", ".join(missing))
    core.SOURCES.update(
        mammal320="HorvathMammalMethyl320_A1.csv (2021-10-05)",
        unique_mouse="HorvathMammalChip_SpeciesGenomeCoordsUnique_v1.3.csv, MusMusculus",
        taxonomy="HorvathMammalChip_SpeciesSourcesTaxonomyAndKeys_v1.3.csv",
        cgi="https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/cpgIslandExt.txt.gz",
        genome="https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.2bit",
    )
    sizes = {
        s.split()[0]: int(s.split()[1])
        for s in source["chrom_sizes"].read_text().splitlines()
        if s.strip()
    }
    with args.taxonomy.open(encoding="utf-8-sig", errors="replace") as f:
        records = [
            r for r in csv.DictReader(f) if r["SpeciesLatinName"] == "MusMusculus"
        ]
        require(
            len(records) == 1
            and records[0]["GenomeVersion"] == "38"
            and records[0]["NCBI_Taxid"] == "10090",
            "Expected GRCm38 mouse coordinates",
        )
    with args.coords.open(encoding="utf-8-sig") as f:
        lines = csv.reader(f)
        idx = next(lines).index("MusMusculus")
        unique = {}
        for r in lines:
            require(r[0] not in unique, "Nonunique coordinate key")
            if r[idx]:
                chrom, bp = r[idx].split(":")
                unique[r[0]] = ("chr" + chrom.removeprefix("chr"), int(bp))
    genome = TwoBit(args.genome)
    require(
        all(sizes[c] == genome.data[c][0] for c in CANON),
        "Chromosome size disagreement",
    )
    base, lookup, stats = core.load_probes(source["manifest"], sizes, False)
    require(len(base) == 261600, "Unexpected MM285 reference")
    loc = {(p["chrom"], p["pos"]): n for n, p in base.items()}
    new = {}
    accepted = {}
    full = set()
    c = collections.Counter()
    # Some A2 rows carry a class-wide change flag. Include those A1 probes
    # only after matching the complete ID, position and reference sequence.
    flagged = {
        r["IlmnID"]: r
        for r in core.manifest_rows(source["manifest"])
        if r["Probe_Type"] == "ch"
    }
    checked = collections.defaultdict(list)
    print("Reading A1 and validating reference cytosines", flush=True)
    with args.a1.open(encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("IlmnID,"):
                break
        for r in csv.DictReader(f, fieldnames=next(csv.reader([line]))):
            a, n = r["IlmnID"], r["Name"]
            if a.startswith("["):
                break
            require(a not in full, "Duplicated full assay ID")
            full.add(a)
            c["A1_assay_rows"] += 1
            source_name = r["Species"]
            c[source_name + "_rows"] += 1
            if r["Probe_Type"] == "ch" and source_name == "Mus musculus":
                other = flagged.get(a)
                require(other is not None and other["MFG_Change_Flagged"] == "TRUE", a)
                require(all(other[k] == r[k] for k in ["Name", "CHR", "MAPINFO"]), a)
                ch, p = "chr" + r["CHR"], int(r["MAPINFO"])
                require(
                    ch in CANON and genome.seq(ch, p - 1, p + 1) in ("CA", "CC", "CT"),
                    a,
                )
                checked[ch, p].append(other)
                continue
            if r["Probe_Type"] != "cg":
                if r["Probe_Type"] == "ch":
                    require(n not in unique and a not in unique, a)
                c["excluded_other_assays"] += 1
                continue
            if source_name == "Mus musculus":
                require(r["Genome_Build"] == "mm10", "Assembly error")
                if a not in lookup:
                    c["excluded_mouse_A2_filter"] += 1
                    continue
                xy = ("chr" + r["CHR"].removeprefix("chr"), int(r["MAPINFO"]))
                require(lookup[a] == loc.get(xy), "Conflicting native target " + a)
            elif source_name == "Human":
                # Scientific name here denotes design component. Never use human MAPINFO for mouse.
                if n not in unique:
                    c["excluded_no_unique_mouse_mapping"] += 1
                    continue
                xy = unique[n]
                if xy[0] not in CANON:
                    c["excluded_alternate_contig"] += 1
                    continue
            else:
                raise ValueError("Unexpected source species")
            ch, p = xy
            if genome.seq(ch, p - 1, p + 1) != "CG":
                require(source_name == "Human", "MM285 target mismatch")
                c["excluded_reference_mismatch"] += 1
                continue
            c[source_name + "_eligible_assays"] += 1
            if xy not in loc:
                new.setdefault(xy, []).append(n)
            accepted[a] = (n, xy, source_name)
    require(c["A1_assay_rows"] == 326732, "A1 manifest size")
    probes = {}
    aliases = {}
    components = collections.defaultdict(set)
    for xy, ns in sorted(new.items()):
        n = min(ns)
        require(n not in base and n not in probes, "Nonunique canonical label")
        loc[xy] = n
        probes[n] = dict(
            chrom=xy[0],
            pos=xy[1],
            gene="IGR",
            cgi="NA",
            context="OpenSea",
            features=set(),
            genes=set(),
        )
    index = core.point_index(probes)
    with gzip.open(args.islands, "rt") as f:
        islands = [
            (x[1], int(x[2]), int(x[3]))
            for x in (s.split("\t") for s in f)
            if x[1] in CANON
        ]
    for flank, context, cgi in [
        (4000, "Shelf", "Shelf_Shore"),
        (2000, "Shore", "Shelf_Shore"),
        (0, "Island", "Island"),
    ]:
        for chrom, lo, hi in islands:
            for key in core.in_interval(index, chrom, lo - flank, hi + flank):
                probes[key]["cgi"] = cgi
                probes[key]["context"] = context
    for a, (n, xy, component) in accepted.items():
        key = loc[xy]
        components[key].add(component)
        for alias in (n, a):
            require(
                aliases.setdefault(alias, key) == key, "Ambiguous identifier " + alias
            )
    for k, p in base.items():
        require(
            k in components and aliases.get(k) == k, "MM285 site absent from A1 " + k
        )
        probes[k] = p
    # All probes at the same coordinate share a single annotation and one vote.
    require(
        len(checked) == 867 and sum(map(len, checked.values())) == len(flagged) == 938,
        "Unexpected A2 manifest revision",
    )
    for xy, rows in sorted(checked.items()):
        require(xy not in loc, "Conflicting position")
        require(
            len({core.cgi_context(row) for row in rows}) == 1,
            "Inconsistent island annotations",
        )
        # This short name denotes two adjacent positions. Preserve the original short-name mapping.
        name = min(
            row["IlmnID"] if row["Name"] == "cg36065940" else row["Name"]
            for row in rows
        )
        require(name not in probes, "Conflicting probe name")
        island, context = core.cgi_context(rows[0])
        probes[name] = dict(
            chrom=xy[0],
            pos=xy[1],
            gene="IGR",
            cgi=island,
            context=context,
            features=set(),
            genes=set(),
        )
        for row in rows:
            for alias in (row["IlmnID"], row["Name"]):
                if alias != "cg36065940":
                    require(
                        aliases.setdefault(alias, name) == name,
                        "Ambiguous probe alias " + alias,
                    )
    require(set(aliases.values()) == set(probes), "Incomplete probe mapping")
    eligible = len(accepted) + len(flagged)
    require(
        len(probes) == 282744 and eligible == 287193,
        "Unexpected reference size. Check input versions.",
    )
    c.update(
        eligible_assay_rows=eligible,
        collapsed_assays=eligible - len(probes),
        analysis_universe_loci=len(probes),
        joint_bins=21,
    )
    require(
        c["A1_assay_rows"]
        == eligible + sum(v for k, v in c.items() if k.startswith("excluded_")),
        "Assay accounting",
    )
    print(c, flush=True)
    del accepted, lookup, full, base, loc
    index = core.point_index(probes)
    c.update(core.annotate_genes(probes, index, source["refgene"]))
    print("Resolving 197 atlas memberships", flush=True)
    samples, bits, counts = core.atlas_overlaps(
        probes, index, source["atlas"], sizes, 197
    )
    c.update(counts)
    meta = dict(
        platform="HorvathMammalMethyl320_A1",
        assembly="mm10",
        built_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        gene_priority=core.GENES,
        matching="RefSeq region x island context",
        include_manufacturer_flagged="Only verified A1/A2 exceptions",
        counts=dict(c),
        inputs={
            k: dict(file=v.name, url=core.SOURCES[k], sha256=core.digest(v))
            for k, v in source.items()
        },
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "reference"
        dest.mkdir()
        core.write_reference(
            dest, probes, aliases, index, samples, bits, meta, args.perl
        )
        dest.rename(out)
    print("Wrote", out, flush=True)


if __name__ == "__main__":
    main()
