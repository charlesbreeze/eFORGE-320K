#!/usr/bin/env python3
"""Mouse probe mapping, interval annotation and reference database construction."""

import bisect
import collections
import csv
import gzip
import hashlib
import io
import json
import re
import sqlite3
import subprocess
import zipfile
from pathlib import Path

GENES = ("TSS200", "TSS1500", "1stExon", "Body", "3'UTR", "5'UTR", "IGR")
CGIS = ("Island", "Shelf_Shore", "NA")
SOURCES = {
    "manifest": "https://support.illumina.com/content/dam/illumina-support/documents/downloads/productfiles/mouse-methylation/infinium-mouse-methylation-manifest-file-csv.zip",
    "atlas": "https://www.biorxiv.org/content/biorxiv/early/2020/06/28/2020.06.26.172718/DC6/embed/media-6.gz?download=true",
    "refgene": "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz",
    "chrom_sizes": "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes",
}


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def cgi_context(row):
    # Island wins over shores/shelves of a neighbouring island.
    if row["CpG_Island"]:
        return "Island", "Island"
    if row["N_Shore"] or row["S_Shore"]:
        return "Shelf_Shore", "Shore"
    if row["N_Shelf"] or row["S_Shelf"]:
        return "Shelf_Shore", "Shelf"
    return "NA", "OpenSea"


def manifest_rows(path):
    archive = zipfile.ZipFile(path) if str(path).endswith(".zip") else None
    try:
        if archive:
            names = [n for n in archive.namelist() if n.lower().endswith(".csv")]
            if len(names) != 1:
                raise ValueError("Manifest ZIP must contain exactly one CSV")
            stream = io.TextIOWrapper(archive.open(names[0]), encoding="utf-8-sig")
        else:
            stream = open(path, encoding="utf-8-sig")
        with stream:
            for line in stream:
                if line.startswith("IlmnID,"):
                    fields = next(csv.reader([line]))
                    break
            else:
                raise ValueError("Missing Illumina assay header")
            required = {
                "IlmnID",
                "Name",
                "Probe_Type",
                "Genome_Build",
                "CHR",
                "MAPINFO",
                "MFG_Change_Flagged",
                "CpG_Island",
                "N_Shore",
                "S_Shore",
                "N_Shelf",
                "S_Shelf",
            }
            if not required <= set(fields):
                raise ValueError(f"Missing columns: {required - set(fields)}")
            for row in csv.DictReader(stream, fieldnames=fields):
                if row["IlmnID"].startswith("["):
                    break
                if row["IlmnID"]:
                    yield row
    finally:
        if archive:
            archive.close()


def load_probes(path, sizes, include_flagged=False):
    counts = collections.Counter()
    eligible = collections.defaultdict(list)
    seen_ids = set()
    for r in manifest_rows(path):
        counts["manifest_assay_rows"] += 1
        counts["type_" + r["Probe_Type"]] += 1
        if r["IlmnID"] in seen_ids:
            raise ValueError("Duplicate IlmnID: " + r["IlmnID"])
        seen_ids.add(r["IlmnID"])
        if r["Genome_Build"] != "mm10":
            raise ValueError("Only mm10 manifests are supported")
        if r["Probe_Type"] != "cg":
            counts["excluded_non_cg_rows"] += 1
            continue
        if r["MFG_Change_Flagged"] not in ("TRUE", "FALSE"):
            raise ValueError("Unknown manufacturer flag")
        if r["MFG_Change_Flagged"] == "TRUE" and not include_flagged:
            counts["excluded_manufacturer_flagged_rows"] += 1
            continue
        chrom = "chr" + r["CHR"].removeprefix("chr")
        if chrom not in {f"chr{i}" for i in range(1, 20)} | {"chrX", "chrY"}:
            counts["excluded_non_nuclear_or_unmapped_rows"] += 1
            continue
        pos = int(r["MAPINFO"])
        if chrom not in sizes or not 1 <= pos <= sizes[chrom]:
            raise ValueError(f"Invalid mm10 coordinate: {r['IlmnID']}")
        cg, fine = cgi_context(r)
        eligible[r["Name"]].append((chrom, pos, cg, fine, r["IlmnID"]))
        counts["eligible_assay_rows_before_collapse"] += 1
    loci = collections.defaultdict(list)
    for name, rows in eligible.items():
        if len({(x[0], x[1]) for x in rows}) != 1:
            counts["excluded_ambiguous_names"] += 1
            counts["excluded_ambiguous_name_rows"] += len(rows)
            continue
        if len({(x[2], x[3]) for x in rows}) != 1:
            raise ValueError("Inconsistent CGI annotations for " + name)
        loci[rows[0][:2]].append((name, rows))
    probes, aliases = {}, {}
    for (chrom, pos), entries in sorted(loci.items()):
        entries.sort()
        canonical = entries[0][0]
        contexts = {(r[2], r[3]) for _, rows in entries for r in rows}
        if len(contexts) != 1:
            raise ValueError(f"Inconsistent CGI annotation at {chrom}:{pos}")
        cg, fine = contexts.pop()
        probes[canonical] = dict(
            chrom=chrom,
            pos=pos,
            cgi=cg,
            context=fine,
            gene="IGR",
            features=set(),
            genes=set(),
        )
        for name, rows in entries:
            aliases[name] = canonical
            for r in rows:
                aliases[r[4]] = canonical
    counts["distinct_eligible_names"] = (
        len(eligible) - counts["excluded_ambiguous_names"]
    )
    counts["unique_positions"] = len(probes)
    counts["collapsed_assay_rows"] = (
        counts["eligible_assay_rows_before_collapse"]
        - counts["excluded_ambiguous_name_rows"]
        - len(probes)
    )
    return probes, aliases, counts


def point_index(probes):
    by_chrom = collections.defaultdict(list)
    for name, p in probes.items():
        by_chrom[p["chrom"]].append((p["pos"] - 1, name))
    return {
        c: (list(a), list(b))
        for c, points in by_chrom.items()
        for a, b in [zip(*sorted(points))]
    }


def in_interval(index, chrom, start, end):
    if chrom not in index or start >= end:
        return []
    positions, names = index[chrom]
    return names[
        bisect.bisect_left(positions, start) : bisect.bisect_left(positions, end)
    ]


def gene_intervals(fields):
    """UCSC refGene: zero-based, half-open. Promoters strand-aware, exons spliced."""
    _, name, chrom, strand, txs, txe, cds, cde, n, starts, ends, _, symbol, *_ = fields
    txs, txe, cds, cde, n = map(int, (txs, txe, cds, cde, n))
    starts = list(map(int, starts.rstrip(",").split(",")))
    ends = list(map(int, ends.rstrip(",").split(",")))
    if strand not in ("+", "-") or len(starts) != n or len(ends) != n or txs >= txe:
        raise ValueError("Invalid refGene transcript: " + name)
    first = 0 if strand == "+" else -1
    spans = [("1stExon", starts[first], ends[first])]
    if strand == "+":
        spans += [
            ("TSS200", max(0, txs - 200), txs),
            ("TSS1500", max(0, txs - 1500), max(0, txs - 200)),
        ]
    else:
        spans += [("TSS200", txe, txe + 200), ("TSS1500", txe + 200, txe + 1500)]
    if cds < cde:
        spans += [
            ("Body", cds, cde),
            ("5'UTR" if strand == "+" else "3'UTR", txs, cds),
            ("3'UTR" if strand == "+" else "5'UTR", cde, txe),
        ]
    else:
        spans += [("Body", txs, txe)]  # noncoding transcript body
    return chrom, symbol, spans


def annotate_genes(probes, index, path):
    counts = collections.Counter()
    with open_text(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, symbol, spans = gene_intervals(line.rstrip().split("\t"))
            counts["refgene_transcripts"] += 1
            if chrom not in index:
                continue
            for feature, start, end in spans:
                for name in in_interval(index, chrom, start, end):
                    probes[name]["features"].add(feature)
                    probes[name]["genes"].add(symbol)
    for p in probes.values():
        p["gene"] = next((x for x in GENES if x in p["features"]), "IGR")
        counts["multiple_gene_feature_probes"] += len(p["features"]) > 1
    return counts


def atlas_rows(path):
    with open_text(path) as f:
        for num, line in enumerate(f, 1):
            if not line.strip() or line.startswith("chr\tstart\tend\t"):
                continue
            x = line.rstrip("\r\n").split("\t")
            if len(x) != 5:
                raise ValueError(f"Atlas line {num}: expected five columns")
            start, end = int(x[1]), int(x[2])
            if start < 0 or end <= start:
                raise ValueError(f"Atlas line {num}: invalid BED interval")
            yield (
                x[0],
                start,
                end,
                x[3],
                tuple(sorted(set(s for s in x[4].split(";") if s))),
            )


def atlas_overlaps(probes, index, path, sizes, expected_samples):
    samples, counts = set(), collections.Counter()
    for chrom, start, end, region, members in atlas_rows(path):
        if chrom not in sizes or end > sizes[chrom]:
            raise ValueError(f"Atlas interval outside mm10: {chrom}:{start}-{end}")
        counts["atlas_regions"] += 1
        counts["atlas_regions_without_sample_membership"] += not members
        samples.update(members)
    samples = sorted(samples)
    if expected_samples is not None and len(samples) != expected_samples:
        raise ValueError(
            f"Expected {expected_samples} atlas samples, found {len(samples)}"
        )
    codes = {s: 1 << i for i, s in enumerate(samples)}
    bits = {p: 0 for p in probes}
    for chrom, start, end, _, members in atlas_rows(path):
        hits = in_interval(index, chrom, start, end)
        if not hits:
            continue
        mask = sum(codes[s] for s in members)
        counts["atlas_regions_overlapping_array_loci"] += 1
        for name in hits:
            bits[name] |= mask
    counts["atlas_samples"] = len(samples)
    counts["probes_overlapping_any_dhs"] = sum(bool(b) for b in bits.values())
    return samples, bits, counts


def write_tsv(path, header, rows):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "wt", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def write_reference(out, probes, aliases, index, samples, bits, metadata, perl=None):
    dbfile = out / "eforge_1.2.db"
    db = sqlite3.connect(dbfile)
    db.executescript(Path(__file__).with_name("schema.sql").read_text())
    db.execute(
        "CREATE TABLE probe_alias (array_id INTEGER, alias TEXT, probe_id TEXT, UNIQUE(array_id, alias))"
    )
    db.execute("CREATE TABLE build_metadata (key TEXT PRIMARY KEY, value TEXT)")
    db.execute("INSERT INTO assembly VALUES (1, ?, ?)", ("Mus musculus", "mm10"))
    db.execute(
        "INSERT INTO array VALUES (1, ?, ?, ?)",
        (
            "mouse",
            "HorvathMammalMethyl320 A1 (mm10 unique probe positions)",
            "Mus musculus",
        ),
    )
    db.execute(
        "INSERT INTO probe_mapping_info VALUES (1, 1, 1, ?)", (SOURCES["manifest"],)
    )
    db.execute(
        "INSERT INTO probe_annotation_info VALUES (1, ?, ?, ?)",
        (
            "UCSC mm10 refGene; explicit priority",
            "A2 annotation on shared loci and mm10 cpgIslandExt on new loci",
            SOURCES["refgene"],
        ),
    )
    db.execute("INSERT INTO proxy_filter_info VALUES (1, ?)", ("1kb",))
    db.execute(
        "INSERT INTO dataset VALUES (1, ?, ?, ?)",
        (
            "mouse-atlas",
            "Mouse DNase I hypersensitive sites (mm10, File S1)",
            "Mus musculus",
        ),
    )
    for i, sample in enumerate(samples):
        match = re.search(r"[-_]DS", sample)
        label = sample[: match.start()] if match else sample
        accession = sample[match.start() + 1 :] if match else sample
        db.execute(
            "INSERT INTO sample VALUES (1, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (
                i + 1,
                sample,
                "Mouse DHS atlas",
                "DHS",
                label,
                label,
                label,
                accession,
                accession,
                SOURCES["atlas"],
            ),
        )
    bins = {g: {c: [] for c in CGIS} for g in GENES}
    rows, proxyrows = [], []
    for name, p in sorted(probes.items()):
        bins[p["gene"]][p["cgi"]].append(name)
        db.execute(
            "INSERT INTO probe_mapping VALUES (1, ?, ?, ?)",
            (name, p["chrom"], p["pos"]),
        )
        db.execute(
            "INSERT INTO probe_annotation VALUES (1, ?, ?, ?)",
            (name, p["gene"], p["cgi"]),
        )
        bitstring = "".join(
            "1" if bits[name] & (1 << i) else "0" for i in range(len(samples))
        )
        db.execute(
            "INSERT INTO probe_bitstring VALUES (1, ?, 1, ?, ?)",
            (name, bitstring.count("1"), bitstring),
        )
        # <=1,000 bp between target coordinates, including duplicate locus aliases collapsed above.
        neighbours = [
            n
            for n in in_interval(
                index, p["chrom"], p["pos"] - 1 - 1000, p["pos"] + 1000
            )
            if n != name
        ]
        proxyrows.append((name, "|".join(sorted(neighbours)) or "NONE"))
        rows.append(
            (
                name,
                p["chrom"],
                p["pos"],
                p["pos"] - 1,
                p["pos"],
                p["gene"],
                p["cgi"],
                p["context"],
                ";".join(g for g in GENES if g in p["features"]),
                ";".join(sorted(p["genes"])),
                bitstring.count("1"),
            )
        )
    db.executemany("INSERT INTO proxy_filter VALUES (1, ?, ?)", proxyrows)
    db.executemany("INSERT INTO probe_alias VALUES (1, ?, ?)", sorted(aliases.items()))
    db.executemany(
        "INSERT INTO build_metadata VALUES (?, ?)",
        [(k, json.dumps(v, sort_keys=True)) for k, v in metadata.items()],
    )
    db.commit()
    assert db.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
    db.close()
    binsjson = out / "bins.json"
    binsjson.write_text(json.dumps(bins, sort_keys=True))
    if perl:
        subprocess.run(
            [
                perl,
                "-MJSON::PP",
                "-MStorable=nstore",
                "-e",
                'local $/; open my $f,"<",$ARGV[0] or die $!; my $b=decode_json(<$f>); nstore($b,$ARGV[1]) or die $!;',
                str(binsjson),
                str(out / "mvp_mouse_bins"),
            ],
            check=True,
        )
    write_tsv(
        out / "probes.tsv.gz",
        [
            "probe_id",
            "chrom",
            "position_1based",
            "start_0based",
            "end_0based",
            "gene_group",
            "cgi_group",
            "cgi_context",
            "all_gene_features",
            "gene_symbols",
            "dhs_samples",
        ],
        rows,
    )
    write_tsv(
        out / "probe_aliases.tsv.gz",
        ["input_id", "canonical_probe_id"],
        sorted(aliases.items()),
    )
    write_tsv(
        out / "bins.tsv",
        ["gene_group", *CGIS, "total"],
        [
            (g, *[len(bins[g][c]) for c in CGIS], sum(len(bins[g][c]) for c in CGIS))
            for g in GENES
        ],
    )
    write_tsv(
        out / "cgi_context_counts.tsv",
        ["context", "loci"],
        sorted(collections.Counter(p["context"] for p in probes.values()).items()),
    )
    write_tsv(
        out / "samples.tsv",
        ["sample_order", "sample", "overlapping_loci"],
        [
            (i + 1, s, sum(bool(v & (1 << i)) for v in bits.values()))
            for i, s in enumerate(samples)
        ],
    )
    (out / "metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n"
    )
    (out / "eforge.ini").write_text("[Files]\ndatadir=.\n")
    lines = [
        "# eFORGE-320K reference build",
        "",
        f"Built: {metadata['built_utc']}",
        "",
        "Unit: unique probe position. Coordinates: mm10. Each background bin matches both gene feature and CGI class.",
        "",
        "| Gene feature | Island | Shelf + shore | Open sea (NA) | Total |",
        "|---|---:|---:|---:|---:|",
    ]
    for g in GENES:
        ns = [len(bins[g][c]) for c in CGIS]
        lines.append(
            "| " + g + " | " + " | ".join(f"{n:,}" for n in [*ns, sum(ns)]) + " |"
        )
    ns = [sum(len(bins[g][c]) for g in GENES) for c in CGIS]
    lines.append("| **Total** | " + " | ".join(f"{n:,}" for n in [*ns, sum(ns)]) + " |")
    lines += [
        "",
        "## Build audit",
        "",
        *[f"- {k}: {v:,}" for k, v in sorted(metadata["counts"].items())],
        "",
        "## Sources and provenance",
        "",
        *[
            f"- {k}: {v['url']} (SHA-256 `{v['sha256']}`)"
            for k, v in metadata["inputs"].items()
        ],
        "",
        "See README.md for usage.",
        "See bins.tsv for reference counts.",
    ]
    (out / "BUILD_REPORT.md").write_text("\n".join(lines) + "\n")
