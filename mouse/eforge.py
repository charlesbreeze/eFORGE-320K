#!/usr/bin/env python3
"""eFORGE-320K. Run with python3 mouse/eforge.py hits.txt. No third-party packages."""

import argparse
import bz2
import csv
import gzip
from functools import lru_cache
import html
import json
import math
import re
import shutil
import sqlite3
import struct
import sys
import tempfile
import time
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
from textwrap import indent
from urllib.parse import quote

DEFAULT_REFERENCE = Path(__file__).resolve().parents[1] / "build" / "mouse"
DEFAULT_SEED = 20261223
HEADER = (
    "Zscore",
    "Pvalue",
    "Cell",
    "Tissue",
    "Datatype",
    "File",
    "Probe",
    "Accession",
    "Qvalue",
)
BIT_BYTES = bytes.maketrans(b"01", b"\x00\x01")


def read_input(path, fmt="probeid"):
    """Yield IDs or mm10 (chromosome, 1-based target) pairs."""
    opener = {".gz": gzip.open, ".bz2": bz2.open}.get(path.suffix, open)
    with opener(path, "rt", encoding="utf-8-sig") as f:
        for line_no, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if fmt == "probeid":
                if fields[0].lower() not in {"ilmnid", "probeid", "probe_id", "name"}:
                    yield fields[0]
                continue
            if fields[0] in {"track", "browser"}:
                continue
            try:
                if fmt == "bed":
                    chrom, start, end = fields[:3]
                    pos = int(start) + 1
                else:
                    chrom, coords = fields[0].split(":")
                    start, end = coords.split("-")
                    pos = int(start)
                if pos < 1 or int(end) < pos:
                    raise ValueError
            except ValueError:
                raise ValueError(
                    f"{path}, line {line_no}: invalid {fmt} coordinates"
                ) from None
            yield ("chr" + chrom.removeprefix("chr"), pos)


def identify(db, values, array_id, mapping_id):
    ids, unknown, _ = identify_rows(db, values, array_id, mapping_id)
    return ids, unknown


def identify_rows(db, values, array_id, mapping_id):
    """Count unmatched rows separately from repeated recognized positions."""
    ids, unknown = set(), set()
    unmatched = 0
    for value in values:
        if isinstance(value, tuple):
            row = db.execute(
                "SELECT probe_id FROM probe_mapping WHERE probe_mapping_id=? "
                "AND chr_name=? AND position=?",
                (mapping_id, *value),
            ).fetchone()
            raw = f"{value[0]}:{value[1]}"
        else:
            raw = value
            row = db.execute(
                "SELECT probe_id FROM probe_alias WHERE array_id=? AND alias=?",
                (array_id, value),
            ).fetchone()
            if not row:
                # Also accept canonical names in references storing only nonidentity aliases.
                row = db.execute(
                    "SELECT probe_id FROM probe_annotation WHERE array_id=? AND probe_id=?",
                    (array_id, value),
                ).fetchone()
        if row:
            ids.add(row[0])
        else:
            unmatched += 1
            unknown.add(raw)
    return ids, sorted(unknown), unmatched


def probe_summary(audit):
    """Return the same probe counts for the terminal and HTML report."""
    distance = audit["proximity_bp"]
    label = (f"Filtered for proximity to other probes ({distance:,} bp)"
             if distance else "Filtered for proximity to other probes (disabled)")
    return [
        ("Input probes supplied", audit["input_rows"]),
        ("Unknown or excluded input rows", audit["unknown_or_excluded_rows"]),
        ("Duplicate probes removed", audit["duplicates_removed"]),
        ("Unique probes recognized on Mammal320K", audit["unique_recognized"]),
        (label, len(audit["proximity_removed"])),
        ("Probes retained for analysis", audit["retained"]),
    ]


def format_probe_summary(audit):
    rows = probe_summary(audit)
    width = max(len(label) for label, _ in rows) + 2
    return "\n".join(f"{label + ':':<{width}}{count:>7,}" for label, count in rows)


def filter_neighbours(db, ids, array_id):
    """Match the mouse Perl engine's lexical first representative within 1 kb."""
    removed = {}
    for probe in sorted(ids):
        if probe in removed:
            continue
        row = db.execute(
            "SELECT proxy_probes FROM proxy_filter WHERE array_id=? AND probe_id=?",
            (array_id, probe),
        ).fetchone()
        if row is None:
            raise ValueError(f"Missing proximity data for {probe}")
        for neighbour in row[0].split("|"):
            if neighbour in ids and neighbour != probe:
                removed.setdefault(neighbour, probe)
    return removed


def natural_key(name):
    # Sort::Naturally puts initial numbers first and internal numbers after letters.
    s = re.sub(r"\W+", "", name.lower(), count=1)
    parts = tuple(
        (1, int(t)) if t.isdigit() else (0, t) for t in re.findall(r"\d+|\D", s)
    )
    return (not s[:1].isdigit(), parts, name)


def reference_info(db):
    row = db.execute("""SELECT a.array_id, d.dataset_id, m.probe_mapping_id,
        a.species_name, d.species_name, g.species_name, g.assembly_name
        FROM array a JOIN probe_mapping_info m USING(array_id)
        JOIN assembly g USING(assembly_id) CROSS JOIN dataset d
        WHERE a.array_tag='mouse' AND d.dataset_tag='mouse-atlas'""").fetchall()
    if len(row) != 1 or row[0][3:] != ("Mus musculus",) * 3 + ("mm10",):
        raise ValueError("Expected a Mus musculus mouse/mouse-atlas reference on mm10")
    array_id, dataset_id, mapping_id = row[0][:3]
    samples = db.execute(
        """SELECT shortcell, tissue, datatype, file, acc, sample_order
        FROM sample WHERE dataset_id=? ORDER BY sample_order""",
        (dataset_id,),
    ).fetchall()
    if not samples or [s[-1] for s in samples] != list(range(1, len(samples) + 1)):
        raise ValueError("Missing or ambiguous sample order")
    if len({s[3] for s in samples}) != len(samples):
        raise ValueError("Duplicate atlas sample IDs")
    meta = {
        k: json.loads(v) for k, v in db.execute("SELECT key, value FROM build_metadata")
    }
    if meta.get("platform") != "HorvathMammalMethyl320_A1" or len(samples) != 197:
        raise ValueError(
            "eFORGE-320K requires a Mammal320 A1 reference with all 197 mm10 profiles"
        )
    return array_id, dataset_id, mapping_id, [s[:-1] for s in samples], meta


def packed_bins(db, array_id, dataset_id, tests, universe, nsamples, width, *, positions=None):
    """Store 0/1 per sample in separate fixed-width lanes in a Python integer.

    Adding packed values then counts all samples at once. Width is chosen so a
    count as large as the complete query cannot carry into an adjacent lane.
    """
    pools, test_groups, test_bits = defaultdict(list), Counter(), {}
    data = bytearray(nsamples * width)
    zeros = "0" * nsamples
    cursor = db.execute(
        """SELECT a.probe_id, a.gene_group, a.cgi_group, b.bit
        FROM probe_annotation a LEFT JOIN probe_bitstring b
        ON a.array_id=b.array_id AND a.probe_id=b.probe_id AND b.dataset_id=?
        WHERE a.array_id=? ORDER BY a.probe_id""",
        (dataset_id, array_id),
    )
    for name, gene, cgi, bits in cursor:
        if universe is not None and name not in universe:
            continue
        if (
            bits is None
            or len(bits) != nsamples
            or (bits != zeros and bits.count("1") + bits.count("0") != nsamples)
        ):
            raise ValueError(f"Invalid DHS bitstring for {name}")
        group = (gene, cgi)
        if name in tests:
            test_groups[group] += 1
            test_bits[name] = bits
            if positions is None:
                continue
            positions[group].append(len(pools[group]))
        if bits == zeros:
            pools[group].append(0)
        else:
            data[::width] = bits.encode("ascii").translate(BIT_BYTES)
            pools[group].append(int.from_bytes(data, "little"))
    if set(test_bits) != tests:
        raise ValueError("Input sites are missing from the reference annotations")
    return pools, test_groups, test_bits


def perl_draw_counts(pools, positions, reps, seed):
    """Self-excluding independent draws, with the per-replicate SQL IN semantics of Perl.

    Reproducible traversal by sorted bin and canonical probe ID replaces Perl
    hash iteration. Every index is a distinct probe, even for equal bitstrings.
    One bit per replicate tracks each control drawn in the current bin.
    """
    if not 0 <= seed < 2**32:
        raise ValueError("Seed must be an unsigned 32-bit integer")
    state = (seed << 16) | 0x330E
    mask, scale = 2**48 - 1, 2.0**-48
    totals, sizes = [0] * reps, [0] * reps
    for group, targets in sorted(positions.items()):
        pool = pools[group]
        size = len(pool)
        if size < 2:
            raise ValueError(f"No other eligible probe in bin {'/'.join(group)}")
        # Byte array indexed by (pool position, replicate); cap scratch
        # memory for very large runs by using a sparse set when appropriate.
        stride = (reps + 7) // 8
        seen = bytearray(size * stride) if len(targets) > 1 and size * stride <= 64000000 else None
        sparse = set() if len(targets) > 1 and seen is None else None
        for i in targets:
            for rep in range(reps):
                while True:
                    state = (0x5DEECE66D * state + 11) & mask
                    j = int((state * scale) * size)
                    if j != i:
                        break
                if seen is not None:
                    offset, bit = j * stride + (rep >> 3), 1 << (rep & 7)
                    if seen[offset] & bit:
                        continue
                    seen[offset] |= bit
                elif sparse is not None:
                    tag = j * reps + rep
                    if tag in sparse:
                        continue
                    sparse.add(tag)
                totals[rep] += pool[j]
                sizes[rep] += 1
    return totals, sizes


def draw_counts(pools, needed, reps, seed):
    """Previous mouse rule. Partial Fisher-Yates draws from non-input controls."""
    if not 0 <= seed < 2**32:
        raise ValueError("Seed must be an unsigned 32-bit integer")
    state = (seed << 16) | 0x330E
    mask, scale = 2**48 - 1, 2.0**-48
    totals = [0] * reps
    for group, n in sorted(needed.items()):
        pool = pools.get(group, [])
        size = len(pool)
        if size < n:
            raise ValueError(
                f"Insufficient background for {'/'.join(group)}: "
                f"need {n} distinct non-test sites, have {size}"
            )
        swaps = [0] * n
        for rep in range(reps):
            total = totals[rep]
            for i in range(n):
                state = (0x5DEECE66D * state + 11) & mask
                j = i + int((state * scale) * (size - i))
                swaps[i] = j
                pool[i], pool[j] = pool[j], pool[i]
                total += pool[i]
            totals[rep] = total
            for i in range(n - 1, -1, -1):
                j = swaps[i]
                pool[i], pool[j] = pool[j], pool[i]
    return totals


def background_probability(hits, trials, mode="v2"):
    """eFORGE v2.0 adds one hit per profile, then uses sprintf("%.6f", ...).

    The denominator is unchanged. A saturated background must stay at one.
    No pseudocount is added to observations, per-draw counts or Z scores.
    """
    if trials <= 0 or not 0 <= hits <= trials:
        raise ValueError("Invalid background counts")
    if mode == "legacy":
        return hits / trials
    if mode != "v2":
        raise ValueError("Choose v2 or legacy for the background probability")
    return float(format(min(1.0, (hits + 1) / trials), ".6f"))


# eForge/eStats.pm adds log factorial terms in descending order. The order
# matters for bit-level agreement. Bound the quadratic work for large lists.
PERL_ORDER_LIMIT = 4096


@lru_cache(maxsize=PERL_ORDER_LIMIT + 1)
def _log_factorial(n):
    total = 0.0
    for j in range(n, 1, -1):
        total += math.log(j)
    return total


def profile_pvalue(k, n, probability, depletion=False, mode="v2"):
    """Inclusive binomial test with Perl evaluation order for standard lists."""
    if mode not in ("v2", "legacy"):
        raise ValueError("Choose v2 or legacy for the background probability")
    if mode == "legacy" or n > PERL_ORDER_LIMIT or probability in (0, 1):
        return binomial_tail(k, n, probability, depletion)
    if not 0 <= k <= n or not 0 < probability < 1:
        raise ValueError("Invalid binomial parameters")
    lp, lq = math.log(probability), math.log(1 - probability)
    total = 0.0
    logn = _log_factorial(n)
    for j in range(k + 1) if depletion else range(k, n + 1):
        total += math.exp(
            j * lp + (n - j) * lq + logn - _log_factorial(j) - _log_factorial(n - j)
        )
    return min(1.0, total)


def binomial_tail(k, n, p, depletion=False):
    """Inclusive one-sided probability. Sum from the observed count toward the tail.

    For k on the other side of the mode, complement the opposite (smaller)
    tail. Use log space for the first term to preserve very small probabilities.
    """
    if not (0 <= k <= n and 0 <= p <= 1):
        raise ValueError("Invalid binomial parameters")
    if p == 0 or p == 1:
        return float(k >= n * p if depletion else k <= n * p)
    if (depletion and k == n) or (not depletion and k == 0):
        return 1.0
    complement = k >= n * p if depletion else k <= n * p
    if complement:
        k += 1 if depletion else -1
        depletion = not depletion
    log_first = (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log1p(-p)
    )
    odds = (1 - p) / p if depletion else p / (1 - p)
    weight = total = 1.0
    while k > 0 if depletion else k < n:
        weight *= (k / (n - k + 1) if depletion else (n - k) / (k + 1)) * odds
        total += weight
        if weight <= total * 1e-16:
            break
        k += -1 if depletion else 1
    prob = min(1.0, math.exp(log_first + math.log(total)))
    return 1.0 - prob if complement else prob


def adjust_fdr(pvalues, correction="BY", *, perl_order=False):
    """Step-up FDR adjustment over a complete family of atlas profiles."""
    correction = correction.upper()
    if correction not in ("BH", "BY"):
        raise ValueError("Choose BH or BY for correction")
    n = len(pvalues)
    if perl_order and correction == "BY":
        harmonic = 0.0
        for j in range(1, n + 1):
            harmonic += 1.0 / j
        factor = harmonic * n
    else:
        factor = (
            n if correction == "BH" else n * math.fsum(1 / i for i in range(1, n + 1))
        )
    qvalues, best = [1.0] * n, 1.0
    for rank, index in enumerate(
        sorted(range(n), key=pvalues.__getitem__, reverse=True)
    ):
        value = (
            factor / (n - rank) * pvalues[index]
            if perl_order and correction == "BY"
            else factor * pvalues[index] / (n - rank)
        )
        best = min(best, value)
        qvalues[index] = best
    return qvalues


def adjust_by(pvalues):
    return adjust_fdr(pvalues, "BY")


def adjust_bh(pvalues):
    return adjust_fdr(pvalues, "BH")


@dataclass
class Result:
    rows: list
    background: list
    audit: dict


def analyze(
    values,
    reference=DEFAULT_REFERENCE,
    *,
    reps=1000,
    seed=DEFAULT_SEED,
    proximity=True,
    depletion=False,
    universe=None,
    minimum=5,
    correction="BY",
    probability_mode="v2",
    sampling="perl-v2",
    on_filter=None,
    progress=None,
):
    """Analyze an iterable of probe IDs or (chromosome, one-based position) tuples."""
    if sampling not in ("perl-v2", "equal-size"):
        raise ValueError("Choose perl-v2 or equal-size for sampling")
    correction = correction.upper()
    if correction not in ("BH", "BY"):
        raise ValueError("Choose BH or BY for correction")
    if probability_mode not in ("v2", "legacy"):
        raise ValueError("Choose v2 or legacy for the background probability")
    if reps < 2 or minimum < 1:
        raise ValueError(
            "Use at least two replicates and a positive minimum site count"
        )
    dbpath = Path(reference).resolve() / "eforge_1.2.db"
    if not dbpath.is_file():
        raise ValueError(
            f"No mouse reference at {dbpath}. Set --reference to its directory."
        )
    with closing(sqlite3.connect(dbpath.as_uri() + "?mode=ro", uri=True)) as db:
        aid, did, mid, samples, meta = reference_info(db)
        inputs = list(values)
        tests, unknown, unmatched = identify_rows(db, inputs, aid, mid)
        recognized = len(tests)
        if universe is not None:
            universe, unavailable = identify(db, universe, aid, mid)
            if unavailable:
                raise ValueError(
                    f"{len(unavailable)} unknown or excluded universe IDs: {unavailable[:5]}"
                )
            if tests - universe:
                raise ValueError(
                    f"{len(tests - universe)} input sites outside the supplied universe"
                )
        if progress:
            progress("Applying proximity filter... (Distance-based: 1 kb, Mammal320K)"
                     if proximity else "Proximity filter disabled.")
        removed = filter_neighbours(db, tests, aid) if proximity else {}
        tests.difference_update(removed)
        n, m = len(tests), len(samples)
        filtering = dict(
            input_rows=len(inputs),
            unknown_or_excluded_rows=unmatched,
            duplicates_removed=len(inputs) - unmatched - recognized,
            unique_recognized=recognized,
            proximity_removed=removed,
            proximity_bp=1000 if proximity else 0,
            retained=n,
        )
        if n < minimum:
            raise ValueError(
                f"Only {n} eligible sites after filtering (minimum {minimum}).\n"
                + format_probe_summary(filtering)
            )
        if on_filter is not None:
            on_filter(filtering)
        width = 1 if n < 256 else 2 if n < 65536 else 4
        positions = defaultdict(list) if sampling == "perl-v2" else None
        pools, needed, test_bits = packed_bins(
            db, aid, did, tests, universe, m, width, positions=positions
        )
    if progress:
        progress(f"Running the analysis with {n:,} DMPs...")
    if positions is not None:
        counts, sizes = perl_draw_counts(pools, positions, reps, seed)
    else:
        counts = draw_counts(pools, needed, reps, seed)
        sizes = [n] * reps
    trials = sum(sizes)
    if progress:
        progress(f"Background sampling: {sampling}. {trials:,} controls counted across "
                 f"{reps:,} sets. {sum(v < n for v in sizes):,} sets smaller than the input.")
    if progress:
        progress("All repetitions done.")
        progress("Calculating p-values...")
    decoder = struct.Struct("<" + str(m) + {1: "B", 2: "H", 4: "I"}[width])
    by_sample = list(
        zip(*(decoder.unpack(x.to_bytes(decoder.size, "little")) for x in counts))
    )
    groups = [
        {"gene": g, "cgi": c, "tested": needed[g, c],
         "bin_size": len(pools[g, c]) + (needed[g, c] if positions is None else 0),
         "available": len(pools[g, c]) - int(positions is not None and needed[g, c] > 0)}
        for g, c in sorted(set(needed) | set(pools))
    ]
    del pools
    rows, background = [], []
    order = sorted(
        range(m),
        key=lambda i: (
            natural_key(samples[i][1]),
            natural_key(samples[i][0] + "|" + samples[i][3]),
        ),
    )
    for i in order:
        cell, tissue, datatype, file, accession = samples[i]
        hits = [name for name, bits in test_bits.items() if bits[i] == "1"]
        k, bg = len(hits), by_sample[i]
        total = sum(bg)
        mean = total / reps
        sd = math.sqrt(math.fsum((x - mean) ** 2 for x in bg) / reps)
        prob = background_probability(total, trials, probability_mode)
        p = profile_pvalue(k, n, prob, depletion, probability_mode)
        rows.append(
            dict(
                Cell=cell,
                Tissue=tissue,
                Datatype=datatype,
                File=file,
                Accession=accession,
                Probe=",".join(hits),
                Observed=k,
                Expected=mean,
                BackgroundProbability=prob,
                Zscore=(k - mean) / sd if sd else None,
                Pvalue=p,
            )
        )
        background.append(bg)
    for row, q in zip(
        rows,
        adjust_fdr(
            [r["Pvalue"] for r in rows], correction, perl_order=probability_mode == "v2"
        ),
    ):
        row["Qvalue"] = q
    audit = dict(
        platform=meta["platform"],
        correction=correction,
        probability_mode=probability_mode,
        probability_pseudocount=int(probability_mode == "v2"),
        probability_decimals=6 if probability_mode == "v2" else None,
        tail_method="perl-order"
        if probability_mode == "v2" and n <= PERL_ORDER_LIMIT
        else "recurrence",
        sampling=sampling,
        background_trials=trials,
        background_draws=n * reps,
        repeated_draws_collapsed=n * reps - trials,
        smaller_sets=sum(v < n for v in sizes),
        background_set_sizes=sizes,
        seed=seed,
        replicates=reps,
        test="depletion" if depletion else "enrichment",
        **filtering,
        matching_policy="Probe position, gene region and island context",
        name_warnings=[
            "Use a full probe ID to distinguish cg36065940_TC21 and cg36065940_BC21. The short ID refers to the former."
        ]
        if "cg36065940" in inputs
        else [],
        retained_ids=sorted(tests),
        samples=m,
        reference_built=meta.get("built_utc"),
        assembly="mm10",
        include_flagged=meta.get("include_manufacturer_flagged"),
        source_sha256={k: v["sha256"] for k, v in meta.get("inputs", {}).items()},
        unknown_or_excluded=unknown,
        matching_bins=groups,
        universe_loci=sum(g["bin_size"] for g in groups),
        zero_pvalue_samples=[r["File"] for r in rows if r["Pvalue"] == 0],
    )
    return Result(rows, background, audit)


def html_report(result, label, path, pdf_name=None):
    """A portable, offline view of the ranked table, without plotting packages."""
    a = result.audit
    method = a.get("correction", "BY")
    method_name = {"BY": "Benjamini–Yekutieli", "BH": "Benjamini–Hochberg"}[method]
    heading = html.escape(label) + " · DHS " + a["test"]
    found = sum(r["Qvalue"] <= 0.05 for r in result.rows)
    with path.open("w", encoding="utf-8") as f:
        f.write("""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>eFORGE-320K results</title>
<style>
body{font:15px system-ui,sans-serif;color:#1d3148;background:#f5f8fb;margin:0}
main{max-width:1120px;margin:auto;padding:30px 4%}header{color:#09655c;letter-spacing:.09em;font-weight:700}
h1{font-size:27px;margin:8px 0;overflow-wrap:anywhere}p{line-height:1.5}
section{overflow:auto;max-height:70vh;background:white;border:1px solid #dbe5ec;border-radius:10px}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:14px}
th,td{padding:9px 12px;text-align:right;white-space:nowrap;border-bottom:1px solid #e3ebf1}
th{position:sticky;top:0;background:#1d3148;color:white;font-weight:600}
td:nth-child(2),th:nth-child(2),td:nth-child(3),th:nth-child(3){text-align:left}
tr.hit{background:#e3f6f0;color:#005a52;font-weight:600}tr:hover{background:#e7f1fa}
a{color:#095a83}input{padding:8px;border:1px solid #bbcbd7;border-radius:6px;font:inherit}
</style><main><header>eFORGE-320K &nbsp; / &nbsp; mm10</header>""")
        f.write(
            f"<h1>{heading}</h1><p><b>{found} of {a['samples']} profiles</b> with {method} q &lt;= 0.05"
            f" &nbsp;·&nbsp; {a['retained']:,} retained probes &nbsp;·&nbsp; {a['universe_loci']:,} eligible cytosines"
            f" &nbsp;·&nbsp; {a['replicates']:,} matched sets</p>"
        )
        f.write(f"<p>Background sampling: {a['sampling']} · {a['smaller_sets']:,} sets smaller "
                f"than the input · {a['background_trials']:,} probe counts across all sets.</p>")
        if a.get("probability_mode") == "v2":
            f.write(
                "<p>eFORGE v2.0 background probability. "
                "Expected counts show the unmodified mean across draws.</p>"
            )
        elif a.get("probability_mode") == "legacy":
            f.write(
                "<p>Legacy background probability, using the unrounded hit fraction.</p>"
            )
        if pdf_name:
            f.write(
                f'<p><a href="{quote(pdf_name)}"><b>Open the tissue and cell-type Manhattan plot (PDF)</b></a></p>'
            )
        f.write('<section aria-label="Probe filtering"><h2>Probe filtering</h2>')
        for text, count in probe_summary(a):
            f.write(f"<div>{html.escape(text)}: <b>{count:,}</b></div>")
        f.write(
            '</section><p>See <a href="run.json">run details</a> or '
            '<a href="results.tsv">download full results</a>.</p>'
        )
        if a["zero_pvalue_samples"]:
            f.write(
                "<p>Zero P values can reflect numerical limits or a background probability of zero or one. "
                "Check expected counts before interpreting these results.</p>"
            )
        f.write(
            """<p><label>Filter profiles &nbsp;<input type="search" id="search" placeholder="Sample or accession"></label></p>
<section><table><thead><tr><th>Rank</th><th>Profile</th><th>Accession</th><th>Observed</th>
<th>Expected</th><th>Z score</th><th>Binomial P</th><th>"""
            + method
            + """ q</th></tr></thead><tbody>"""
        )
        for rank, r in enumerate(sorted(result.rows, key=lambda row: row["Pvalue"]), 1):
            z = "NA" if r["Zscore"] is None else f"{r['Zscore']:.3f}"
            css = "hit" if r["Qvalue"] <= 0.05 else ""
            cells = (
                rank,
                r["Cell"],
                r["Accession"],
                r["Observed"],
                f"{r['Expected']:.2f}",
                z,
                f"{r['Pvalue']:.4g}",
                f"{r['Qvalue']:.4g}",
            )
            f.write(
                f'<tr class="{css}">'
                + "".join(f"<td>{html.escape(str(x))}</td>" for x in cells)
                + "</tr>\n"
            )
        f.write(
            """</tbody></table></section><p>Expected is the mean overlap count in matched sets.
Green rows meet the """
            + method_name
            + """ threshold across all profiles.
Filtering changes only the view. Replicates and developmental stages may share a tissue label.</p></main>
<script>document.querySelector('#search').oninput=function(){
const q=this.value.toLowerCase();
for(const r of document.querySelectorAll('tbody tr')){
r.hidden=!(r.cells[1].textContent+' '+r.cells[2].textContent).toLowerCase().includes(q);
}};</script></html>"""
        )


def write_results(result, path, label, *, title=None, progress=None):
    """Save tables, audit, citations, classic Manhattan PDF and linked offline HTML."""
    if __package__:
        from .mouse_manhattan import write_manhattan
    else:
        from mouse_manhattan import write_manhattan

    suffix = ".depletion" if result.audit["test"] == "depletion" else ""
    if result.audit.get("correction") == "BH":
        suffix += ".BH"
    stem = f"{label}{suffix}.mouse.mouse-atlas.chart"
    chart = path / (stem + ".tsv.gz")
    pdf = path / (stem + ".pdf")
    with gzip.open(chart, "wt", newline="", compresslevel=6) as f:
        w = csv.DictWriter(
            f,
            fieldnames=HEADER,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        w.writeheader()
        for r in result.rows:
            w.writerow(
                {
                    **r,
                    "Zscore": "NA" if r["Zscore"] is None else f"{r['Zscore']:.3f}",
                    "Pvalue": f"{r['Pvalue']:.2e}",
                    "Qvalue": f"{r['Qvalue']:.2e}",
                }
            )
    with gzip.open(path / "background.tsv.gz", "wt", compresslevel=6, newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(result.background)
    (path / "run.json").write_text(json.dumps(result.audit, indent=2) + "\n")
    fields = [
        "File",
        "Cell",
        "Accession",
        "Observed",
        "Expected",
        "Pvalue",
        "Qvalue",
        "Zscore",
        "Probe",
        "BackgroundProbability",
    ]
    with open(path / "results.tsv", "w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        w.writeheader()
        for r in sorted(result.rows, key=lambda row: row["Pvalue"]):
            w.writerow({**r, "Zscore": "NA" if r["Zscore"] is None else r["Zscore"]})
    package_root = Path(__file__).resolve().parents[1]
    for filename in ("CITATIONS.txt", "CITATIONS.bib"):
        shutil.copyfile(package_root / filename, path / filename)
    if progress:
        progress("Charting against the mouse DHS atlas (Manhattan PDF)...")
    write_manhattan(result, pdf, title or label)
    if progress:
        progress("Making the interactive HTML table...")
    html_report(result, label, path / "results.html", pdf.name)
    return pdf


def print_citations(out):
    print(f"""
================================================================
Thank you for using eFORGE-320K.

If you use eFORGE-320K in your research, please cite:
""")
    print(indent("""Breeze CE et al. (2016).
eFORGE: A Tool for Identifying Cell Type-Specific Signal in Epigenomic Data.
Cell Reports 17(8):2137-2150.
https://doi.org/10.1016/j.celrep.2016.10.059

Breeze CE et al. (2019).
eFORGE v2.0: updated analysis of cell type-specific signal in epigenomic data.
Bioinformatics 35(22):4767-4769.
https://doi.org/10.1093/bioinformatics/btz456

Breeze CE (2022).
Cell Type-Specific Signal Analysis in Epigenome-Wide Association Studies.
In: Epigenome-Wide Association Studies: Methods and Protocols
(ed. Guan, W.), 57-71 (Springer US).
https://doi.org/10.1007/978-1-0716-1994-0_5
Preprint: https://www.biorxiv.org/content/10.1101/2021.05.21.445209v1

Breeze CE et al. (2020).
Atlas and developmental dynamics of mouse DNase I hypersensitive sites.
bioRxiv, version 3. doi: 10.1101/2020.06.26.172718
https://www.biorxiv.org/content/10.1101/2020.06.26.172718v3""", "\t"))
    print(f"""
Full references: {out / 'CITATIONS.txt'}
BibTeX: {out / 'CITATIONS.bib'}
================================================================""")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "input", nargs="?", type=Path, help="File of probe IDs, one per line"
    )
    source.add_argument(
        "-f",
        "--f",
        dest="filename",
        type=Path,
        help="Alternative to the positional input",
    )
    source.add_argument("--probes", help="Comma-separated probe IDs")
    ap.add_argument("--format", choices=["probeid", "bed", "tabix"], default="probeid")
    ap.add_argument(
        "--reference",
        "--datadir",
        type=Path,
        default=DEFAULT_REFERENCE,
        help="Reference directory (default: build/mouse next to the source tree)",
    )
    ap.add_argument(
        "--universe", type=Path, help="All eligible tested probe IDs, one per line"
    )
    ap.add_argument(
        "--out", "--out-dir", "--out_dir", type=Path, help="New result directory"
    )
    ap.add_argument(
        "--label", help="Label for the chart PDF and compressed table (default: mouse)"
    )
    ap.add_argument(
        "--correction",
        "--adjust",
        type=str.upper,
        choices=("BY", "BH"),
        default="BY",
        help="FDR adjustment within each run: BY (default) or BH",
    )
    ap.add_argument(
        "--probability-mode",
        choices=("v2", "legacy"),
        default="v2",
        help="v2 adds one background hit and rounds to six decimal places. "
        "legacy reproduces the previous raw fraction.",
    )
    ap.add_argument(
        "--sampling", choices=("perl-v2", "equal-size"), default="perl-v2",
        help="perl-v2 excludes each probe only from its own draw and counts duplicate "
        "controls once per set (default). equal-size reproduces the previous mouse "
        "rule excluding all retained probes and drawing without replacement.",
    )
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument(
        "--seed", type=int, default=DEFAULT_SEED, help=f"Default: {DEFAULT_SEED}"
    )
    ap.add_argument(
        "--depletion", action="store_true", help="Use the lower binomial tail"
    )
    ap.add_argument(
        "--noproxy", action="store_true", help="Disable 1 kb proximity filtering"
    )
    ap.add_argument("--min-num-probes", "--min_num_probes", type=int, default=5)
    ap.add_argument(
        "--plot",
        action="store_true",
        help="Add ranked top-30 plots and table (matplotlib). The full Manhattan PDF is always included.",
    )
    args = ap.parse_args(argv)
    file = args.input or args.filename
    if not file and args.format != "probeid":
        ap.error("Use a file for coordinates")
    label = re.sub(r"\s+", "_", args.label if args.label is not None else "mouse")
    if not label or any(x in label for x in ("/", "\\", "\0")):
        ap.error("Choose a label without path separators")
    out = args.out or Path((file.stem if file else "mouse") + "_eforge")
    if out.exists():
        ap.error(f"Choose a new --out directory. Already exists: {out}")
    try:
        values = (
            read_input(file, args.format)
            if file
            else [x.strip() for x in args.probes.split(",") if x.strip()]
        )

        def log(message):
            print(f"[{time.ctime()}] {message}", flush=True)

        def report_filtering(audit):
            name = args.label or (file.name if file else "Unnamed")
            log(f"For {name}, {audit['input_rows']:,} DMPs provided, "
                  f"{audit['retained']:,} retained.")
            print(indent(format_probe_summary(audit), "    "))
            log("Loading the Mammal320K background...")

        log(f"SQLite version: {sqlite3.sqlite_version}")
        log("Processing input...")
        result = analyze(
            values,
            args.reference,
            on_filter=report_filtering,
            progress=log,
            reps=args.reps,
            seed=args.seed,
            depletion=args.depletion,
            proximity=not args.noproxy,
            universe=read_input(args.universe) if args.universe else None,
            minimum=args.min_num_probes,
            correction=args.correction,
            probability_mode=args.probability_mode,
            sampling=args.sampling,
        )
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent) as temp:
            stage = Path(temp) / "results"
            stage.mkdir()
            title = args.label or (file.name if file else label)
            log("Writing results and background tables...")
            pdf = write_results(result, stage, label, title=title, progress=log)
            if args.plot:
                log("Generating additional ranked plots...")
                if __package__:
                    from .plot_results import main as plot
                else:
                    from plot_results import main as plot
                plot(
                    [
                        "--correction",
                        args.correction,
                        "--results",
                        str(stage / "results.tsv"),
                        "--out",
                        str(stage / "figures"),
                        "--title",
                        "eFORGE-320K DHS " + result.audit["test"] + " · " + title,
                    ]
                )
            stage.rename(out)
    except (OSError, sqlite3.Error, ValueError, ImportError) as exc:
        ap.error(str(exc))
    audit = result.audit
    log("Done.")
    print(f"\n{audit['samples']} samples, {args.reps} replicates, seed {args.seed}.")
    if audit["zero_pvalue_samples"]:
        print(
            "Some tail probabilities are zero at numerical or sampling precision. "
            "Check the expected counts and run.json before interpreting them.",
            file=sys.stderr,
        )
    print(
        f"{sum(r['Qvalue'] <= 0.05 for r in result.rows)} samples at {audit['correction']} q <= 0.05. "
        f"Results: {out / 'results.html'}"
    )
    print(f"Manhattan plot: {out / pdf.name}")
    print_citations(out)


if __name__ == "__main__":
    main()
