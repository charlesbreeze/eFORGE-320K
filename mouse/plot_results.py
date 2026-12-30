#!/usr/bin/env python3
"""Readable static mouse eFORGE plot and complete HTML results table."""

import argparse
import csv
import gzip
import html
import math
import json
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--title", default="Mouse eFORGE: sample-specific DHS enrichment")
    ap.add_argument("--top", type=int, default=30)
    ap.add_argument(
        "--correction",
        type=str.upper,
        choices=["BY", "BH"],
        help="Method already used in input table. Defaults to adjacent run.json or legacy BY.",
    )
    args = ap.parse_args(argv)
    audit = args.results.parent / "run.json"
    method = args.correction or (
        json.loads(audit.read_text()).get("correction", "BY")
        if audit.is_file()
        else "BY"
    )
    name = {"BY": "Benjamini–Yekutieli", "BH": "Benjamini–Hochberg"}[method]
    if args.top < 1:
        ap.error("--top must be positive")
    with (
        gzip.open(args.results, "rt")
        if str(args.results).endswith(".gz")
        else open(args.results)
    ) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    rows.sort(key=lambda r: (float(r["Pvalue"]), r["Cell"], r["Accession"]))
    if not rows:
        ap.error("Empty result table")
    args.out.mkdir(parents=True, exist_ok=True)
    # Import only here: reference building and analysis do not require matplotlib.
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    chosen = rows[: args.top]
    fig, ax = plt.subplots(figsize=(10, max(5, len(chosen) * 0.25 + 1.8)))
    labels = [r["Cell"] + " | " + r["Accession"] for r in chosen]
    x = [-math.log10(max(float(r["Pvalue"]), 1e-300)) for r in chosen]
    colors = ["#b23a48" if float(r["Qvalue"]) <= 0.05 else "#426b8b" for r in chosen]
    ax.scatter(x, range(len(chosen)), c=colors, s=28, zorder=3)
    ax.set_yticks(range(len(chosen)), labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("−log₁₀ binomial P value")
    ax.set_xlim(left=0, right=max(1, max(x) * 1.1))
    ax.grid(axis="x", color="#e2e7eb", zorder=0)
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title(
        args.title
        + "\n"
        + f"Top {len(chosen)} of {len(rows)} sample profiles; red: {method}-adjusted q <= 0.05",
        fontsize=11,
        loc="left",
        pad=14,
    )
    fig.tight_layout()
    fig.savefig(args.out / "mouse_enrichment.pdf", bbox_inches="tight")
    fig.savefig(args.out / "mouse_enrichment.png", dpi=170, bbox_inches="tight")
    plt.close(fig)
    fields = list(rows[0])
    with open(args.out / "results.html", "w") as f:
        f.write(
            '<!doctype html><meta charset="utf-8"><title>Mouse eFORGE results</title><style>body{font:14px system-ui;margin:30px}table{border-collapse:collapse}th,td{border:1px solid #ddd;padding:6px;text-align:left}th{background:#e8eff5;position:sticky;top:0}td{max-width:500px;overflow-wrap:anywhere}</style>'
        )
        f.write(
            "<h1>"
            + html.escape(args.title)
            + "</h1><p>All "
            + str(len(rows))
            + " profiles. Ranked by binomial P value; Qvalue is "
            + name
            + " adjusted across the full dataset.</p><table><thead><tr>"
        )
        f.write(
            "".join("<th>" + html.escape(k) + "</th>" for k in fields)
            + "</tr></thead><tbody>"
        )
        for r in rows:
            f.write(
                "<tr>"
                + "".join("<td>" + html.escape(str(r[k])) + "</td>" for k in fields)
                + "</tr>"
            )
        f.write("</tbody></table>")
    if argv is None:
        print(args.out / "mouse_enrichment.pdf")


if __name__ == "__main__":
    main()
