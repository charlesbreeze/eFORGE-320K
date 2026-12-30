"""Classic mouse eFORGE tissue plot, rendered offline as a one-page vector PDF.

Only the Python standard library is needed on the analysis machine. All plotting
uses the in-memory, unrounded results. The display order never reorders the
analysis rows or their matched background vectors.
"""

import itertools
import math
import zlib


# Navigation groups for the mm10 DHS atlas. Keep the original File identifier
# under every point, including stage, replicate and accession.
_GROUPS = {
    "Adipose": "mFatPad mGenitalFatPad 3T3_L1_Adipocytes 3T3_L1_PreAdipocytes",
    "Blood / immune": "mB mCD19 mATn mATr mTN mTR mTreg mSpleen mThymus thymus",
    "Brain / neural tube": "forebrain hindbrain midbrain mBrain mCerebrum mCerebellum mfBrain neuraltube",
    "Cell lines / other": (
        "CH12 E14 MEL MLL_AF9 MN1 PMTPU_10c PMTPU_10i R1 ZhBTc4 m3134 "
        "m416B mA20 mCD1 mCJ7 mESC_FIKO mESC_F4WT mFibroblast mGER mNIH_3T3 mPATSKI"
    ),
    "Craniofacial": "craniofacial",
    "Embryo": "embryo mMesoderm yolksac",
    "Gut": "intestine mIntestine_Large mStomach",
    "Heart": "heart mHeart",
    "Kidney": "mKidney",
    "Limb": "limb mForelimbBuds mHindlimbsBuds",
    "Liver": "mLiver mfLiver",
    "Lung": "lung mLung",
    "Muscle": "mMuscle_Skeletal",
    "Retina": "retina mRetina Muller_Retina_Glia",
}
_ORDER = {
    key: (i, j, group)
    for i, (group, names) in enumerate(_GROUPS.items())
    for j, key in enumerate(names.split())
}


def _order(row):
    name = row["File"]
    group = _ORDER.get(name.partition("-")[0], (len(_GROUPS), 0, "Other profiles"))
    return (*group, name)


# Standard PDF Helvetica and Helvetica-Bold advance widths (ASCII 32..126,
# units of 1/1000 em), measured with ReportLab at development time.
_WIDTHS = (
    (
        278,
        278,
        355,
        556,
        556,
        889,
        667,
        191,
        333,
        333,
        389,
        584,
        278,
        333,
        278,
        278,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        278,
        278,
        584,
        584,
        584,
        556,
        1015,
        667,
        667,
        722,
        722,
        667,
        611,
        778,
        722,
        278,
        500,
        667,
        556,
        833,
        722,
        778,
        667,
        778,
        722,
        667,
        611,
        722,
        667,
        944,
        667,
        667,
        611,
        278,
        278,
        278,
        469,
        556,
        333,
        556,
        556,
        500,
        556,
        556,
        278,
        556,
        556,
        222,
        222,
        500,
        222,
        833,
        556,
        556,
        556,
        556,
        333,
        500,
        278,
        556,
        500,
        722,
        500,
        500,
        500,
        334,
        260,
        334,
        584,
    ),
    (
        278,
        333,
        474,
        556,
        556,
        889,
        722,
        238,
        333,
        333,
        389,
        584,
        278,
        333,
        278,
        278,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        556,
        333,
        333,
        584,
        584,
        584,
        611,
        975,
        722,
        722,
        722,
        722,
        667,
        611,
        778,
        722,
        278,
        556,
        722,
        611,
        833,
        722,
        778,
        667,
        778,
        722,
        667,
        611,
        722,
        667,
        944,
        667,
        667,
        611,
        333,
        278,
        333,
        584,
        556,
        333,
        556,
        611,
        556,
        611,
        556,
        333,
        611,
        611,
        278,
        278,
        556,
        278,
        889,
        611,
        611,
        611,
        611,
        389,
        556,
        333,
        611,
        556,
        778,
        556,
        556,
        500,
        389,
        280,
        389,
        584,
    ),
)


def _width(text, bold=False):
    widths = _WIDTHS[bold]
    return sum(widths[ord(c) - 32] if " " <= c <= "~" else 1000 for c in text) / 1000


def _save_pdf(path, width, commands):
    """Write a single PDF page with two built-in fonts and one compressed stream."""
    stream = zlib.compress("\n".join(commands).encode("cp1252", "replace"))
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        (
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {width} 825] "
            "/Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>"
        ).encode(),
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>",
        f"<< /Length {len(stream)} /Filter /FlateDecode >>\nstream\n".encode()
        + stream
        + b"\nendstream",
    ]
    with path.open("wb") as f:
        f.write(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        offsets = []
        for i, obj in enumerate(objects, 1):
            offsets.append(f.tell())
            f.write(f"{i} 0 obj\n".encode() + obj + b"\nendobj\n")
        xref = f.tell()
        count = len(objects) + 1
        f.write(f"xref\n0 {count}\n0000000000 65535 f \n".encode())
        for offset in offsets:
            f.write(f"{offset:010d} 00000 n \n".encode())
        f.write(
            f"trailer\n<< /Size {count} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
        )


# A unit circle in PDF path coordinates, scaled for each data or legend marker.
_CIRCLE = (
    "1 0 m 1 .552285 .552285 1 0 1 c -.552285 1 -1 .552285 -1 0 c "
    "-1 -.552285 -.552285 -1 0 -1 c .552285 -1 1 -.552285 1 0 c h"
)
_TRIANGLE = "0 1.2 m -1 -.75 l 1 -.75 l h"
_INK, _GRAY, _SEPARATOR = ".08 .18 .27", ".27 .36 .43", ".59 .39 .25"


def _color(q):
    if q <= 0.01:
        return "1 0 0"
    return "1 .509804 .670588" if q <= 0.05 else "1 1 1"


def _axis(pvalues):
    # Reserve a little headroom above the highest finite score. Zero P values
    # need a separate symbol rather than an arbitrary finite significance.
    maximum = max((-math.log10(p) for p in pvalues if p > 0), default=0)
    target = max(1.0, maximum * 1.045) / 7
    scale = 10 ** math.floor(math.log10(target))
    step = next(
        k * scale for k in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if k * scale >= target
    )
    return step, math.ceil(7 * target / step)


def write_manhattan(result, path, label):
    """Write a tissue-grouped chart of all profiles for enrichment or depletion."""
    rows = sorted(result.rows, key=_order)
    meta = result.audit
    count = len(rows)
    width = max(1500, 100 + 10 * count)
    left, right, bottom, top = 73, width - 27, 221, 685
    dx = (right - left) / count
    commands = []

    def text(
        x, y, value, size, color=_INK, bold=False, anchor=0, vertical=False, limit=None
    ):
        value = " ".join(str(value).splitlines())
        ems = _width(value, bold)
        if limit and ems:
            size = min(size, limit / ems)
        offset = anchor * ems * size
        if vertical:
            y -= offset
        else:
            x -= offset
        matrix = "0 1 -1 0" if vertical else "1 0 0 1"
        escaped = value.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        commands.append(
            f"BT /F{1 + bold} {size:.3f} Tf {color} rg {matrix} "
            f"{x:.3f} {y:.3f} Tm ({escaped}) Tj ET"
        )

    def line(x1, y1, x2, y2, color, weight=0.6, dashed=False):
        dash = "[4 4] 0 d" if dashed else ""
        commands.append(
            f"q {color} RG {weight} w {dash} {x1:.3f} {y1:.3f} m "
            f"{x2:.3f} {y2:.3f} l S Q"
        )

    def marker(x, y, q, radius=3.55, zero=False):
        border, weight = (
            (".125 .125 .125", 0.85) if q <= 0.05 else (".27451 .509804 .705882", 1.25)
        )
        shape = _TRIANGLE if zero else _CIRCLE
        commands.append(
            f"q {radius} 0 0 {radius} {x:.4f} {y:.4f} cm {weight / radius:.5f} w "
            f"{border} RG {_color(q)} rg {shape} B Q"
        )

    text(
        left,
        795,
        "eFORGE-320K     /     DNase I hypersensitive sites     /     mm10",
        13,
        "0 .42 .44",
        True,
    )
    title = f"{label}  /  DHS {meta['test']}"
    text(left, 757, title, 27, bold=True, limit=right - left - 405)
    significant = sum(r["Qvalue"] <= 0.05 for r in rows)
    text(
        left,
        732,
        f"{meta['retained']:,} of {meta['input_rows']:,} input sites retained     |     "
        f"{meta['replicates']:,} matched backgrounds     |     "
        f"{significant} of {count} profiles at q <= 0.05",
        14,
        _GRAY,
    )
    name = {"BY": "Benjamini-Yekutieli", "BH": "Benjamini-Hochberg"}[
        meta.get("correction", "BY")
    ]
    text(right, 786, f"{name} FDR across {count} profiles", 14, bold=True, anchor=1)
    for offset, q, key in [
        (365, 0.01, "q <= 0.01"),
        (244, 0.05, "0.01 < q <= 0.05"),
        (87, 1, "q > 0.05"),
    ]:
        marker(right - offset, 758, q, radius=5.3)
        text(right - offset + 13, 753, key, 13.5)
    line(left, 719, right, 719, ".74 .81 .83", 0.95)

    index = 0
    for group, members in itertools.groupby(rows, key=lambda r: _order(r)[2]):
        n = sum(1 for _ in members)
        x = left + index * dx
        center = x + n * dx / 2
        if index:
            line(x, bottom, x, top + 27, _SEPARATOR, 0.72, True)
        space = n * dx - 4
        if _width(group, True) * 8 <= space:
            text(center, top + 10, group, 12, _SEPARATOR, True, anchor=0.5, limit=space)
        elif group == "Craniofacial":
            text(
                center,
                top + 16,
                "Cranio-",
                9,
                _SEPARATOR,
                True,
                anchor=0.5,
                limit=space,
            )
            text(
                center, top + 6, "facial", 9, _SEPARATOR, True, anchor=0.5, limit=space
            )
        else:
            text(
                center + 3,
                top + 16,
                group,
                8,
                _SEPARATOR,
                True,
                anchor=0.5,
                vertical=True,
                limit=29,
            )
        index += n

    zeros = any(r["Pvalue"] == 0 for r in rows)
    step, ticks = _axis(r["Pvalue"] for r in rows)
    baseline = bottom + 7
    span = top - baseline - (18 if zeros else 0)
    for j in range(ticks + 1):
        y = baseline + j * span / ticks
        line(left, y, right, y, ".79 .84 .86")
        text(left - 12, y - 4.5, f"{j * step:g}", 13, _GRAY, anchor=1)
    commands.append(
        f"q {_INK} RG .85 w {left} {bottom} {right - left} {top - bottom} re S Q"
    )
    text(
        23,
        (top + bottom) / 2,
        "-log10 (binomial P value)",
        16,
        bold=True,
        anchor=0.5,
        vertical=True,
    )
    for i, row in enumerate(rows):
        x = left + (i + 0.5) * dx
        p = row["Pvalue"]
        y = top - 7 if p == 0 else baseline - math.log10(p) * span / (step * ticks)
        marker(x, y, row["Qvalue"], zero=(p == 0))
        line(x, bottom - 3, x, bottom, _GRAY)
        text(
            x + 3,
            bottom - 7,
            row["File"],
            8.75,
            anchor=1,
            vertical=True,
            limit=bottom - 62,
        )

    line(left, 50, right, 50, ".74 .81 .83", 0.95)
    best = min(rows, key=lambda r: r["Pvalue"])
    text(
        left,
        24,
        f"Lowest P     {best['File']}      /      {best['Observed']} observed      /      "
        f"{best['Expected']:.3f} expected      /      q = {best['Qvalue']:.3g}",
        13,
        bold=True,
        limit=(right - left) * 0.53,
    )
    note = (
        "Triangles indicate P = 0 at numerical or sampling precision. Check expected counts."
        if zeros
        else "Each point is one atlas profile. Group headings aid navigation only."
    )
    text(right, 24, note, 12, _GRAY, anchor=1, limit=(right - left) * 0.44)
    _save_pdf(path, width, commands)
