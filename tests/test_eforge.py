"""Offline tests with synthetic probe IDs and the liver example. No reference download required."""

import csv
import json
import math
import subprocess
import tempfile
import sqlite3
import unittest
import zlib
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "mouse"))
import eforge


EXAMPLE = "liver_hypomethylated_tDMPs_limma_BH_adjP_lt_1e-30_generated_from_Wanding_Zhou_et_al_Cell_Genomics_2022_GSE184410.txt"

class CitationTests(unittest.TestCase):
    def test_citations_match_readme(self):
        root = Path(__file__).resolve().parents[1]
        refs = (root / "CITATIONS.txt").read_text(encoding="utf-8").split("\n\n", 1)[1]
        readme = (root / "README.md").read_text(encoding="utf-8")
        citations = readme.rsplit("## Citing ", 1)[1]
        self.assertIn("(CITATIONS.bib", citations)
        papers = refs.strip().split("\n\n")[1:]
        self.assertEqual(len(papers), 4)
        bullets = [line for line in citations.splitlines() if line.startswith("- ")]
        self.assertEqual(bullets, ["- " + paper for paper in papers])
        self.assertIn("2020.06.26.172718v3", refs)

    def test_bibtex_references(self):
        root = Path(__file__).resolve().parents[1]
        bib = (root / "CITATIONS.bib").read_text(encoding="utf-8")
        self.assertEqual(sum(line.startswith("@") for line in bib.splitlines()), 4)
        for doi in ("10.1016/j.celrep.2016.10.059", "10.1093/bioinformatics/btz456",
                    "10.1007/978-1-0716-1994-0_5", "10.1101/2020.06.26.172718"):
            self.assertIn("{" + doi + "}", bib)
        self.assertIn("2020.06.26.172718v3", bib)

    def test_liver_example_ids(self):
        root = Path(__file__).resolve().parents[1]
        example = (root / EXAMPLE).read_bytes()
        self.assertEqual(example, (root / "example.txt").read_bytes())
        self.assertEqual(len(example.splitlines()), 195)
        self.assertEqual(len(set(example.splitlines())), 195)
        with (root / "liver_tDMPs_selection.tsv").open() as f:
            selected = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([row["Input_probe"] for row in selected], example.decode().splitlines())
        adjusted = [float(row["BH_adjusted_P"]) for row in selected]
        self.assertEqual(adjusted, sorted(adjusted))
        self.assertTrue(all(0 <= p < 1e-30 for p in adjusted))
        self.assertEqual(len({row["ID"] for row in selected}), 195)
        for row in selected:
            self.assertEqual(row["Liver_direction"], "Hypomethylated")
            self.assertLess(float(row["mean_liver"]), float(row["next_mean"]))
            self.assertLessEqual(float(row["P_max"]), float(row["BH_adjusted_P"]))
            self.assertIn(row["Input_probe"], row["GEO_assays_at_position"].split(","))

    def test_packaged_liver_example_and_citations(self):
        root = Path(__file__).resolve().parents[1]
        if not (eforge.DEFAULT_REFERENCE / "eforge_1.2.db").is_file():
            self.skipTest("Requires the HPC example and database")
        with tempfile.TemporaryDirectory() as temp:
            run = subprocess.run(
                [sys.executable, str(root / "mouse" / "eforge.py"), str(root / EXAMPLE),
                 "--out", "results"],
                cwd=temp, capture_output=True, text=True, check=True,
            )
            self.assertIn("195 DMPs provided, 176 retained.", run.stdout)
            self.assertIn("Running the analysis with 176 DMPs...", run.stdout)
            stages = ["SQLite version:", "Processing input...", "Applying proximity filter...",
                      "Loading the ", "Running the analysis", "All repetitions done.",
                      "Calculating p-values...", "Writing results and background tables...",
                      "Charting against", "Making the interactive HTML table...", "Done."]
            offsets = [run.stdout.index(message) for message in stages]
            self.assertEqual(offsets, sorted(offsets))
            page = (Path(temp) / "results" / "results.html").read_text()
            for text, count in [
                ("Input probes supplied", 195), ("Unknown or excluded input rows", 0),
                ("Duplicate probes removed", 0), ("Unique probes recognized on Mammal320K", 195),
                ("Filtered for proximity to other probes (1,000 bp)", 19),
                ("Probes retained for analysis", 176),
            ]:
                self.assertIn(f"{text}: {count}", " ".join(run.stdout.split()))
                self.assertIn(f"{text}: <b>{count}</b>", page)
            audit = json.loads((Path(temp) / "results" / "run.json").read_text())
            self.assertIn("282,744 eligible cytosines", page)
            self.assertEqual(audit["sampling"], "perl-v2")
            self.assertEqual(audit["background_trials"], sum(audit["background_set_sizes"]))
            self.assertEqual(audit["repeated_draws_collapsed"], 79)
            self.assertEqual(audit["background_draws"], 176000)
            self.assertEqual(audit["input_rows"], 195)
            self.assertEqual(audit["retained"], 176)
            self.assertEqual(len(audit["proximity_removed"]), 19)
            self.assertIn("14 samples at BY q <= 0.05", run.stdout)
            chart, = (Path(temp) / "results").glob("*.chart.pdf")
            stream = zlib.decompress(chart.read_bytes().split(b"stream\n", 1)[1])
            self.assertIn(b"Each point is one biosample.", stream)
            with (Path(temp) / "results" / "results.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 197)
            hits = [r for r in rows if float(r["Qvalue"]) <= 0.05]
            self.assertEqual(len(hits), 14)
            self.assertEqual(sum(r["Cell"] == "mLiver" for r in hits), 14)
            self.assertEqual(hits[0]["File"], "mLiver-DS14605")
            self.assertEqual(int(hits[0]["Observed"]), 68)
            for filename in ("CITATIONS.txt", "CITATIONS.bib"):
                with self.subTest(filename=filename):
                    cited = Path(temp) / "results" / filename
                    self.assertEqual(cited.read_bytes(), (root / filename).read_bytes())
                    self.assertIn(str(Path("results") / filename), run.stdout)
            self.assertIn("Thank you for using eFORGE-320K.", run.stdout)
            block = run.stdout.split("please cite:\n\n", 1)[1].split("\n\nFull references:", 1)[0]
            self.assertEqual(block.count("\tBreeze CE"), 4)
            for line in block.splitlines():
                if line:
                    self.assertTrue(line.startswith("\t") and not line[1:].startswith("\t"))
            for doi in ("10.1016/j.celrep.2016.10.059", "10.1093/bioinformatics/btz456",
                        "10.1007/978-1-0716-1994-0_5", "10.1101/2020.06.26.172718v3"):
                self.assertIn(doi, run.stdout)


class ProbeTests(unittest.TestCase):
    def setUp(self):
        self.db = sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.executescript("""
          CREATE TABLE probe_alias(array_id,alias,probe_id);
          CREATE TABLE probe_mapping(probe_mapping_id,probe_id,chr_name,position);
          CREATE TABLE probe_annotation(array_id,probe_id,gene_group,cgi_group);
          CREATE TABLE proxy_filter(array_id,probe_id,proxy_probes);
          CREATE TABLE probe_bitstring(array_id,probe_id,dataset_id,bit);
          INSERT INTO probe_alias VALUES (1,'a_1','a'),(1,'a_2','a');
          INSERT INTO probe_mapping VALUES (1,'a','chr1',1),(1,'b','chr1',1001),(1,'c','chr1',1002);
          INSERT INTO probe_annotation VALUES (1,'a','Body','Island'),(1,'b','Body','Island'),(1,'c','Body','Island');
          INSERT INTO proxy_filter VALUES (1,'a','b'),(1,'b','a|c'),(1,'c','b');
          INSERT INTO probe_bitstring VALUES (1,'a',1,'01'),(1,'b',1,'00'),(1,'c',1,'11');
        """)

    def test_aliases_coordinates_and_neighbours(self):
        probes, unknown = eforge.identify(
            self.db, ["c", "b", "a_1", "a_2", "a_1", ("chr1", 1), "unknown"], 1, 1
        )
        self.assertEqual(unknown, ["unknown"])
        self.assertEqual(probes, {"a", "b", "c"})
        self.assertEqual(eforge.filter_neighbours(self.db, probes, 1), {"b": "a"})

    def test_duplicate_aliases_and_unknown_rows(self):
        values = ["a_1", "a_2", "a_1", ("chr1", 1), "b", "c", "bad", "bad"]
        ids, unknown, unmatched = eforge.identify_rows(self.db, values, 1, 1)
        self.assertEqual(ids, {"a", "b", "c"})
        self.assertEqual(unknown, ["bad"])
        self.assertEqual(unmatched, 2)
        self.assertEqual(len(values) - unmatched - len(ids), 3)

    def test_perl_sampler(self):
        from collections import defaultdict
        key = ("Body", "Island")
        positions = defaultdict(list)
        pools, needed, _ = eforge.packed_bins(
            self.db, 1, 1, {"a", "c"}, None, 2, 1, positions=positions
        )
        self.assertEqual(positions[key], [0, 2])
        self.assertEqual(len(pools[key]), 3)
        # Two input probes in a two-probe bin must swap, never self-match.
        self.assertEqual(eforge.perl_draw_counts({key: [1, 2]}, {key: [0]}, 12, 3),
                         ([2] * 12, [1] * 12))
        self.assertEqual(eforge.perl_draw_counts({key: [1, 2]}, {key: [0, 1]}, 12, 3),
                         ([3] * 12, [2] * 12))
        # Identical bitstrings at distinct targets must stay distinct.
        x, sizes = eforge.perl_draw_counts({key: [1] * 4}, {key: [0, 1]}, 100, 3)
        self.assertEqual(x, sizes)
        self.assertEqual(set(sizes), {1, 2})
        with self.assertRaisesRegex(ValueError, "No other eligible probe"):
            eforge.perl_draw_counts({key: [1]}, {key: [0]}, 2, 3)

    def test_equal_size_only_retained_probes_are_excluded(self):
        pools, needed, bits = eforge.packed_bins(self.db, 1, 1, {"a", "c"}, None, 2, 1)
        self.assertEqual(bits, {"a": "01", "c": "11"})
        self.assertEqual(pools[("Body", "Island")], [0])
        self.assertEqual(needed[("Body", "Island")], 2)
        with self.assertRaises(ValueError):
            eforge.draw_counts(pools, needed, 3, 42)

    def test_sampling_restores_bins_and_draws_without_replacement(self):
        key = ("Body", "Island")
        pools = {key: [1, 2, 4, 8]}
        draws = eforge.draw_counts(pools, {key: 2}, 100, 7)
        self.assertTrue(all(x.bit_count() == 2 for x in draws))
        self.assertEqual(pools[key], [1, 2, 4, 8])
        self.assertEqual(draws, eforge.draw_counts(pools, {key: 2}, 100, 7))

    def test_probability_and_tail(self):
        self.assertEqual(eforge.background_probability(1, 6), 0.333333)
        self.assertEqual(eforge.background_probability(15, 15), 1.0)
        p = 0.2
        direct = sum(
            math.comb(15, i) * p**i * (1 - p) ** (15 - i) for i in range(5, 16)
        )
        self.assertAlmostEqual(eforge.profile_pvalue(5, 15, p), direct)

    def test_adjustment(self):
        for method, factor in [("BH", 1), ("BY", 1.5)]:
            got = eforge.adjust_fdr([0.03, 0.1], method)
            self.assertAlmostEqual(got[0], 0.06 * factor)
            self.assertAlmostEqual(got[1], 0.1 * factor)


if __name__ == "__main__":
    unittest.main()
