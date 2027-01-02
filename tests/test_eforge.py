"""Offline unit tests with synthetic probe IDs. No reference download required."""

import json
import math
import subprocess
import tempfile
import sqlite3
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "mouse"))
import eforge


class CitationTests(unittest.TestCase):
    def test_citations_match_readme(self):
        root = Path(__file__).resolve().parents[1]
        refs = (root / "CITATIONS.txt").read_text(encoding="utf-8").split("\n\n", 1)[1]
        readme = (root / "README.md").read_text(encoding="utf-8")
        citations = readme.rsplit("## CITING ", 1)[1]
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

    def test_packaged_example_citations(self):
        root = Path(__file__).resolve().parents[1]
        if not (root / "example.txt").is_file() or not (eforge.DEFAULT_REFERENCE / "eforge_1.2.db").is_file():
            self.skipTest("Requires the HPC example and database")
        with tempfile.TemporaryDirectory() as temp:
            run = subprocess.run(
                [sys.executable, str(root / "mouse" / "eforge.py"), str(root / "example.txt"),
                 "--reps", "10", "--out", "results"],
                cwd=temp, capture_output=True, text=True, check=True,
            )
            self.assertIn("100 unique probes retained, 3 nearby, 0 unknown or excluded.", run.stdout)
            audit = json.loads((Path(temp) / "results" / "run.json").read_text())
            self.assertEqual(len(audit["proximity_removed"]), 3)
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

    def test_only_retained_probes_are_excluded(self):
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
