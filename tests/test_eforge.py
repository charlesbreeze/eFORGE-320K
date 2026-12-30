"""Offline unit tests with synthetic probe IDs. No reference download required."""

import math
import sqlite3
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "mouse"))
import eforge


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
