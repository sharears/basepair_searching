import sys
import tempfile
import unittest
from pathlib import Path

import duckdb
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from database_overview import (PAIRS, FAMILIES, cell_predicate, load_overview, selected_cell,
                               method_chart, heatmap_chart, heatmap_table, heatmap_png,
                               PALETTES, DEFAULT_PALETTE, count_label_color)


class DatabaseOverviewTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.bp_file = str(Path(self.temp.name) / "bp.parquet")
        self.meta_file = str(Path(self.temp.name) / "meta.parquet")
        rows = [
            ("P1", "A", "U", "cWH"), ("P1", "A", "U", "cHW"),
            ("P2", "U", "A", "cHW"), ("P2", "A", "U", "tSW"),
            ("P3", "A", "A", None), ("P3", "A", "A", "."),
            ("P4", "A", "A", "cW?"), ("P4", "A", "A", "--"),
            ("P5", "G", "G", "tHH"), ("P5", "a", "G", "cWW"),
            ("P6", "G", "C", "cWW"), ("P7", "C", "G", "cWW"),
            ("P8", "C", "C", "tSH"), ("P8", "A", "G", " tHS "),
        ]
        pd.DataFrame(rows, columns=["PDB_ID", "res_ID_res1", "res_ID_res2", "LW"]).to_parquet(self.bp_file)
        meta = [
            ("P1", "X-RAY DIFFRACTION"), ("P1", "X-RAY DIFFRACTION"),
            ("P2", "ELECTRON MICROSCOPY"), ("P2", None),
            ("P3", "SOLUTION NMR"), ("P4", "X-RAY DIFFRACTION"),
            ("P4", "ELECTRON MICROSCOPY"), ("P5", "NEUTRON DIFFRACTION"),
            ("P6", None), ("P8", "X-RAY DIFFRACTION; SOLUTION NMR"),
            ("P9", "X-RAY DIFFRACTION"), # metadata only
        ]
        pd.DataFrame(meta, columns=["resolved_pdb_id", "experimental_method"]).to_parquet(self.meta_file)

    def tearDown(self):
        self.temp.cleanup()

    def test_heatmap_exact_counts_and_predicates(self):
        _, cells = load_overview(self.bp_file, self.meta_file)
        self.assertEqual(len(cells), 208)
        self.assertEqual(int(cells.observations.sum()), 13)
        counts = cells.set_index(["pair", "family"]).observations
        self.assertEqual(counts["A-U", "cWH"], 2)
        self.assertEqual(counts["U-A", "cWH"], 1)
        self.assertEqual(counts["A-A", "Unidentified"], 4)
        self.assertEqual(counts["A-U", "tWS"], 1)
        self.assertEqual(counts["C-C", "tHS"], 1)
        # Verify count/search equality for every populated and empty cell.
        with duckdb.connect() as db:
            for family in FAMILIES:
                for pair in PAIRS:
                    predicate, args = cell_predicate(pair, family)
                    count = db.execute(f"SELECT COUNT(*) FROM read_parquet(?) WHERE {predicate}",
                                       [self.bp_file, *args]).fetchone()[0]
                    self.assertEqual(count, counts[pair, family], (pair, family))

    def test_method_counts_structure_not_chain(self):
        methods, _ = load_overview(self.bp_file, self.meta_file)
        counts = dict(zip(methods.method, methods.structures))
        self.assertEqual(sum(counts.values()), 8)
        self.assertEqual(counts["X-ray crystallography"], 1)
        self.assertEqual(counts["Electron microscopy (EM / cryo-EM)"], 1)
        self.assertEqual(counts["NMR"], 1)
        self.assertEqual(counts["Multiple methods"], 2)
        self.assertEqual(counts["Other methods"], 1)
        self.assertEqual(counts["Unidentified"], 2)

    def test_chart_selection_spec(self):
        methods, cells = load_overview(self.bp_file, self.meta_file)
        method_chart(methods).to_dict()
        spec = heatmap_chart(cells).to_dict()
        self.assertEqual(spec["params"][0]["name"], "heatmap_cell")
        self.assertEqual(spec["params"][0]["select"]["fields"], ["pair", "family"])
        self.assertEqual(spec["encoding"]["x"]["sort"], list(PAIRS))
        self.assertEqual(spec["encoding"]["y"]["sort"], list(FAMILIES))

    def test_count_labels_preserve_cell_selection(self):
        _, cells = load_overview(self.bp_file, self.meta_file)
        plain = heatmap_chart(cells).to_dict()
        self.assertNotIn("layer", plain)
        labeled = heatmap_chart(cells, show_counts=True).to_dict()
        self.assertEqual(labeled["params"][0]["name"], "heatmap_cell")
        self.assertEqual(labeled["params"][0]["select"]["fields"], ["pair", "family"])
        self.assertEqual(labeled["layer"][0]["mark"]["type"], "rect")
        self.assertEqual(labeled["layer"][1]["mark"]["type"], "text")
        self.assertEqual(labeled["layer"][1]["encoding"]["text"]["field"], "observations")
        self.assertEqual(labeled["layer"][1]["encoding"]["text"]["format"], ",d")
        self.assertFalse(labeled["layer"][1]["mark"]["aria"])

    def test_table_preserves_every_cell(self):
        _, cells = load_overview(self.bp_file, self.meta_file)
        matrix = heatmap_table(cells)
        self.assertEqual(matrix.shape, (13, 16))
        self.assertEqual(tuple(matrix.columns), PAIRS)
        self.assertEqual(tuple(matrix.index), FAMILIES)
        self.assertEqual(int(matrix.to_numpy().sum()), int(cells.observations.sum()))
        for cell in cells.itertuples():
            self.assertEqual(matrix.loc[cell.family, cell.pair], cell.observations)

    def test_palettes_and_full_legend(self):
        _, cells = load_overview(self.bp_file, self.meta_file)
        for name, colors in PALETTES.items():
            for show_counts in (False, True):
                spec = heatmap_chart(cells, show_counts, name).to_dict()
                encoding = (spec["layer"][0] if show_counts else spec)["encoding"]
                self.assertEqual(encoding["color"]["scale"]["range"], list(colors))
                self.assertEqual(encoding["color"]["scale"]["type"], "symlog")
                self.assertEqual(encoding["color"]["legend"]["title"], "Observations (log-like scale)")
                self.assertGreaterEqual(encoding["color"]["legend"]["titleLimit"], 500)
                self.assertEqual(spec["params"][0]["select"]["fields"], ["pair", "family"])
            self.assertEqual(count_label_color(0, 10000, colors), "#FFFFFF")
            self.assertEqual(count_label_color(10000, 10000, colors), "#000000")

    def test_png_export_matches_selected_chart(self):
        _, cells = load_overview(self.bp_file, self.meta_file)
        for show_counts, palette in ((False, DEFAULT_PALETTE), (True, "Inferno")):
            result = heatmap_png(cells, show_counts, palette)
            self.assertTrue(result.startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertGreater(len(result), 1000)

    def test_selection_payload(self):
        self.assertEqual(selected_cell({"selection": {"heatmap_cell": {
            "pair": ["A-U"], "family": ["cWH"]}}}), ("A-U", "cWH"))
        self.assertEqual(selected_cell({"selection": {"heatmap_cell": [
            {"pair": "G-G", "family": "Unidentified"}]}}), ("G-G", "Unidentified"))
        self.assertIsNone(selected_cell({"selection": {"heatmap_cell": {}}}))
        self.assertIsNone(selected_cell({"selection": {"heatmap_cell": [
            {"pair": "A-X", "family": "cWW"}]}}))

    def test_invalid_cell_rejected(self):
        with self.assertRaises(ValueError):
            cell_predicate("A-X", "cWW")
        with self.assertRaises(ValueError):
            cell_predicate("A-A", "not a family")


if __name__ == "__main__":
    unittest.main()
