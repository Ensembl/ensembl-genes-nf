#!/usr/bin/env python3

from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from urllib.parse import unquote


ROOT = Path(__file__).parents[1]


def load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


AGGREGATOR = load("aggregate_splice_junctions", ROOT / "bin/aggregate_splice_junctions.py")
GENE_MODELS = load("aggregate_gene_models", ROOT / "bin/aggregate_gene_models.py")
VALIDATOR = load("validate_aggregation_inputs", ROOT / "bin/validate_aggregation_inputs.py")


class AggregationHelpersTests(unittest.TestCase):
    @staticmethod
    def gene_model(chrom: str, start: int, transcript: str = "tx1", gene: str = "gene1") -> str:
        fields = [
            chrom, str(start), str(start + 10), transcript, "0", "+", str(start), str(start + 10),
            "0", "1", "10,", "0,", gene, "cmpl", "cmpl", "0,", "mRNA", gene, gene,
            "protein_coding",
        ]
        return "\t".join(fields) + "\n"

    def test_gene_models_namespace_run_local_ids_and_retain_conflicts(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "first.bed"
            second = root / "second.bed"
            output = root / "aggregate.bed"
            provenance = root / "provenance.tsv"
            first.write_text(self.gene_model("chr1", 10))
            second.write_text(self.gene_model("chr2", 20))

            GENE_MODELS.aggregate(
                [first, second], output, ["ERR1", "ERR2"], provenance
            )

            rows = [line.split("\t") for line in output.read_text().splitlines()]
            self.assertEqual(len(rows), 2)
            self.assertEqual({row[3] for row in rows}, {"ERR1__tx1", "ERR2__tx1"})
            self.assertEqual({row[12] for row in rows}, {"ERR1__gene1", "ERR2__gene1"})
            self.assertEqual({row[17] for row in rows}, {"ERR1__gene1", "ERR2__gene1"})
            self.assertEqual(len(provenance.read_text().splitlines()), 3)

    def test_gene_models_require_one_source_id_per_input(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "first.bed"
            first.write_text(self.gene_model("chr1", 10))
            with self.assertRaisesRegex(ValueError, "one source ID per input"):
                GENE_MODELS.aggregate([first], root / "aggregate.bed", [])

    def test_sums_support_and_caps_display_score(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "first.bed"
            second = root / "second.bed"
            output = root / "aggregate.bed"
            first.write_text("chr1\t10\t20\tj1\t1000\t+\t900\t2\tGT-AG\n")
            second.write_text("chr1\t10\t20\tj1\t1000\t+\t200\t3\tGT-AG\n")
            AGGREGATOR.aggregate([first, second], output)
            fields = output.read_text().strip().split("\t")
            self.assertEqual(fields[6:9], ["1100", "5", "GT-AG"])
            self.assertEqual(fields[4], "1000")

    def test_equal_sample_weights_support_and_rounds_to_bigbed_integers(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "first.bed"
            second = root / "second.bed"
            output = root / "aggregate.bed"
            first.write_text("chr1\t10\t20\tj1\t1000\t+\t5\t1\tGT-AG\n")
            second.write_text("chr1\t10\t20\tj1\t1000\t+\t4\t2\tGT-AG\n")
            AGGREGATOR.aggregate([first, second], output, AGGREGATOR.Decimal("2"))
            fields = output.read_text().strip().split("\t")
            self.assertEqual(fields[6:9], ["5", "2", "GT-AG"])

    def test_conflicting_motifs_are_detectable(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "first.bed"
            second = root / "second.bed"
            output = root / "aggregate.bed"
            first.write_text("chr1\t10\t20\tj1\t1000\t+\t1\t0\tGT-AG\n")
            second.write_text("chr1\t10\t20\tj1\t1000\t+\t1\t0\tGC-AG\n")
            with self.assertRaisesRegex(ValueError, "conflicting splice motifs"):
                AGGREGATOR.aggregate([first, second], output)

    def test_build_plan_expands_memberships_and_preserves_source_paths(self) -> None:
        fixture_dir = ROOT / "test"
        tracks = VALIDATOR.read_tsv(fixture_dir / "track_manifest.tsv")
        memberships = VALIDATOR.read_tsv(fixture_dir / "aggregation_manifest.tsv")
        plan, metadata, assemblies = VALIDATOR.build_plan(
            tracks,
            memberships,
            fixture_dir,
            {"coverage", "splice_junction"},
            False,
        )
        self.assertEqual(len(plan), 9)
        self.assertEqual(len(metadata), 2)
        self.assertEqual(assemblies, ["GCA_000000001.1"])
        coverage_row = next(row for row in plan if row["track_type"] == "coverage_forward")
        self.assertTrue(Path(coverage_row["track_path"]).is_absolute())
        self.assertEqual(coverage_row["source_path"], "source/run_1.bam")
        self.assertEqual(json.loads(unquote(coverage_row["metadata_json"])), {"tissue": "brain"})
        self.assertEqual(coverage_row["aggregation_method"], "raw")

    def test_build_plan_rejects_incompatible_coverage_normalization(self) -> None:
        fixture_dir = ROOT / "test"
        tracks = VALIDATOR.read_tsv(fixture_dir / "track_manifest.tsv")
        memberships = VALIDATOR.read_tsv(fixture_dir / "aggregation_manifest.tsv")
        tracks[1] = dict(tracks[1])
        tracks[1]["normalization_parameters"] = json.dumps(
            {"tool": "deepTools bamCoverage", "bin_size": 50, "normalization": "CPM", "strand": "reverse"}
        )
        with self.assertRaisesRegex(ValueError, "normalization differs"):
            VALIDATOR.build_plan(tracks, memberships, fixture_dir, {"coverage"}, False)

    def test_equal_sample_accepts_sample_level_inputs(self) -> None:
        fixture_dir = ROOT / "test"
        tracks = [dict(row) for row in VALIDATOR.read_tsv(fixture_dir / "track_manifest.tsv")]
        for row in tracks:
            row["entity_id"] = f"sample_{row['entity_id'].split('_', 1)[1]}"
            row["entity_type"] = "sample"
        memberships = [
            {
                "aggregate_id": "brain",
                "aggregate_type": "tissue",
                "source_entity_id": f"sample_{index}",
                "source_entity_type": "sample",
                "aggregate_label": "Brain",
                "aggregation_method": "equal_sample",
                "metadata_json": '{"tissue":"brain"}',
            }
            for index in (1, 2, 3)
        ]
        plan, _metadata, _assemblies = VALIDATOR.build_plan(
            tracks,
            memberships,
            fixture_dir,
            {"coverage", "splice_junction"},
            False,
        )
        self.assertEqual({row["aggregation_method"] for row in plan}, {"equal_sample"})

    def test_build_plan_honours_selected_track_type(self) -> None:
        fixture_dir = ROOT / "test"
        tracks = VALIDATOR.read_tsv(fixture_dir / "track_manifest.tsv")
        memberships = VALIDATOR.read_tsv(fixture_dir / "aggregation_manifest.tsv")
        plan, _metadata, _assemblies = VALIDATOR.build_plan(
            tracks,
            memberships,
            fixture_dir,
            {"splice_junction"},
            False,
        )
        self.assertEqual({row["track_type"] for row in plan}, {"splice_junction"})

    def test_build_plan_rejects_aggregate_id_sanitization_collision(self) -> None:
        fixture_dir = ROOT / "test"
        tracks = VALIDATOR.read_tsv(fixture_dir / "track_manifest.tsv")
        memberships = VALIDATOR.read_tsv(fixture_dir / "aggregation_manifest.tsv")
        memberships = [dict(row) for row in memberships]
        memberships[0]["aggregate_id"] = "sample/a"
        memberships[1]["aggregate_id"] = "sample_a"
        with self.assertRaisesRegex(ValueError, "collide after sanitization"):
            VALIDATOR.build_plan(tracks, memberships, fixture_dir, {"coverage"}, False)

    def test_equal_sample_requires_sample_sources(self) -> None:
        fixture_dir = ROOT / "test"
        tracks = VALIDATOR.read_tsv(fixture_dir / "track_manifest.tsv")
        memberships = VALIDATOR.read_tsv(fixture_dir / "aggregation_manifest.tsv")
        memberships[0] = dict(memberships[0])
        memberships[0]["aggregation_method"] = "equal_sample"
        with self.assertRaisesRegex(ValueError, "requires source_entity_type=sample"):
            VALIDATOR.build_plan(tracks, memberships, fixture_dir, {"coverage"}, False)


if __name__ == "__main__":
    unittest.main()
