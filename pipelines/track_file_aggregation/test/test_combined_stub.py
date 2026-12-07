"""Opt-in real Nextflow regressions; these test wiring, not binary processing."""
import csv
import os
from pathlib import Path
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = Path(__file__).resolve().parent


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


@pytest.mark.skipif(os.environ.get('RUN_NEXTFLOW_STUB_TESTS') != '1', reason='set RUN_NEXTFLOW_STUB_TESTS=1')
@pytest.mark.parametrize('shared_source', [False, True])
def test_combined_all_products_reach_reports(tmp_path, shared_source):
    membership = tmp_path/'membership.tsv'
    text = (FIXTURES/'aggregation_manifest.tsv').read_text()
    if shared_source:
        text += 'sample_b\tsample\trun_1\trun\tSample B\traw\t{"tissue":"liver"}\n'
    membership.write_text(text)
    config = tmp_path/'stub.config'
    config.write_text('singularity.enabled = false\n')
    out = tmp_path/'results'
    result = subprocess.run(['nextflow', '-c', str(config), 'run',
        str(ROOT/'pipelines/track_file_aggregation/main.nf'), '-profile', 'test', '-stub-run',
        '--track_types', 'all', '--track_manifest', str(FIXTURES/'track_manifest.tsv'),
        '--aggregation_manifest', str(membership), '--chrom_sizes', str(FIXTURES/'chrom.sizes'),
        '--outdir', str(out), '-work-dir', str(tmp_path/'work')], cwd=tmp_path, capture_output=True, text=True, timeout=240)
    (tmp_path/'nextflow.log').write_text(result.stdout+result.stderr)
    assert result.returncode == 0, result.stdout+result.stderr
    products = {'coverage_forward','coverage_reverse','gene_model','splice_junction'}
    manifest = rows(out/'track_manifest.tsv')
    assert len(manifest) == 8
    assert {(r['entity_id'],r['track_type']) for r in manifest} == {(g,p) for g in ('sample_a','sample_b') for p in products}
    for row in manifest:
        expected = {'run_1','run_2'} if row['entity_id']=='sample_a' else ({'run_1','run_3'} if shared_source else {'run_3'})
        assert set(row['source_entity_ids'].split(',')) == expected
        assert int(row['source_count']) == len(expected)
        assert row['status'] == 'complete'
        assert Path(row['track_path']).is_file()
    status = rows(out/'aggregate_status.tsv')
    assert len(status) == 2 and all(r['status']=='complete' for r in status)
    assert rows(out/'exceptions.tsv') == []
    versions = (out/'versions.yml').read_text()
    assert versions.count('bigBedToBed: stub') == (8 if shared_source else 6)
    assert 'aggregate_gene_models: stub' in versions
    assert 'aggregate_splice_junctions: stub' in versions
    assert 'bigWigMerge: stub' in versions
