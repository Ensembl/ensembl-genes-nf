#!/usr/bin/env python3
"""Attach a provenance-bound predicted HLA-presentation axis to peptides.

This wrapper deliberately consumes precomputed predictor output.  It does not
run a predictor, infer HLA alleles, or turn a missing prediction into a
negative result.  The prediction table must contain one row per peptide with
``peptide_id`` and a binder count (``binder_count`` or one of the accepted
legacy aliases).
"""
from __future__ import annotations

import argparse
import csv
import json


def read_rows(path):
    with open(path) as handle:
        first = next((line for line in handle if line.strip()), '')
    with open(path) as handle:
        if first.startswith('{'):
            yield from (json.loads(line) for line in handle if line.strip())
        else:
            yield from csv.DictReader(handle, delimiter='\t')


def number(value, field, peptide_id):
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f'invalid {field} for peptide {peptide_id}: {value!r}') from exc


def binder_count(row, peptide_id):
    for key in ('binder_count', 'n_predHLAbinders', 'n_pred_hla_binders', 'strong_binder_count'):
        if row.get(key) not in (None, ''):
            value = number(row[key], key, peptide_id)
            if value < 0 or value != int(value):
                raise ValueError(f'invalid non-negative integer {key} for peptide {peptide_id}: {row[key]!r}')
            return int(value)
    raise ValueError(f'missing binder count for peptide {peptide_id}')


def axis_for(peptide, prediction, metadata):
    peptide_id = peptide['peptide_id']
    if not peptide.get('sequence'):
        return {
            'state': 'unattributable',
            'reason': 'no trusted translated peptide sequence',
            'mode': 'predicted',
        }
    if prediction is None:
        return {
            'state': 'uninformative',
            'reason': 'no prediction row for peptide product',
            'mode': 'predicted',
        }
    status = str(prediction.get('status', 'complete')).lower()
    if status not in {'complete', 'ok', 'success'}:
        return {
            'state': 'uninformative',
            'reason': f"prediction row status is {prediction.get('status', 'unknown')!r}",
            'mode': 'predicted',
        }
    count = binder_count(prediction, peptide_id)
    axis = {
        'state': 'positive' if count else 'null',
        'reason': 'at least one predicted strong binder' if count else 'no predicted strong binders',
        'mode': 'predicted',
        'observed': False,
        'binder_count': count,
    }
    for key in ('binder_density', 'best_rank', 'best_ic50', 'allele_count', 'peptide_length'):
        if prediction.get(key) not in (None, ''):
            axis[key] = number(prediction[key], key, peptide_id)
    axis['predictor'] = metadata['predictor']
    axis['predictor_version'] = metadata['predictor_version']
    axis['allele_panel'] = metadata['allele_panel']
    axis['binding_threshold'] = metadata['binding_threshold']
    return axis


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--peptides', required=True)
    parser.add_argument('--predictions', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--predictor', required=True)
    parser.add_argument('--predictor-version', required=True)
    parser.add_argument('--allele-panel', required=True)
    parser.add_argument('--binding-threshold', required=True)
    args = parser.parse_args()

    metadata = {
        'predictor': args.predictor,
        'predictor_version': args.predictor_version,
        'allele_panel': args.allele_panel,
        'binding_threshold': args.binding_threshold,
    }
    predictions = {}
    for row in read_rows(args.predictions):
        peptide_id = row.get('peptide_id')
        if not peptide_id:
            raise ValueError('HLA prediction row is missing peptide_id')
        if peptide_id in predictions:
            raise ValueError(f'duplicate HLA prediction row for peptide {peptide_id}')
        predictions[peptide_id] = row

    with open(args.output, 'w') as handle:
        for peptide in read_rows(args.peptides):
            peptide = dict(peptide)
            peptide['hla_presentation'] = axis_for(peptide, predictions.get(peptide['peptide_id']), metadata)
            handle.write(json.dumps(peptide, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
