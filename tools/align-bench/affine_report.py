"""Summarize the global affine length and edit-rate matrix."""

import argparse
import csv
from itertools import product
from pathlib import Path
from statistics import median


LENGTHS = (128, 512, 1000, 5000, 10000)
RATES = (100, 500, 1000, 2000)
MODELS = {'affine': 'Affine', 'dual': 'Two-piece'}
TASKS = {'score': 'WFA2 High', 'path': 'WFA2 Singletrack'}


def load(source, count):
    # Check the complete Cartesian product, except for memory-limited traceback.
    expected = {
        (length, rate, model, task, engine)
        for length, rate, model, task in product(LENGTHS, RATES, MODELS, TASKS)
        for engine in ('Bitfront', TASKS[task], 'BiWFA', 'KSW2')
        if engine != 'WFA2 Singletrack' or length * rate <= 500 * 10000
    }
    results = {}
    with source.open(newline='') as stream:
        for row in csv.DictReader(stream):
            key = int(row['target_bp']), int(row['rate_bp']), row['model'], row['task'], row['engine']
            if key not in expected or int(row['pairs']) != count:
                raise ValueError(f'{source}: duplicate or unexpected workload {key}')
            expected.remove(key)
            ns, peak = int(row['median_ns']), int(row['peak_bytes'])
            rounds = [int(row[f'round_{i}_ns']) for i in range(1, 10)]
            if min(rounds) <= 0 or ns != median(rounds) or peak < 0 or (not peak and row['engine'] != 'Bitfront'):
                raise ValueError(f'{source}: invalid measurement {key}')
            results[key] = ns
    if expected:
        raise ValueError(f'{source}: missing {len(expected)} measurements, starting with {next(iter(expected))}')
    return results


def matrix_report(rows, count):
    pairs = '1 seeded pair' if count == 1 else f'{count} seeded pairs'
    print(f'\n### Length × planted edits · {pairs} per cell\n')
    print('Each cell is **WFA2 / Bitfront · KSW2 / Bitfront** by median time. Above 1 means Bitfront was faster. '
          'WFA2 uses the faster measured variant for that cell. Above 500 planted edits only BiWFA runs WFA2 traceback. '
          'See `matrix.csv` for individual engines, rounds and peak heap.\n')
    print('| Model | Task | bp | 1% | 5% | 10% | 20% |')
    print('|---|---|---:|---:|---:|---:|---:|')
    for model, label in MODELS.items():
        for task, wfa in TASKS.items():
            for length in LENGTHS:
                cells = []
                for rate in RATES:
                    key = (length, rate, model, task)
                    bf = rows[key + ('Bitfront',)]
                    best = min(rows[key + (e,)] for e in (wfa, 'BiWFA') if key + (e,) in rows)
                    ksw = rows[key + ('KSW2',)]
                    cells.append(f'{best / bf:.2f}× · {ksw / bf:.2f}×')
                print(f'| {label} | {task} | {length:,} | ' + ' | '.join(cells) + ' |')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='directory containing matrix.csv')
    parser.add_argument('--platform', required=True, help='label for this measurement host')
    parser.add_argument('--smoke', action='store_true', help='expect a one-pair matrix')
    args = parser.parse_args()
    count = 1 if args.smoke else 4
    matrix = load(args.directory / 'matrix.csv', count)
    print(f'## Exact global alignment · {args.platform}')
    matrix_report(matrix, count)


if __name__ == '__main__':
    main()
