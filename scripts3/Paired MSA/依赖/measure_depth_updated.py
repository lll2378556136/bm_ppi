import argparse
import csv
import gzip
import json
import os
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
from operator import itemgetter
from pathlib import Path


@dataclass(frozen=True, slots=True)
class Hit:
    source: str
    species: int
    target: bytes
    order: tuple


@dataclass(frozen=True, slots=True)
class Segment:
    identifier: str
    sequence: bytes
    positions: tuple[int, ...]


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def fasta(path, wanted):
    sequences = {}
    ident = None
    with path.open('rb') as handle:
        for line in handle:
            if line.startswith(b'>'):
                ident = line[1:].split()[0].decode()
                if ident in wanted:
                    if ident in sequences:
                        raise ValueError(f'Duplicate FASTA ID {ident}')
                    sequences[ident] = []
            elif ident in wanted:
                sequences[ident].append(line.strip())
    return {key: b''.join(parts) for key, parts in sequences.items()}


def read_geometry(pairs, root):
    segment_ids = {r[key] for r in pairs for key in ('segment_A', 'segment_B')}
    geometry = defaultdict(list)
    meta = {r['segment_id']: r for r in rows(root / 'cc_segment_pairs_v1/segments.tsv') if r['segment_id'] in segment_ids}
    sequences = fasta(root / 'cc_segment_pairs_v1/all_segments.faa', segment_ids)
    for row in rows(root / 'segmented_all4481_1350_v1/coordinate_map.tsv.gz'):
        if row['segment_id'] in segment_ids:
            geometry[row['segment_id']].append((int(row['segment_position']), int(row['original_position']) - 1))
    by_parent = defaultdict(list)
    if set(meta) != segment_ids or set(sequences) != segment_ids:
        raise ValueError('Pilot segments disagreed between the FASTA and metadata')
    for ident in sorted(segment_ids):
        pairs_by_seg = sorted(geometry[ident])
        sequence = sequences[ident]
        positions = tuple(original for _, original in pairs_by_seg)
        if ([i for i, _ in pairs_by_seg] != list(range(1, len(sequence) + 1))
                or tuple(sorted(set(positions))) != positions or positions[0] < 0
                or int(meta[ident]['length']) != len(sequence)):
            raise ValueError(f'Invalid original coordinates for {ident}')
        by_parent[meta[ident]['protein_id']].append(Segment(ident, sequence, positions))
    return dict(by_parent)


def read_hits(paths, parents, source, taxonomy=None):
    out = defaultdict(dict)
    parent_keys = {t.encode(): t for t in parents}
    env = source == 'environment'
    qs, qe = (b'qstart_zero_based', b'qend_zero_based_inclusive') if env else (b'qstart', b'qend')
    status_field = b'validation_status' if env else b'pairing_eligible'
    status_value = b'verified_species_taxid' if env else b'1'
    tax_column = b'species_taxid' if env else b'taxid'
    rank_column = b'env_msa_rank' if env else b'msa_rank'
    for path in paths:
        with gzip.open(path, 'rb') as handle:
            index = {name: i for i, name in enumerate(handle.readline().strip().split(b'\t'))}
            if index[b'query_id'] != 0:
                raise ValueError(f'First field in {path} must be query_id')
            anchor, status, taxid, target, rank, start, end, length, evalue, bits = (index[key] for key in (
                b'a3m_header_line', status_field, tax_column, b'target_id', rank_column, qs, qe, b'qlen', b'evalue', b'bits'))
            for line in handle:
                parent = parent_keys.get(line.split(b'\t', 1)[0])
                if parent is None:
                    continue
                fields = line.rstrip(b'\n').split(b'\t')
                if fields[status] != status_value or not fields[taxid]:
                    continue
                raw_taxid = int(fields[taxid])
                species = raw_taxid if env else taxonomy.species(raw_taxid)
                if not species:
                    continue
                line_number = int(fields[anchor])
                if line_number in out[parent]:
                    raise ValueError(f'Duplicate row key {parent}:{line_number} in {path}')
                coverage = (int(fields[end]) - int(fields[start]) + 1) / int(fields[length])
                order = (float(fields[evalue]), -float(fields[bits]), -coverage, fields[target], int(fields[rank]))
                out[parent][line_number] = Hit(source, species, fields[target], order)
        print(f'Read {source} annotations for selected parents from {path.name}', flush=True)
    return out


def normalize(sequence):
    return sequence.translate(None, b'abcdefghijklmnopqrstuvwxyz').replace(b'.', b'-')


def projector(positions):
    if positions[-1] - positions[0] + 1 == len(positions):
        return itemgetter(slice(positions[0], positions[-1] + 1))
    get = itemgetter(*positions)
    return lambda seq: bytes(get(seq))


def profile(task):
    parent, path, segments, candidates = task
    if not path:
        return parent, {s.identifier: None for s in segments}
    uid = [s.identifier for s in segments]
    pick = [projector(s.positions) for s in segments]
    uni, env = [{} for _ in uid], [{} for _ in uid]
    query = None
    name = None
    parts = []
    seen = 0

    def process(header, values, hit):
        nonlocal query, name, seen
        if hit is None and query is not None:
            return
        aligned = normalize(b''.join(values))
        if query is None:
            query, name = aligned, header[0]
            for s, crop in zip(segments, pick):
                if s.positions[-1] >= len(query) or crop(query) != s.sequence:
                    raise ValueError(f'{s.identifier}: original A3M query projection differs from the frozen segment sequence')
            return
        if header[0] != hit.target or len(aligned) != len(query):
            raise ValueError(f'{parent}: annotation target/width differs from A3M header')
        seen += 1
        group = uni if hit.source == 'uniref' else env
        for best, crop in zip(group, pick):
            previous = best.get(hit.species)
            if previous is not None and previous[0] <= hit.order:
                continue
            projected = crop(aligned)
            if projected.strip(b'-'):
                best[hit.species] = (hit.order, projected)

    tokens, current = None, None
    block = 0
    with open(path, 'rb') as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith(b'>'):
                if tokens is not None:
                    process(tokens, parts, current)
                tokens, parts, current = line[1:].split(), [], candidates.get(number)
                if len(tokens) == 1 and tokens[0].isdigit():
                    if block and (name != tokens[0] or block > 1):
                        raise ValueError(f'Unexpected repeated query record in {path}:{number}')
                    block += 1
                if current and block != (1 if current.source == 'uniref' else 2):
                    raise ValueError(f'Annotation assigned to the wrong source block: {path}:{number}')
            elif tokens and (query is None or current) and line.strip():
                parts.append(line.strip())
        if tokens is not None:
            process(tokens, parts, current)
    if seen != len(candidates) or query is None or block != 2:
        raise ValueError(f'{parent}: recovered {seen}/{len(candidates)} A3M hits in {block} source blocks')
    return parent, {ident: (u, {**e, **u}) for ident, u, e in zip(uid, uni, env)}


def depth(task):
    row, profiles, query, hhfilter, tmp = task
    sa, sb = row['segment_A'], row['segment_B']
    a, b = profiles
    result = {key: row[key] for key in ('pair_id', 'protein_A', 'protein_B', 'segment_A', 'segment_B', 'pilot_categories')}
    result['status'] = 'evaluated' if a is not None and b is not None else 'missing_parent_a3m'
    result['missing_protein_ids'] = ';'.join(row['protein_' + side] for side, entries in (('A',a), ('B',b)) if entries is None)
    result.update(uniref_raw='', augmented_raw='', uniref_hhfilter90='', augmented_hhfilter90='',
                  raw_delta='', hhfilter90_delta='')
    if result['status'] != 'evaluated':
        return result
    before, after = a[0].keys() & b[0].keys(), a[1].keys() & b[1].keys()
    if not before <= after or any(a[0][key] != a[1][key] or b[0][key] != b[1][key] for key in before):
        raise ValueError(f'{sa}, {sb}: augmented alignment changed a baseline row')
    control = [len(before), len(after)]
    depths = []
    with tempfile.TemporaryDirectory(dir=tmp) as d:
        for n, ((left, right), taxa) in enumerate(zip(zip(a, b), (before, after))):
            if not taxa:
                depths.append(0)
                continue
            if n == 1 and before == after:
                depths.append(depths[0])
                continue
            input_path, output_path = Path(d) / 'input.a3m', Path(d) / 'filtered.a3m'
            ranked = sorted(taxa, key=lambda tax: (max(left[tax][0][0], right[tax][0][0]),
                                                    max(left[tax][0][1], right[tax][0][1]), tax))
            with input_path.open('wb') as handle:
                handle.write(b'>query\n' + query + b'\n')
                for tax in ranked:
                    handle.write(f'>taxid_{tax}\n'.encode() + left[tax][1] + right[tax][1] + b'\n')
            output_path.unlink(missing_ok=True)
            outcome = subprocess.run([hhfilter, '-i', str(input_path), '-o', str(output_path), '-id', '90', '-v', '0'],
                                     capture_output=True, check=False, env={**os.environ, 'OMP_NUM_THREADS': '1'})
            if outcome.returncode or not output_path.is_file():
                raise ValueError(f'{sa}, {sb}: HHfilter failed: {outcome.stderr.decode(errors="replace")}')
            with output_path.open('rb') as handle:
                headers = [line[1:].split()[0] for line in handle if line.startswith(b'>')]
            if not headers or headers[0] != b'query' or len(set(headers)) != len(headers) or len(headers) > len(taxa) + 1:
                raise ValueError(f'{sa}, {sb}: unexpected HHfilter output rows')
            depths.append(len(headers) - 1)
    result.update(uniref_raw=control[0], augmented_raw=control[1], uniref_hhfilter90=depths[0],
                  augmented_hhfilter90=depths[1], raw_delta=control[1]-control[0], hhfilter90_delta=depths[1]-depths[0])
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--base', type=Path, required=True)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--hhfilter', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--threads', type=int, required=True)
    parser.add_argument('--temp', type=Path, required=True)
    args = parser.parse_args()
    root = args.base.resolve()
    env_root = root / 'environment_taxid_backfill_v1'
    sys.path.insert(0, str(env_root))
    from annotate_local import Taxonomy
    inputs = args.inputs.resolve()
    comparisons = root / 'cc4481_paired_msa_pilot_v1/selection/pilot_pairs_index.tsv.gz'
    pairs = list(rows(comparisons))
    if len({r['pair_id'] for r in pairs}) != len(pairs) or len(pairs) != 220:
        raise ValueError('Expected 220 previously selected distinct entity pairs')
    geometry = read_geometry(pairs, root)
    providers = {r['protein_id']: r['msa_path'] for r in rows(inputs / 'input_manifest.tsv') if r['protein_id'] in geometry}
    if providers.keys() != geometry.keys():
        raise ValueError('Some pilot parent proteins are absent from the variant manifest')
    args.output.mkdir()
    transaction_paths = sorted(inputs.glob('homolog_hits_*.tsv.gz'))
    if len(transaction_paths) != 4:
        raise ValueError('Expected the four merged environment annotation shards')
    taxa = Taxonomy(env_root / 'taxdump.tar.gz')
    print(f'{len(pairs)} pilot pairs; {len(geometry)} distinct parent proteins', flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        environment = pool.submit(read_hits, transaction_paths, geometry, 'environment')
        uniref = read_hits([inputs / 'uniref_homolog_hits.tsv.gz'], geometry, 'uniref', taxa)
        external = environment.result()
    profile_tasks = [(q, providers[q], segments, {**uniref.get(q, {}), **external.get(q, {})}) for q, segments in geometry.items()]
    segment_sequences = {s.identifier: s.sequence for values in geometry.values() for s in values}
    profiles = {}
    with ProcessPoolExecutor(max_workers=args.threads) as pool:
        for n, (_, subset) in enumerate(pool.map(profile, profile_tasks), 1):
            profiles.update(subset)
            if n % 60 == 0:
                print(f'Validated A3M projections for {n}/{len(geometry)} parents', flush=True)
    del uniref, external, profile_tasks
    tasks = []
    for row in pairs:
        seg_a, seg_b = row['segment_A'], row['segment_B']
        sequence = segment_sequences[seg_a] + segment_sequences[seg_b]
        tasks.append((row, (profiles[seg_a], profiles[seg_b]), sequence, args.hhfilter, args.temp))
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        output = list(pool.map(depth, tasks))
    with (args.output / 'pair_depth.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(output)
    good = [row for row in output if row['status'] == 'evaluated']
    summary = {'input_pairs': len(output), 'input_parents': len(geometry), 'evaluated_pairs': len(good),
               'missing_a3m_pairs': sorted(row['pair_id'] for row in output if row['status'] != 'evaluated'),
               'missing_parent_ids': sorted({p for row in output for p in row['missing_protein_ids'].split(';') if p}),
               'query_in_depth': False, 'minimum_for_evaluation': 'both parental A3Ms available',
               'taxonomy_key': 'NCBI species TaxID in both arms', 'supplement_rule': 'UniRef representative retained for existing species; verified environment fills extra species',
               'projection_rule': 'same original A3M coordinates for both arms; exclude all-gap rows on either chain',
               'hhfilter': [args.hhfilter, '-id', '90'], 'raw': {}, 'hhfilter90': {}}
    for suffix in ('raw', 'hhfilter90'):
        first = [r['uniref_' + suffix] for r in good]
        second = [r['augmented_' + suffix] for r in good]
        diff = [b-a for a,b in zip(first,second)]
        summary[suffix] = {'uniref_mean': statistics.mean(first), 'augmented_mean': statistics.mean(second),
                           'uniref_median': statistics.median(first), 'augmented_median': statistics.median(second),
                           'increased_pairs': sum(n > 0 for n in diff), 'decreased_pairs': sum(n < 0 for n in diff),
                           'equal_pairs': sum(n == 0 for n in diff), 'uniref_query_only': first.count(0),
                           'augmented_query_only': second.count(0)}
    improved = [r for r in good if r['hhfilter90_delta'] > 0 and r['uniref_hhfilter90'] > 0]
    positive = [r['hhfilter90_delta'] for r in improved]
    if positive:
        typical = statistics.median(positive)
        summary['example_with_median_like_positive_gain'] = min(improved, key=lambda row: (abs(row['hhfilter90_delta'] - typical), row['pair_id']))
    (args.output / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)


if __name__ == '__main__':
    main()
