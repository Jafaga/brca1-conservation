"""Full-CDS conservation and repeatable CPU scaling experiments."""
import argparse
import csv
import hashlib
import json
import platform
import random
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from alignment import read_fasta, smith_waterman

ROOT = Path(__file__).resolve().parent

def align(job):
    gene, species, accession, condition, replicate, q, t = job
    start = time.perf_counter()
    result = smith_waterman(q, t)
    elapsed = time.perf_counter() - start
    return dict(gene=gene, species=species, accession=accession,
                condition=condition, replicate=replicate, query_length=len(q),
                target_length=len(t), seconds=elapsed,
                normalized_score=result['score']/(2*min(len(q),len(t))), **result)

def jobs_for(gene, limit, shuffles):
    directory = ROOT / 'data' if gene == 'BRCA1' else ROOT / 'data' / gene
    manifest = json.loads((directory / 'manifest.json').read_text())
    records = read_fasta(directory / manifest.get('fasta_file','brca1_selected.fna'))
    assert len(records) == len(manifest['sequences'])
    for (_, seq), meta in zip(records, manifest['sequences']):
        if hashlib.sha256(seq.encode()).hexdigest() != meta['sha256']:
            raise ValueError('Sequence checksum mismatch: ' + meta['accession'])
    assert manifest['sequences'][0]['species'] == 'Homo sapiens'
    q = records[0][1][:limit]
    rng = random.Random(691)
    for (_, seq), meta in zip(records[1:], manifest['sequences'][1:]):
        t = seq[:limit]
        prefix = (gene, meta['species'], meta['accession'])
        yield (*prefix, 'real', 0, q, t)
        for i in range(1, shuffles+1):
            shuffled = list(t)
            rng.shuffle(shuffled)
            yield (*prefix, 'shuffled', i, q, ''.join(shuffled))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--genes', nargs='+', choices=['BRCA1','TP53','BRCA2'], default=['BRCA1','TP53'])
    p.add_argument('--limit', type=int, help='Optional prefix length for scaling tests')
    p.add_argument('--shuffles', type=int, default=5)
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    if a.workers < 1 or a.shuffles < 0 or (a.limit is not None and a.limit < 1):
        p.error('Invalid worker, shuffle or length setting')
    jobs = [j for g in a.genes for j in jobs_for(g,a.limit,a.shuffles)]
    if any((len(j[-2])+1)*(len(j[-1])+1)>50_000_000 for j in jobs):
        p.error('Pair exceeds original traceback cap; use --limit 6000 for BRCA2')
    a.output.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    if a.workers == 1:
        rows = list(map(align,jobs))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            rows = list(pool.map(align,jobs))
    wall = time.perf_counter()-start
    (a.output/'alignments.json').write_text(json.dumps(rows,indent=2))
    fields = [k for k in rows[0] if not k.startswith('aligned_')]
    with (a.output/'alignments.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    meta=dict(platform=platform.platform(), workers=a.workers, genes=a.genes,
              prefix_limit=a.limit, shuffles=a.shuffles, seed=691,
              comparisons=len(rows), dp_cells=sum(r['dp_cells'] for r in rows),
              pairwise_input_bases=sum(r['query_length']+r['target_length'] for r in rows),
              wall_seconds=wall, summed_alignment_seconds=sum(r['seconds'] for r in rows),
              max_pair_dp_buffer_bytes=max(r['dp_buffer_bytes'] for r in rows))
    (a.output/'benchmark.json').write_text(json.dumps(meta,indent=2))
    print(json.dumps(meta,indent=2))

if __name__ == '__main__':
    main()
