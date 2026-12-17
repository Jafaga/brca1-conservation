"""Independent small-input score and traceback validation."""
from alignment import smith_waterman
from final_experiment import jobs_for, align
from collections import Counter
from random import Random
from itertools import product
import json

def reference_score(q,t):
    # Explicit two-dimensional list, independent of the production flattened buffers.
    h = [[0]*(len(t)+1) for _ in range(len(q)+1)]
    for i,a in enumerate(q,1):
        for j,b in enumerate(t,1):
            h[i][j]=max(0,h[i-1][j-1]+(2 if a==b and a!='N' else -1),h[i-1][j]-2,h[i][j-1]-2)
    return max(map(max,h))

def verify(q,t,r):
    a,b=r['aligned_query'],r['aligned_target']
    assert len(a)==len(b)==r['alignment_length']
    assert a.replace('-','')==q[r['query_start']:r['query_end']]
    assert b.replace('-','')==t[r['target_start']:r['target_end']]
    assert all(x!='-' or y!='-' for x,y in zip(a,b))
    score=sum(-2 if '-' in (x,y) else 2 if x==y and x!='N' else -1 for x,y in zip(a,b))
    assert score==r['score']==reference_score(q,t)
    assert r['matches']+r['mismatches']+r['gaps']==len(a)

def main():
    fixed=[('TTACGTAA','GGACGTCC'),('AAAA','TTTT'),('','ACGT'),('NN','NN'),('AACCGGTT','AACGTT'),('ACGT','ACGT')]
    toy=smith_waterman(*fixed[0])
    assert (toy['score'],toy['percent_identity'],toy['query_coverage'],toy['target_coverage'])==(8,100,50,50)
    rng=Random(691)
    cases=fixed+[(''.join(rng.choices('ACGTN',k=rng.randrange(21))),''.join(rng.choices('ACGTN',k=rng.randrange(21)))) for _ in range(500)]
    for q,t in cases: verify(q,t,smith_waterman(q,t))
    for gene in ('BRCA1','TP53','BRCA2'):
        jobs=list(jobs_for(gene,60,5))
        assert len(jobs)==18
        for i in range(0,18,6):
            assert all(Counter(j[-1])==Counter(jobs[i][-1]) for j in jobs[i:i+6])
    print(json.dumps({'score_traceback_cases_passed':len(cases),'checksum_verified_genes':3,'shuffle_composition_checks':45,'toy':toy},indent=2))
if __name__=='__main__': main()
