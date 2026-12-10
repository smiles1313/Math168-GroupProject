"""Independent arithmetic audit of compare_networks.py outputs.

Uses original sparse incidence data, standard-library statistics and pair
enumeration for checks. Does not import the comparison script or its helpers.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
from pathlib import Path
import numpy as np
import networkx as nx

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results'
META = json.loads((OUT / 'provenance.json').read_text())
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--repo', type=Path, help='Override the repository location recorded at generation time.')
args = parser.parse_args()
REPO = (args.repo or Path(META['repo_path'])).resolve()
checks = []


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t' if path.suffix == '.tsv' else ','))


def close(a, b):
    assert math.isclose(float(a), float(b), rel_tol=1e-11, abs_tol=1e-12), (a, b)


def feature_sets(path):
    # Original matrices are CSC: each column lists the diseases with a feature.
    with np.load(path, allow_pickle=False) as z:
        assert z['format'].item() == b'csc'
        assert np.all(z['data'] == 1)
        result = [set() for _ in range(int(z['shape'][0]))]
        for feature in range(int(z['shape'][1])):
            for disease in z['indices'][z['indptr'][feature]:z['indptr'][feature + 1]]:
                result[int(disease)].add(feature)
        return result


def average_ranks(values):
    # Independent ranking implementation: sort and scan tied groups.
    order = sorted(range(len(values)), key=lambda i: values[i])
    result = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[start]] == values[order[end]]:
            end += 1
        rank = (start + 1 + end) / 2
        for index in order[start:end]:
            result[index] = rank
        start = end
    return result


def pairwise_ari(a, b):
    # Compute adjusted Rand via pair agreements, not a contingency table.
    m = len(a) * (len(a) - 1) // 2
    same_a = same_b = agree = 0
    for i, j in itertools.combinations(range(len(a)), 2):
        sa, sb = a[i] == a[j], b[i] == b[j]
        same_a += sa
        same_b += sb
        agree += sa == sb
    pa, pb = same_a / m, same_b / m
    expected = pa * pb + (1 - pa) * (1 - pb)
    return 1.0 if expected == 1 else (agree / m - expected) / (1 - expected)


def direct_modularity(G, mapping):
    # Weighted Q = sum_c [internal weight/m - (community strength/2m)^2].
    m = sum(d['weight'] for _, _, d in G.edges(data=True))
    values = []
    for community in set(mapping.values()):
        nodes = {d for d, c in mapping.items() if c == community}
        internal = sum(d['weight'] for u, v, d in G.edges(data=True) if u in nodes and v in nodes)
        strength = sum(w for d, w in G.degree(weight='weight') if d in nodes)
        values.append(internal / m - (strength / (2 * m)) ** 2)
    return sum(values)


for relative, expected in META['input_sha256'].items():
    assert hashlib.sha256((REPO / relative).read_bytes()).hexdigest() == expected, relative
assert hashlib.sha256((HERE / 'compare_networks.py').read_bytes()).hexdigest() == META['script_sha256']
checks.append('All input hashes and generating-script hash match recorded provenance.')

diseases = rows(REPO / 'hetionet-v1.0.hetmat/nodes/Disease.tsv')
ids = [d['identifier'] for d in diseases]
names = {d['identifier']: d['name'] for d in diseases}
features = {kind: feature_sets(REPO / f'hetionet-v1.0.hetmat/edges/{edge}.sparse.npz')
            for kind, edge in [('gene', 'DaG'), ('symptom', 'DpS')]}
index = {d: i for i, d in enumerate(ids)}
eligible = {d for d in ids if features['gene'][index[d]] and features['symptom'][index[d]]}
excluded = rows(OUT / 'excluded_diseases.csv')
assert {d['disease_id'] for d in excluded} == set(ids) - eligible
for d in excluded:
    assert d['disease'] == names[d['disease_id']]
    for kind in features:
        assert int(d[kind + '_count']) == len(features[kind][index[d['disease_id']]])
pairs = rows(OUT / 'all_disease_pairs.csv')
seen = set()
graphs = {kind + '_' + measure: nx.Graph() for kind in features for measure in ['jaccard', 'shared_count']}
ordered_ids = [d for d in ids if d in eligible]
for G in graphs.values():
    G.add_nodes_from(ordered_ids)
for row in pairs:
    d1, d2 = row['disease_1_id'], row['disease_2_id']
    assert d1 in eligible and d2 in eligible and d1 != d2
    key = tuple(sorted((d1, d2)))
    assert key not in seen
    seen.add(key)
    assert row['disease_1'] == names[d1] and row['disease_2'] == names[d2]
    for kind in features:
        a, b = features[kind][index[d1]], features[kind][index[d2]]
        shared, union = len(a & b), len(a | b)
        assert int(row[kind + '_count_1']) == len(a)
        assert int(row[kind + '_count_2']) == len(b)
        assert int(row[kind + '_shared']) == shared
        close(row[kind + '_jaccard'], shared / union)
        if shared:
            graphs[kind + '_jaccard'].add_edge(d1, d2, weight=shared / union)
            graphs[kind + '_shared_count'].add_edge(d1, d2, weight=shared)
assert len(seen) == math.comb(len(eligible), 2) == 8515
checks.append('All 8,515 unique pair rows, disease names, feature counts, shared counts and Jaccard scores match original associations.')

summary = json.loads((OUT / 'summary.json').read_text())
x = [float(r['gene_jaccard']) for r in pairs]
y = [float(r['symptom_jaccard']) for r in pairs]
rho = statistics.correlation(average_ranks(x), average_ranks(y))
close(rho, summary['spearman_all_pairs'])
close(statistics.correlation(x, y), summary['pearson_all_pairs'])
for key, condition in [('both_positive_pairs', lambda a,b:a>0 and b>0),
                       ('both_zero_pairs', lambda a,b:a==0 and b==0),
                       ('gene_only_positive_pairs', lambda a,b:a>0 and b==0),
                       ('symptom_only_positive_pairs', lambda a,b:a==0 and b>0)]:
    assert summary[key] == sum(condition(a,b) for a,b in zip(x,y))
assert summary['diseases_compared'] == len(eligible) == 131
assert summary['diseases_total'] == len(ids) == 137
assert summary['unordered_pairs'] == len(pairs)
assert summary['excluded_diseases'] == len(excluded) == 6
for kind in features:
    for measure in ['jaccard', 'shared']:
        expected = sorted(pairs, key=lambda r: (-float(r[kind+'_'+measure]), r['disease_1_id'], r['disease_2_id']))[:20]
        assert expected == rows(OUT / f'top20_{kind}_{measure}.csv')
    raw = [int(r[kind+'_shared']) for r in pairs]
    norm = [float(r[kind+'_jaccard']) for r in pairs]
    close(statistics.correlation(average_ranks(raw), average_ranks(norm)), summary[kind+'_shared_vs_jaccard_spearman'])
checks.append('Spearman independently agrees using sort-based average ranks and Python statistics; Pearson, counts, and all four top-20 tables agree.')

members = rows(OUT / 'community_memberships.csv')
assert {r['disease_id'] for r in members} == eligible and len(members) == 131
labels = {}
for key in graphs:
    labels[key] = [int(r[key]) for r in members]
for row in rows(OUT / 'community_agreement.csv'):
    close(row['adjusted_rand_index'], pairwise_ari(labels[row['partition_1']], labels[row['partition_2']]))
for row in rows(OUT / 'community_summary.csv'):
    key = row['network'] + '_' + row['weighting']
    G = graphs[key]
    mapping = {r['disease_id']: int(r[key]) for r in members}
    assert int(row['edges']) == G.number_of_edges()
    assert int(row['diseases']) == len(G)
    sizes = sorted([sum(c == k for c in mapping.values()) for k in set(mapping.values())], reverse=True)
    assert row['community_sizes'] == ';'.join(map(str, sizes))
    assert int(row['communities']) == len(sizes)
    close(row['weighted_modularity'], direct_modularity(G, mapping))
    rerun = nx.community.louvain_communities(G, seed=0, resolution=1, weight='weight')
    assert {frozenset(c) for c in rerun} == {frozenset(d for d,c in mapping.items() if c == k) for k in set(mapping.values())}
    stability = []
    for seed in range(1, 10):
        communities = nx.community.louvain_communities(G, seed=seed, resolution=1, weight='weight')
        other = {d: k for k,c in enumerate(communities) for d in c}
        stability.append(pairwise_ari([mapping[d] for d in G], [other[d] for d in G]))
    close(row['seed_agreement_ari_min'], min(stability))
    close(row['seed_agreement_ari_median'], statistics.median(stability))
    close(row['seed_agreement_ari_max'], max(stability))
checks.append('All four partitions rerun identically; all ARIs agree with pair-enumeration calculations, and weighted modularities agree with a direct formula.')
checks.append('Community sizes, edge counts, and reported seed-sensitivity ranges and medians verified.')

threshold_labels = {}
for row in rows(OUT / 'threshold_sensitivity.csv'):
    threshold, kind = float(row['threshold']), row['network']
    G = graphs[kind + '_jaccard'].copy()
    G.remove_edges_from([(u,v) for u,v,d in G.edges(data=True) if d['weight'] < threshold])
    comm = nx.community.louvain_communities(G, seed=0, resolution=1, weight='weight')
    mapping = {d:k for k,c in enumerate(comm) for d in c}
    lab = [mapping[r['disease_id']] for r in members]
    threshold_labels[threshold,kind] = lab
    assert int(row['isolates']) == len(list(nx.isolates(G)))
    assert int(row['edges']) == G.number_of_edges()
    assert int(row['communities']) == len(comm)
    close(row['modularity'], direct_modularity(G, mapping))
    close(row['ari_vs_unthresholded_same_network'], pairwise_ari(labels[kind+'_jaccard'], lab))
for row in rows(OUT / 'threshold_sensitivity.csv'):
    t = float(row['threshold'])
    close(row['cross_network_ari'], pairwise_ari(threshold_labels[t,'gene'], threshold_labels[t,'symptom']))
checks.append('All threshold-sensitivity rows verified, including isolates, modularity, and agreement.')

# Additional context: do not overinterpret seed 0 or the many zero-score pairs.
seed_labels = {}
for kind in features:
    G = graphs[kind + '_jaccard']
    seed_labels[kind] = []
    for seed in range(10):
        comm = nx.community.louvain_communities(G, seed=seed, resolution=1, weight='weight')
        mapping = {d:k for k,c in enumerate(comm) for d in c}
        seed_labels[kind].append([mapping[d] for d in ordered_ids])
cross_seed = [pairwise_ari(a,b) for a in seed_labels['gene'] for b in seed_labels['symptom']]
positive = [(a,b) for a,b in zip(x,y) if a>0 and b>0]
xp, yp = zip(*positive)
context = {'cross_network_ari_across_100_seed_combinations':
           {'min': min(cross_seed), 'median': statistics.median(cross_seed), 'max': max(cross_seed)},
           'spearman_both_positive_pairs_only': statistics.correlation(average_ranks(xp), average_ranks(yp)),
           'positive_subset_pairs': len(positive),
           'gene_isolates_despite_nonempty_associations': [names[d] for d in nx.isolates(graphs['gene_jaccard'])]}
record = {'status': 'PASS', 'checks': checks, 'additional_context': context,
          'limits': ['Numerical verification is not proof of biological validity.',
                     'Louvain results are conditional on algorithm, resolution, weights, node set and seeds.',
                     'No independent-pair significance test is used.',
                     'Top-20 ties are broken by identifier; these are not unique rankings.',
                     'PNG/PDF figures show the verified values; overlapping dots can hide multiplicity.']}
(OUT / 'audit.json').write_text(json.dumps(record, indent=2), encoding='utf-8')
print(json.dumps(record, indent=2))
