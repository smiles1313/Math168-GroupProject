"""William's disease-network comparison. Reads inputs; writes only to --out.

Requires Python, numpy, networkx, matplotlib.
Run: python compare_networks.py --repo PATH_TO_GROUP_REPO
"""
import argparse
import csv
import hashlib
import itertools
import json
import platform
from pathlib import Path

import numpy as np
import networkx as nx
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def ranks(x):
    """Average ranks for ties, starting at 1 (Spearman convention)."""
    _, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
    ends = np.cumsum(counts)
    return (ends - (counts - 1) / 2.0)[inverse]


def ari(a, b):
    """Adjusted Rand index from the contingency-table pair counts."""
    a, b = np.asarray(a), np.asarray(b)
    _, ia = np.unique(a, return_inverse=True)
    _, ib = np.unique(b, return_inverse=True)
    table = np.zeros((ia.max() + 1, ib.max() + 1), dtype=np.int64)
    np.add.at(table, (ia, ib), 1)
    choose2 = lambda v: np.sum(v * (v - 1) / 2)
    n_pairs = len(a) * (len(a) - 1) / 2
    observed = choose2(table)
    row_pairs, col_pairs = choose2(table.sum(1)), choose2(table.sum(0))
    expected = row_pairs * col_pairs / n_pairs
    maximum = (row_pairs + col_pairs) / 2
    return 1.0 if maximum == expected else float((observed - expected) / (maximum - expected))


def read_sparse(path):
    """Read standard SciPy CSR/CSC NPZ storage with NumPy, without SciPy."""
    with np.load(path, allow_pickle=False) as z:
        shape = tuple(z['shape'].astype(int))
        data, indices, indptr = z['data'], z['indices'], z['indptr']
        fmt = z['format'].item().decode()
        out = np.zeros(shape, dtype=data.dtype)
        if fmt == 'csr':
            rows = np.repeat(np.arange(shape[0]), np.diff(indptr))
            np.add.at(out, (rows, indices), data)
        elif fmt == 'csc':
            cols = np.repeat(np.arange(shape[1]), np.diff(indptr))
            np.add.at(out, (indices, cols), data)
        else:
            raise ValueError(f'Unsupported sparse format: {fmt}')
        return out


def save_csv(path, rows, fields=None):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def partition(G, seed):
    # Jaccard/shared counts are strengths: larger weights favor grouping.
    communities = nx.community.louvain_communities(G, weight='weight', resolution=1, seed=seed)
    communities = sorted(communities, key=lambda c: (-len(c), sorted(c)))
    mapping = {d: k for k, members in enumerate(communities) for d in members}
    labels = np.array([mapping[d] for d in G])
    q = nx.community.modularity(G, communities, weight='weight', resolution=1)
    return communities, labels, float(q)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo', type=Path, required=True)
    p.add_argument('--out', type=Path, default=Path(__file__).resolve().parent / 'results')
    args = p.parse_args()
    repo, out = args.repo.resolve(), args.out.resolve()
    if out == repo or (repo in out.parents and out.relative_to(repo).parts[0] != 'william_analysis'):
        raise ValueError('Choose an output folder outside the repository, or inside its dedicated william_analysis folder.')
    out.mkdir(parents=True, exist_ok=True)
    consumed = {}

    def source(relative):
        path = repo / relative
        consumed[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
        return path

    # Small exact checks of the statistical definitions used below.
    np.testing.assert_allclose(ranks([3, 1, 1, 2]), [4, 1.5, 1.5, 3])
    assert ari([0, 0, 1, 1], [5, 5, 8, 8]) == 1
    np.testing.assert_allclose(ari([0, 0, 1, 1], [0, 1, 0, 1]), -0.5)
    with source('hetionet-v1.0.hetmat/nodes/Disease.tsv').open(encoding='utf-8') as f:
        diseases = list(csv.DictReader(f, delimiter='\t'))
    assert [int(d['position']) for d in diseases] == list(range(len(diseases)))
    all_ids = [d['identifier'] for d in diseases]
    name = {d['identifier']: d['name'] for d in diseases}
    count, shared, jaccard = {}, {}, {}
    checks = {}
    for kind, edge in [('gene', 'DaG'), ('symptom', 'DpS')]:
        B = read_sparse(source(f'hetionet-v1.0.hetmat/edges/{edge}.sparse.npz'))
        assert B.shape[0] == len(diseases) and np.all((B == 0) | (B == 1))
        feature_sets = [set(np.flatnonzero(row)) for row in B]
        counts = np.array([len(s) for s in feature_sets])
        # Independent set intersections verify the group's matrix multiplication.
        C = np.array([[len(s & t) for t in feature_sets] for s in feature_sets])
        union = counts[:, None] + counts[None, :] - C
        J = np.divide(C, union, out=np.zeros(C.shape), where=union > 0)
        np.fill_diagonal(J, 0)
        saved_C = read_sparse(source(f'network_outputs/npz/disease_{kind}_shared.npz'))
        saved_J = read_sparse(source(f'network_outputs/npz/disease_{kind}_similarity.npz'))
        np.testing.assert_array_equal(C, saved_C)
        np.testing.assert_allclose(J, saved_J, rtol=0, atol=1e-14)
        G = nx.read_graphml(source(f'network_outputs/GraphML/disease_{kind}_network.graphml'))
        assert set(G) == set(all_ids) and nx.number_of_selfloops(G) == 0
        np.testing.assert_allclose(nx.to_numpy_array(G, nodelist=all_ids), J, rtol=0, atol=1e-14)
        count[kind], shared[kind], jaccard[kind] = counts, C, J
        checks[kind] = {'association_count': int(B.sum()), 'shape': list(B.shape),
                        'saved_shared_counts_match': True, 'saved_jaccard_matches': True,
                        'graphml_matches': True, 'full_graph_edges': G.number_of_edges()}
    keep = (count['gene'] > 0) & (count['symptom'] > 0)
    positions = np.flatnonzero(keep)
    ids = [all_ids[i] for i in positions]
    n = len(ids)
    exclusions = [{'disease_id': all_ids[i], 'disease': name[all_ids[i]],
                   'gene_count': int(count['gene'][i]), 'symptom_count': int(count['symptom'][i])}
                  for i in np.flatnonzero(~keep)]
    save_csv(out / 'excluded_diseases.csv', exclusions)
    # Cross-check Yifan's coverage table, without relying on its row ordering.
    with source('yifan_analysis/results/disease_coverage.csv').open(encoding='utf-8') as f:
        coverage = {d['disease_id']: d for d in csv.DictReader(f)}
    assert set(coverage) == set(all_ids)
    for i, d in enumerate(all_ids):
        assert int(coverage[d]['gene_count']) == count['gene'][i]
        assert int(coverage[d]['symptom_count']) == count['symptom'][i]

    pair_rows = []
    for i, j in itertools.combinations(positions, 2):
        row = {'disease_1_id': all_ids[i], 'disease_1': name[all_ids[i]],
               'disease_2_id': all_ids[j], 'disease_2': name[all_ids[j]]}
        for kind in ['gene', 'symptom']:
            row.update({kind + '_count_1': int(count[kind][i]), kind + '_count_2': int(count[kind][j]),
                        kind + '_shared': int(shared[kind][i, j]),
                        kind + '_jaccard': float(jaccard[kind][i, j])})
        pair_rows.append(row)
    assert len(pair_rows) == n * (n - 1) // 2
    save_csv(out / 'all_disease_pairs.csv', pair_rows)
    x = np.array([r['gene_jaccard'] for r in pair_rows])
    y = np.array([r['symptom_jaccard'] for r in pair_rows])
    summary = {'diseases_total': len(diseases), 'diseases_compared': n,
               'excluded_diseases': len(exclusions), 'unordered_pairs': len(pair_rows),
               'spearman_all_pairs': float(np.corrcoef(ranks(x), ranks(y))[0, 1]),
               'pearson_all_pairs': float(np.corrcoef(x, y)[0, 1]),
               'both_positive_pairs': int(((x > 0) & (y > 0)).sum()),
               'both_zero_pairs': int(((x == 0) & (y == 0)).sum()),
               'gene_only_positive_pairs': int(((x > 0) & (y == 0)).sum()),
               'symptom_only_positive_pairs': int(((x == 0) & (y > 0)).sum())}
    for kind in ['gene', 'symptom']:
        for measure in ['jaccard', 'shared']:
            ordered = sorted(pair_rows, key=lambda r: (-r[kind + '_' + measure], r['disease_1_id'], r['disease_2_id']))
            save_csv(out / f'top20_{kind}_{measure}.csv', ordered[:20])
    plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(figsize=(8.4, 6))
    ax.scatter(x, y, s=12, alpha=.23, c='#176b94', edgecolors='none', rasterized=True)
    for d1, d2, label, offset in [('DOID:8893', 'DOID:9008', 'Psoriasis / psoriatic arthritis', (-165, 12)),
                                 ('DOID:8577', 'DOID:8778', 'Ulcerative colitis / Crohn disease', (-195, 12))]:
        hit = [r for r in pair_rows if {r['disease_1_id'], r['disease_2_id']} == {d1, d2}]
        if hit:
            r = hit[0]
            ax.scatter(r['gene_jaccard'], r['symptom_jaccard'], color='#c34f16', s=40, zorder=4)
            ax.annotate(label, (r['gene_jaccard'], r['symptom_jaccard']), xytext=offset,
                        textcoords='offset points', fontsize=8, arrowprops={'arrowstyle': '-', 'color': '#555'})
    ax.set(xlabel='Gene-based Jaccard similarity', ylabel='Symptom-based Jaccard similarity',
           title='Do the same disease pairs look similar in both networks?')
    ax.text(.98, .97, f'{n} diseases | {len(pair_rows):,} unordered pairs\nSpearman '+r'$\rho$'+f' = {summary["spearman_all_pairs"]:.3f}',
            transform=ax.transAxes, ha='right', va='top', bbox={'facecolor': 'white', 'edgecolor': '#ddd'})
    fig.text(.12, .015, 'All eligible pairs, including zeros. Correlation is descriptive; pairs share diseases.', fontsize=9)
    fig.tight_layout(rect=(0, .04, 1, 1))
    for ext in ['png', 'pdf']:
        fig.savefig(out / f'01_gene_vs_symptom.{ext}', dpi=220)
    plt.close(fig)

    # Weighted projection sensitivity: shared counts versus Jaccard normalization.
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, kind, color in zip(axes, ['gene', 'symptom'], ['#176b94', '#98619e']):
        raw = np.array([r[kind + '_shared'] for r in pair_rows])
        norm = np.array([r[kind + '_jaccard'] for r in pair_rows])
        ax.scatter(raw, norm, s=9, alpha=.2, color=color, edgecolors='none', rasterized=True)
        ax.set(xlabel='Number of shared ' + ('genes' if kind == 'gene' else 'symptoms'),
               ylabel='Jaccard similarity', title=kind.capitalize() + '-based disease projection')
        summary[kind + '_shared_vs_jaccard_spearman'] = float(np.corrcoef(ranks(raw), ranks(norm))[0, 1])
    fig.suptitle('Absolute overlap and proportional overlap measure different things')
    fig.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(out / f'02_projection_weights.{ext}', dpi=220)
    plt.close(fig)

    graphs, partitions, labels, community_rows, membership_rows = {}, {}, {}, [], []
    for weighting, matrices in [('jaccard', jaccard), ('shared_count', shared)]:
        for kind in ['gene', 'symptom']:
            A = matrices[kind][np.ix_(positions, positions)].copy().astype(float)
            np.fill_diagonal(A, 0)
            G = nx.relabel_nodes(nx.from_numpy_array(A), dict(enumerate(ids)))
            key = kind + '_' + weighting
            graphs[key] = G
            communities, lab, q = partition(G, seed=0)
            partitions[key], labels[key] = communities, lab
            stability = []
            for seed in range(1, 10):
                _, other_labels, _ = partition(G, seed)
                stability.append(ari(lab, other_labels))
            community_rows.append({'network': kind, 'weighting': weighting, 'diseases': n,
                                   'edges': G.number_of_edges(), 'communities': len(communities),
                                   'community_sizes': ';'.join(map(str, map(len, communities))),
                                   'weighted_modularity': q, 'seed': 0, 'resolution': 1,
                                   'seed_agreement_ari_min': min(stability),
                                   'seed_agreement_ari_median': float(np.median(stability)),
                                   'seed_agreement_ari_max': max(stability)})
    for i, d in enumerate(ids):
        membership_rows.append({'disease_id': d, 'disease': name[d],
                                **{k: int(v[i]) + 1 for k, v in labels.items()}})
    save_csv(out / 'community_memberships.csv', membership_rows)
    save_csv(out / 'community_summary.csv', community_rows)
    comparisons = []
    for a, b in [('gene_jaccard', 'symptom_jaccard'), ('gene_shared_count', 'symptom_shared_count'),
                 ('gene_jaccard', 'gene_shared_count'), ('symptom_jaccard', 'symptom_shared_count')]:
        comparisons.append({'partition_1': a, 'partition_2': b, 'adjusted_rand_index': ari(labels[a], labels[b])})
    save_csv(out / 'community_agreement.csv', comparisons)
    a, b = labels['gene_jaccard'], labels['symptom_jaccard']
    table = np.zeros((a.max() + 1, b.max() + 1), dtype=int)
    np.add.at(table, (a, b), 1)
    fig, ax = plt.subplots(figsize=(7, 5.5))
    im = ax.imshow(table, cmap='Blues')
    for (i, j), v in np.ndenumerate(table):
        ax.text(j, i, str(v), ha='center', va='center', color='white' if v > table.max() / 2 else '#222')
    ax.set(xticks=range(table.shape[1]), xticklabels=range(1, table.shape[1] + 1),
           yticks=range(table.shape[0]), yticklabels=range(1, table.shape[0] + 1),
           xlabel='Symptom-based community', ylabel='Gene-based community',
           title=f'Community overlap: {n} diseases\nAdjusted Rand index = {ari(a, b):.3f}')
    fig.colorbar(im, ax=ax, label='Diseases in both communities')
    fig.text(.12, .015, 'Weighted Louvain | Jaccard > 0 | resolution 1 | seed 0\nCommunity numbers are arbitrary; numbered by decreasing size within each network.', fontsize=8)
    fig.tight_layout(rect=(0, .065, 1, 1))
    for ext in ['png', 'pdf']:
        fig.savefig(out / f'03_community_overlap.{ext}', dpi=220)
    plt.close(fig)
    # The same numerical threshold is an exploratory sensitivity check, not density matching.
    threshold_rows = []
    for threshold in [0, .05, .10]:
        results = {}
        for kind in ['gene', 'symptom']:
            G = graphs[kind + '_jaccard'].copy()
            G.remove_edges_from([(u, v) for u, v, w in G.edges(data='weight') if w < threshold])
            communities, lab, q = partition(G, seed=0)
            results[kind] = lab
            threshold_rows.append({'threshold': threshold, 'network': kind, 'edges': G.number_of_edges(),
                                   'isolates': len(list(nx.isolates(G))), 'communities': len(communities),
                                   'modularity': q, 'ari_vs_unthresholded_same_network': ari(labels[kind + '_jaccard'], lab),
                                   'cross_network_ari': None})
        agreement = ari(results['gene'], results['symptom'])
        for row in threshold_rows[-2:]:
            row['cross_network_ari'] = agreement
    save_csv(out / 'threshold_sensitivity.csv', threshold_rows)
    summary['community_agreements'] = comparisons
    summary['validation'] = checks
    (out / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    provenance = {'repo_path': str(repo), 'reviewed_main_commit': '25309fbc2726e3f4f6800d189d60fb45d181d9ec',
                  'python': platform.python_version(), 'numpy': np.__version__,
                  'networkx': nx.__version__, 'matplotlib': matplotlib.__version__,
                  'community_method': 'weighted Louvain, resolution=1, seed=0; seeds 1..9 for sensitivity',
                  'input_sha256': consumed,
                  'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (out / 'provenance.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')
    print('PASS: original associations, saved counts, Jaccard matrices, GraphML, and coverage agree.')
    print(f'Compared {n} diseases and {len(pair_rows):,} unordered disease pairs; excluded {len(exclusions)} diseases with missing coverage.')
    print(f'Spearman correlation: {summary["spearman_all_pairs"]:.6f} (descriptive, not an independence-based significance test).')
    print(f'Jaccard community agreement (ARI): {comparisons[0]["adjusted_rand_index"]:.6f}.')
    print('Saved three figures, membership and comparison tables, sensitivity checks, and input provenance.')
    print('Results:', out)


if __name__ == '__main__':
    main()
