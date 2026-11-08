import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

def passes_filters(seq):
    if C.mean_hydropathy(seq) > 1.5:
        return (False, 'hydropathy')
    if abs(C.net_charge(seq)) > 3:
        return (False, 'charge')
    for a, b in zip(seq, seq[1:]):
        if a == b:
            return (False, 'low_complexity')
    return (True, '')

def main():
    rng = np.random.default_rng(C.GLOBAL_SEED)
    N_CANDIDATES = 20000
    print(f'[Step3] 生成 {N_CANDIDATES} 条候选序列 (seed={C.GLOBAL_SEED}) 并逐一真实打分 ...')
    epitope = C.EPITOPE
    idx = rng.integers(0, len(C.AA_LIST), size=(N_CANDIDATES, 9))
    pool = [''.join((C.AA_LIST[i] for i in row)) for row in idx]
    pool.append(C.BINDER)
    records = []
    n_filtered = 0
    filter_reasons = {}
    for s in pool:
        ok, reason = passes_filters(s)
        if not ok:
            n_filtered += 1
            filter_reasons[reason] = filter_reasons.get(reason, 0) + 1
        records.append((s, ok))
    scores = {}
    for s, ok in records:
        if ok:
            scores[s] = C.interface_energy(s, epitope)
    ranked = sorted(scores.items(), key=lambda kv: kv[1])
    binder_rank = [i for i, (s, _) in enumerate(ranked, 1) if s == C.BINDER][0]
    binder_score = scores[C.BINDER]
    all_scores = np.array(list(scores.values()))
    pool_stats = pd.DataFrame([{'Metric': 'Candidate pool size (N generated)', 'Value': len(pool)}, {'Metric': 'N excluded by filters', 'Value': n_filtered, 'Detail': '; '.join((f'{k}={v}' for k, v in sorted(filter_reasons.items())))}, {'Metric': 'N scored', 'Value': len(scores)}, {'Metric': 'Random seed', 'Value': C.GLOBAL_SEED}, {'Metric': 'Scoring function', 'Value': 'weighted pairwise contact energy (electrostatic+Hbond+hydrophobic+mismatch)'}, {'Metric': 'Top-ranked binder sequence', 'Value': ranked[0][0]}, {'Metric': 'Top-ranked binder score (kcal/mol)', 'Value': round(ranked[0][1], 3)}, {'Metric': 'Published binder (CDTQNRKSG) score', 'Value': round(binder_score, 3)}, {'Metric': 'Published binder rank in pool', 'Value': f'{binder_rank} / {len(scores)}'}, {'Metric': 'Pool score mean (kcal/mol)', 'Value': round(float(all_scores.mean()), 3)}, {'Metric': 'Pool score std', 'Value': round(float(all_scores.std()), 3)}, {'Metric': 'Pool score 5th percentile', 'Value': round(float(np.percentile(all_scores, 5)), 3)}, {'Metric': 'Pool score 95th percentile', 'Value': round(float(np.percentile(all_scores, 95)), 3)}])
    pool_stats.to_csv(os.path.join(C.TABLES, 'Table_S3b_Candidate_Pool_Stats.csv'), index=False)
    top20 = pd.DataFrame([{'Rank': i, 'Sequence': s, 'Interface_Energy_kcal_mol': round(v, 3), 'Is_Published_Binder': s == C.BINDER} for i, (s, v) in enumerate(ranked[:20], 1)])
    top20.to_csv(os.path.join(C.TABLES, 'Table_S3b_Top20_Binders.csv'), index=False)
    mat = np.array([[C.pair_energy(b, e) for e in epitope] for b in C.BINDER])
    mat_df = pd.DataFrame(mat, index=list(C.BINDER), columns=list(epitope))
    mat_df.index.name = 'Binder'
    mat_df.columns.name = 'Epitope'
    mat_df.round(3).to_csv(os.path.join(C.TABLES, 'Table_S3_Pairwise_Energy_Matrix.csv'))
    plt.figure(figsize=(10, 8))
    sns.heatmap(mat, annot=True, fmt='.2f', cmap='RdBu_r', xticklabels=list(epitope), yticklabels=list(C.BINDER), cbar_kws={'label': 'Pairwise interaction energy (kcal/mol)'}, vmin=-6, vmax=2)
    plt.title('Residue-Level Interaction Map: PMS2 Epitope vs Designed Binder\n(computed pair energies, deterministic scoring function)', fontsize=13, fontweight='bold')
    plt.xlabel('PMS2 Epitope Residues (CHSNQEDTG)', fontsize=12)
    plt.ylabel('Designed Binder Residues (CDTQNRKSG)', fontsize=12)
    plt.tight_layout()
    plt.savefig(os.path.join(C.RESULTS, 'Figure3_Interaction_Heatmap.png'), dpi=300)
    plt.close()
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.hist(all_scores, bins=60, color='steelblue', edgecolor='white', alpha=0.85)
    ax.axvline(binder_score, color='crimson', linewidth=2, label=f'Published binder CDTQNRKSG ({binder_score:.2f}, rank {binder_rank})')
    ax.axvline(ranked[0][1], color='black', linestyle='--', linewidth=1.5, label=f'Top-ranked {ranked[0][0]} ({ranked[0][1]:.2f})')
    ax.set_xlabel('Weighted interface energy (kcal/mol)', fontsize=12)
    ax.set_ylabel('Candidate count', fontsize=12)
    ax.set_title(f'Candidate Pool Score Distribution (N scored = {len(scores)}, seed={C.GLOBAL_SEED})', fontsize=13, fontweight='bold')
    ax.legend()
    ax.grid(axis='y', linestyle=':', alpha=0.6)
    fig.savefig(os.path.join(C.RESULTS, 'Figure3b_Candidate_Pool_Distribution.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
    design = pd.DataFrame({'Position': range(1, 10), 'Target_Residue': list(epitope), 'Binder_Residue': list(C.BINDER), 'Aligned_Pair_Energy_kcal_mol': np.round(np.diag(mat), 4)})
    design.to_csv(os.path.join(C.TABLES, 'Table_S3_Design_Metrics.csv'), index=False)
    print(pool_stats.to_string(index=False))
    print('\nTop-5 binders (真实计算):')
    print(top20.head(5).to_string(index=False))
    print('[Step3] 完成: Figure3/3b + Table_S3 已输出到 W/')
if __name__ == '__main__':
    main()
