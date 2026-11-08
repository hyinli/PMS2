import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

def main():
    print('[Step1] 从真实 474-signal 数据集中提取 PMS2 信号 ...')
    df = C.read_signal_pool()
    assert len(df) > 0, '原始数据为空'
    score_col = 'Affinity_Score'
    seq_col = 'Sequence'
    pms2_df = df[df['Protein_ID'].str.contains('PMS2', na=False)].copy()
    pms2_df = pms2_df.sort_values(by=score_col, ascending=False)
    top = pms2_df.iloc[0]
    target_seq = top[seq_col]
    assert target_seq == C.EPITOPE, f'表位不一致: {target_seq}'
    pool_scores = df[score_col].values
    target_score = float(top[score_col])
    percentile = float((pool_scores < target_score).mean() * 100.0)
    z = float((target_score - pool_scores.mean()) / pool_scores.std(ddof=1))
    rank = int((pool_scores > target_score).sum()) + 1
    summary = pd.DataFrame([{'Metric': 'Pool size (N)', 'Value': len(df)}, {'Metric': 'PMS2 hits in pool', 'Value': len(pms2_df)}, {'Metric': 'Target sequence', 'Value': target_seq}, {'Metric': 'Target Affinity_Score', 'Value': round(target_score, 6)}, {'Metric': 'Rank in pool (by score)', 'Value': rank}, {'Metric': 'Percentile in pool (%)', 'Value': round(percentile, 3)}, {'Metric': 'z-score vs pool', 'Value': round(z, 4)}, {'Metric': 'Pool mean score', 'Value': round(float(pool_scores.mean()), 6)}, {'Metric': 'Pool std of score', 'Value': round(float(pool_scores.std(ddof=1)), 6)}])
    summary.to_csv(os.path.join(C.TABLES, 'Table_S1_Pool_Summary_Stats.csv'), index=False)
    pms2_df.to_csv(os.path.join(C.TABLES, 'Table_S1_PMS2_Signals.csv'), index=False)
    sns.set_style('white')
    plt.rcParams.update({'font.family': 'DejaVu Sans'})
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.histplot(pool_scores, bins=30, kde=True, color='royalblue', label=f'Total {len(df)} Signals', alpha=0.4, ax=ax)
    if len(pms2_df) > 0:
        sns.histplot(pms2_df[score_col], bins=10, color='crimson', label='PMS2-Specific', alpha=0.9, ax=ax)
    ax.axvline(target_score, color='black', linestyle='--', linewidth=1.2, label=f'CHSNQEDTG ({target_score:.4f})')
    ax.set_title('High-Confidence Antigenic Signals Distribution', fontsize=14, fontweight='bold')
    ax.set_xlabel('Affinity Score', fontsize=12)
    ax.set_ylabel('Frequency', fontsize=12)
    ax.legend(frameon=True)
    ax.grid(True, linestyle='--', alpha=0.6)
    fig.savefig(os.path.join(C.RESULTS, 'Figure1_Affinity_Distribution.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(summary.to_string(index=False))
    print('[Step1] 完成: Figure1 + Table_S1 已输出到 W/')
if __name__ == '__main__':
    main()
