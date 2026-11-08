import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import gseapy as gp

def plot_top(enr_res, gene_set, title, ax):
    sub = enr_res[enr_res['Gene_set'] == gene_set].sort_values('P-value').head(10).copy()
    sub['logP'] = -np.log10(sub['P-value'].replace(0, 1e-10))
    sub = sub.iloc[::-1]
    colors = plt.cm.Blues(np.linspace(0.45, 0.85, len(sub)))
    ypos = np.arange(len(sub))
    ax.barh(ypos, sub['logP'], color=colors, edgecolor='black', linewidth=0.8)
    ax.set_yticks(ypos)
    labels = [t[:60] + ('...' if len(t) > 60 else '') for t in sub['Term']]
    ax.set_yticklabels(labels, fontsize=8)
    for y, (_, row) in zip(ypos, sub.iterrows()):
        ax.text(row['logP'] + 0.05, y, f'adj.p={row['Adjusted P-value']:.2f}', va='center', fontsize=7, color='dimgray')
    ax.axvline(x=1.3, color='red', linestyle='--', alpha=0.6, label='p < 0.05 (uncorrected)')
    ax.set_xlabel('-log10(P-value)  [labels: BH-adjusted P]', fontsize=11)
    ax.set_xlim(0, max(sub['logP']) * 1.35)
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.grid(axis='x', linestyle=':', alpha=0.7)
    ax.legend(fontsize=9)

def main():
    print('[Step2] 读取真实数据并调用 Enrichr API ...')
    df = C.read_signal_pool()
    genes = C.pool_gene_symbols(df).dropna().unique().tolist()
    print(f'  提取到 {len(genes)} 个独特基因符号')
    with open(os.path.join(C.TABLES, 'Table_S2_Gene_List.txt'), 'w') as f:
        f.write('\n'.join(sorted(genes)))
    enr = gp.enrichr(gene_list=genes, gene_sets=['GO_Biological_Process_2023', 'KEGG_2021_Human'], organism='Human', outdir=None)
    res = enr.results
    print(f'  富集条目总数: {len(res)}')
    go = res[res['Gene_set'] == 'GO_Biological_Process_2023'].copy()
    kegg = res[res['Gene_set'] == 'KEGG_2021_Human'].copy()
    go.to_csv(os.path.join(C.TABLES, 'Table_S2_Enrichment_GO_Raw.csv'), index=False)
    kegg.to_csv(os.path.join(C.TABLES, 'Table_S2_Enrichment_KEGG_Raw.csv'), index=False)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 9))
    plot_top(res, 'GO_Biological_Process_2023', 'GO Biological Process (Top 10 by P-value)', ax1)
    plot_top(res, 'KEGG_2021_Human', 'KEGG Pathway (Top 10 by P-value)', ax2)
    fig.suptitle('Enrichment of the 474-Signal Pool Gene Set (Enrichr, real API run;\nno term reaches BH-adjusted p<0.05 — annotated adj.p shown per bar)', fontsize=14, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(os.path.join(C.RESULTS, 'Figure2_Pathway_Enrichment.png'), dpi=300)
    plt.close(fig)
    n_go_sig = int((go['Adjusted P-value'] < 0.05).sum())
    n_kegg_sig = int((kegg['Adjusted P-value'] < 0.05).sum())
    print(f'  GO 显著条目 (Adj.p<0.05): {n_go_sig}; KEGG 显著条目: {n_kegg_sig}')
    print(f'  最小 Adjusted P-value: GO={go['Adjusted P-value'].min():.4f}, KEGG={kegg['Adjusted P-value'].min():.4f} (真实结果)')
    print('[Step2] 完成: Figure2 + Table_S2 已输出到 W/')
if __name__ == '__main__':
    main()
