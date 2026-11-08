import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

def main():
    print('[Step5] 对真实 474-signal 肽库逐一计算 Binder 结合能量 ...')
    df = C.read_signal_pool()
    target = C.EPITOPE
    binder = C.BINDER
    named_decoys = {'CHSNKEDTG': 'MSH2-like decoy (D7→K)', 'CHSNQEDAG': 'MSH6-like decoy (T8→A)'}
    rows = []
    for _, r in df.iterrows():
        seq = str(r['Sequence'])
        if seq == target:
            continue
        if len(seq) != 9:
            continue
        e = C.interface_energy(binder, seq)
        rows.append({'Sequence': seq, 'Protein_ID': r['Protein_ID'], 'Interface_Energy_kcal_mol': round(e, 3)})
    off = pd.DataFrame(rows)
    e_target = C.interface_energy(binder, target)
    e_decoys = {s: C.interface_energy(binder, s) for s in named_decoys}
    best = off.nsmallest(20, 'Interface_Energy_kcal_mol').copy()
    gap = float(e_target - off['Interface_Energy_kcal_mol'].min())
    off.to_csv(os.path.join(C.TABLES, 'Table_S5_OffTarget_Screen.csv'), index=False)
    best.insert(0, 'Rank', range(1, len(best) + 1))
    best['Is_Named_Decoy'] = best['Sequence'].isin(named_decoys)
    best.to_csv(os.path.join(C.TABLES, 'Table_S5_Top_OffTargets.csv'), index=False)
    fig, ax = plt.subplots(figsize=(11, 7))
    sns.kdeplot(off['Interface_Energy_kcal_mol'], fill=True, color='gray', alpha=0.35, label=f'474-signal pool off-targets (n={len(off)})', ax=ax)
    ax.axvline(e_target, color='blue', linewidth=3, label=f'Target PMS2 {target} ({e_target:.2f})')
    for i, (s, e) in enumerate(e_decoys.items()):
        ax.axvline(e, color='orange', linestyle='--', alpha=0.8)
        ax.text(e, 0.92 - i * 0.1, f'{s}\n{e:.2f}', rotation=90, color='darkorange', fontsize=9, va='top', transform=ax.get_xaxis_transform())
    e_best = float(off['Interface_Energy_kcal_mol'].min())
    ax.axvline(e_best, color='purple', linestyle=':', linewidth=2, label=f'Best off-target {best.iloc[0]['Sequence']} ({e_best:.2f})')
    ax.annotate(f'Specificity gap\n(target - best off-target) = {gap:.2f} kcal/mol', xy=(e_target, 0.5), xytext=(e_target - 13, 0.6), xycoords=('data', 'axes fraction'), textcoords=('data', 'axes fraction'), arrowprops=dict(facecolor='black', shrink=0.05, width=1), fontsize=11, fontweight='bold', ha='center')
    ax.set_title('Specificity Landscape: Binder Cross-reactivity on Real 474-Signal Pool\n(deterministic scoring-function energies)', fontsize=13, fontweight='bold')
    ax.set_xlabel('Binder:peptide interface energy (kcal/mol)', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)
    ax.legend(loc='upper right', frameon=True, fontsize=9)
    ax.grid(True, linestyle=':', alpha=0.5)
    fig.tight_layout()
    fig.savefig(os.path.join(C.RESULTS, 'Figure5_Specificity_Landscape.png'), dpi=300)
    plt.close(fig)
    print(f'  靶点能量: {e_target:.3f}; 最优脱靶: {best.iloc[0]['Sequence']} ({best.iloc[0]['Interface_Energy_kcal_mol']:.3f})')
    print(f'  特异性间隙 (target - best off-target) = {gap:.3f} kcal/mol')
    print(f'  文中 decoy 能量: ' + ', '.join((f'{s}={v:.2f}' for s, v in e_decoys.items())))
    print('[Step5] 完成: Figure5 + Table_S5 已输出到 W/')
if __name__ == '__main__':
    main()
