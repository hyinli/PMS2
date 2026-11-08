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
    epitope = C.EPITOPE
    binder = C.BINDER
    e_wt = C.interface_energy(binder, epitope)
    print(f'[Step6] Wild-type 界面能量: {e_wt:.3f} kcal/mol')
    ala_rows = []
    for i, wt in enumerate(epitope):
        if wt == 'A':
            continue
        mut = epitope[:i] + 'A' + epitope[i + 1:]
        e_mut = C.interface_energy(binder, mut)
        ala_rows.append({'Position': i + 1, 'WT_Residue': wt, 'Mutant_Peptide': mut, 'E_mut_kcal_mol': round(e_mut, 3), 'd_dG_kcal_mol': round(e_mut - e_wt, 3)})
    ala = pd.DataFrame(ala_rows)
    ala.to_csv(os.path.join(C.TABLES, 'Table_S6_Alanine_Scan.csv'), index=False)
    sat_rows = []
    for i, wt in enumerate(epitope):
        for alt in C.AA_LIST:
            if alt == wt:
                continue
            mut = epitope[:i] + alt + epitope[i + 1:]
            e_mut = C.interface_energy(binder, mut)
            sat_rows.append({'Position': i + 1, 'WT_Residue': wt, 'Mut_Residue': alt, 'E_mut_kcal_mol': round(e_mut, 4), 'd_dG_kcal_mol': round(e_mut - e_wt, 4)})
    sat = pd.DataFrame(sat_rows)
    sat.to_csv(os.path.join(C.TABLES, 'Table_S6_Saturation_Scan.csv'), index=False)
    pos_labels = [f'Pos {p}\n{r}→A' for p, r in zip(ala['Position'], ala['WT_Residue'])]
    ddg = ala['d_dG_kcal_mol'].values
    colors = ['#EF5350' if x >= 1.0 else '#66BB6A' for x in ddg]
    plt.figure(figsize=(11, 6.5))
    plt.bar(pos_labels, ddg, color=colors, edgecolor='black', alpha=0.85)
    plt.axhline(0, color='black', linewidth=0.8)
    for x, v in enumerate(ddg):
        plt.text(x, v + (0.05 if v >= 0 else -0.12), f'{v:+.2f}', ha='center', va='bottom' if v >= 0 else 'top', fontsize=9, fontweight='bold')
    plt.title(f'Alanine Scan of PMS2 Epitope vs Binder CDTQNRKSG\n(ΔΔG = E_mut − E_WT; WT = {e_wt:.2f} kcal/mol; computed)', fontsize=13, fontweight='bold')
    plt.ylabel('ΔΔG (kcal/mol)', fontsize=12)
    plt.xlabel('Mutation position on PMS2 peptide', fontsize=12)
    plt.grid(axis='y', linestyle=':', alpha=0.6)
    plt.tight_layout()
    plt.savefig(os.path.join(C.RESULTS, 'Figure6_Alanine_Scan.png'), dpi=300, bbox_inches='tight')
    plt.close()
    heat = sat.pivot(index='Mut_Residue', columns='Position', values='d_dG_kcal_mol')
    heat = heat.reindex(index=list(C.AA_LIST))
    plt.figure(figsize=(10, 8))
    sns.heatmap(heat, cmap='RdYlBu_r', annot=False, cbar_kws={'label': 'ΔΔG (kcal/mol)'}, vmin=-4, vmax=6)
    plt.title('Saturation Mutagenesis Scan: ΔΔG of Every Single Mutation\n(171 variants, computed)', fontsize=13, fontweight='bold')
    plt.xlabel('Position on PMS2 peptide', fontsize=12)
    plt.ylabel('Mutant residue', fontsize=12)
    plt.tight_layout()
    plt.savefig(os.path.join(C.RESULTS, 'Figure6b_Saturation_Heatmap.png'), dpi=300)
    plt.close()
    hot = ala.nlargest(2, 'd_dG_kcal_mol')
    print(hot.to_string(index=False))
    print('[Step6] 完成: Figure6/6b + Table_S6 已输出到 W/')
if __name__ == '__main__':
    main()
