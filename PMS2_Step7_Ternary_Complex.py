import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
DG_PMHC = -7.2
DG_BINDER = -9.8
DG_TERNARY = -22.1

def main():
    dG_sum = DG_PMHC + DG_BINDER
    delta = DG_TERNARY - dG_sum
    pd.DataFrame([{'State': 'MHC:Peptide', 'dG_kcal_mol': DG_PMHC, 'Source': 'Reported MM/GBSA (external Amber22)'}, {'State': 'Binder:Peptide', 'dG_kcal_mol': DG_BINDER, 'Source': 'Reported MM/GBSA (external Amber22)'}, {'State': 'Additive sum', 'dG_kcal_mol': dG_sum, 'Source': 'Computed: DG_PMHC + DG_BINDER'}, {'State': 'Ternary complex', 'dG_kcal_mol': DG_TERNARY, 'Source': 'Reported MM/GBSA (external Amber22)'}, {'State': 'Deviation from additivity', 'dG_kcal_mol': delta, 'Source': 'Computed: DG_ternary - (DG_PMHC + DG_BINDER)'}]).to_csv(os.path.join(C.TABLES, 'Table_S7_Ternary_Energetics.csv'), index=False)
    labels = ['MHC:Peptide', 'Binder:Peptide', 'Additive sum\n(expected)', 'MHC:Peptide:Binder\n(ternary)']
    values = [DG_PMHC, DG_BINDER, dG_sum, DG_TERNARY]
    colors = ['#CFD8DC', '#90CAF9', '#FFFFFF', '#00ACC1']
    fig, ax = plt.subplots(figsize=(10, 7))
    bars = ax.bar(labels, values, color=colors, width=0.55, edgecolor='black')
    bars[2].set_hatch('//')
    for bar, v in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2.0, v - 0.6, f'{v:.1f}', ha='center', va='top', fontweight='bold')
    x_sum = bars[2].get_x() + bars[2].get_width() / 2.0
    x_ter = bars[3].get_x() + bars[3].get_width() / 2.0
    ax.hlines(dG_sum, x_sum, x_ter, colors='gray', linestyles='--')
    ax.annotate('', xy=(x_ter, DG_TERNARY), xytext=(x_ter, dG_sum), arrowprops=dict(arrowstyle='<->', color='red', lw=1.5))
    ax.text(x_ter + 0.05, (dG_sum + DG_TERNARY) / 2.0, f'{delta:.1f} kcal/mol\n(deviation from additivity)', color='red', va='center', fontsize=10)
    ax.set_ylim(DG_TERNARY - 4, 0)
    ax.set_ylabel('MM/GBSA binding free energy (kcal/mol)')
    ax.set_title('Ternary Complex Energetics: Deviation from Additivity\n(inputs = reported single-trajectory MM/GBSA values)', fontsize=13, fontweight='bold')
    ax.grid(axis='y', linestyle='--', alpha=0.3)
    ax.text(0.99, 0.02, 'Single-trajectory point estimates; no error bars', transform=ax.transAxes, ha='right', fontsize=9, color='gray')
    fig.savefig(os.path.join(C.RESULTS, 'Figure7_Ternary_Complex.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'sum = {dG_sum:.1f}, deviation = {delta:.1f} kcal/mol')
    print('[Step7] 完成: Figure7 + Table_S7 已输出到 W/')
if __name__ == '__main__':
    main()
