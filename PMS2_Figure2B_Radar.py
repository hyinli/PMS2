import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    df = C.read_signal_pool()
    target = C.EPITOPE
    df['meanKD'] = df['Sequence'].apply(C.mean_hydropathy)
    df['exposure'] = (4.5 - df['meanKD']) / 9.0
    df['pctl'] = df['Affinity_Score'].rank(pct=True)
    t = df[df['Sequence'] == target].iloc[0]
    target_vals = [float(t['Affinity_Score']), float(t['pctl']), float(t['exposure'])]
    others = df[df['Sequence'] != target]
    others_vals = [float(others['Affinity_Score'].mean()), float(others['pctl'].mean()), float(others['exposure'].mean())]
    pd.DataFrame([{'Axis': 'Semantic Affinity', 'Target': round(target_vals[0], 6), 'Pool_mean': round(others_vals[0], 6)}, {'Axis': 'Population Dominance (percentile)', 'Target': round(target_vals[1], 4), 'Pool_mean': round(others_vals[1], 4)}, {'Axis': 'Exposure Proxy (hydrophilicity)', 'Target': round(target_vals[2], 4), 'Pool_mean': round(others_vals[2], 4)}]).to_csv(os.path.join(C.TABLES, 'Table_S1_Radar_Values.csv'), index=False)
    labels = np.array(['Semantic Affinity', 'Population Dominance', 'Exposure Proxy'])
    angles = np.linspace(0, 2 * np.pi, 3, endpoint=False).tolist()
    tv = np.concatenate((target_vals, [target_vals[0]]))
    ov = np.concatenate((others_vals, [others_vals[0]]))
    ang = angles + angles[:1]
    fig, ax = plt.subplots(figsize=(6.5, 6.5), subplot_kw=dict(polar=True))
    ax.fill(ang, ov, color='gray', alpha=0.2, label='Mean of remaining 473')
    ax.plot(ang, ov, color='gray', linewidth=1, linestyle='--')
    ax.fill(ang, tv, color='#D62728', alpha=0.4, label=f'{target} (target)')
    ax.plot(ang, tv, color='#D62728', linewidth=2)
    ax.set_thetagrids(np.degrees(angles), labels, fontweight='bold')
    ax.set_ylim(0, 1)
    ax.legend(loc='upper right', bbox_to_anchor=(1.32, 1.1))
    ax.set_title('Multi-Objective Profile (all axes computed from real data)', y=1.1)
    fig.savefig(os.path.join(C.RESULTS, 'Figure2B_Radar_Real.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('Target:', [round(v, 4) for v in target_vals])
    print('Pool mean:', [round(v, 4) for v in others_vals])
    print('[Figure2B] 完成')
if __name__ == '__main__':
    main()
