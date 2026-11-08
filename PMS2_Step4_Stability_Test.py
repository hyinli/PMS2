import sys, os, io
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if hasattr(sys.stdout, 'buffer') and getattr(sys.stdout, 'encoding', '').lower() not in ('utf-8', 'utf8'):
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
import common as C
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import minimize
D0_CONTACT = 4.5
REP_AMP = 5.0
REP_SCALE = 0.5
RESTRAINT_K = 2.0
KT = 0.593
MC_STEPS = 20000
SNAP_EVERY = 200
N_REPLICAS = 5
THERMAL_DISP = 0.6
DG_PMHC_REPORTED = -7.2

def contact_energy(pair_e, d):
    well = pair_e * np.exp(-(d - D0_CONTACT) ** 2 / 2.0)
    rep = REP_AMP * np.exp(-(d - 3.0) / REP_SCALE)
    return well + rep

def total_energy(d, pair_es, d_ref=None):
    e = float(np.sum(contact_energy(pair_es, d)))
    if d_ref is not None:
        e += RESTRAINT_K * float(np.sum((d - d_ref) ** 2))
    return e

def run_replica(seed, pair_es):
    rng = np.random.default_rng(seed)
    d_start = rng.normal(D0_CONTACT + 1.0, THERMAL_DISP, size=len(pair_es))
    res = minimize(total_energy, d_start, args=(pair_es,), method='L-BFGS-B', bounds=[(2.8, 12.0)] * len(pair_es))
    d_min = res.x
    d = d_min.copy()
    e_cur = total_energy(d, pair_es, d_ref=d_min)
    rmsd_traj, e_traj = ([], [])
    rmsd0 = float(np.sqrt(np.mean((d - d_min) ** 2)))
    for step in range(1, MC_STEPS + 1):
        i = rng.integers(0, len(d))
        d_new = d.copy()
        d_new[i] += rng.normal(0, 0.25)
        if d_new[i] < 2.8:
            d_new[i] = 2.8
        e_new = total_energy(d_new, pair_es, d_ref=d_min)
        if e_new <= e_cur or rng.random() < np.exp(-(e_new - e_cur) / KT):
            d, e_cur = (d_new, e_new)
        if step % SNAP_EVERY == 0:
            rmsd_traj.append(float(np.sqrt(np.mean((d - d_min) ** 2))))
            e_traj.append(e_cur)
    return {'seed': seed, 'rmsd': np.array(rmsd_traj), 'energy': np.array(e_traj), 'd_min': d_min, 'rmsd_initial': rmsd0}

def main():
    epitope, binder = (C.EPITOPE, C.BINDER)
    pair_es = np.array([C.pair_energy(b, e) for b, e in zip(binder, epitope)])
    wt_energy = C.interface_energy(binder, epitope)
    print(f'[Step4] Wild-type 界面能量 (对齐对之和): {pair_es.sum():.2f} kcal/mol')
    reps = []
    for r in range(N_REPLICAS):
        seed = C.GLOBAL_SEED + 1 + r
        reps.append(run_replica(seed, pair_es))
        print(f'  replica seed={seed}: final E = {reps[-1]['energy'][-20:].mean():.2f} kcal/mol')
    rmsd_mat = np.vstack([r['rmsd'] for r in reps])
    rmsd_mean = rmsd_mat.mean(axis=0)
    rmsd_sd = rmsd_mat.std(axis=0, ddof=1)
    x = np.arange(1, len(rmsd_mean) + 1) * SNAP_EVERY / 1000.0
    final_e = np.array([r['energy'][-20:].mean() for r in reps])
    equil_frac = int(0.8 * len(reps[0]['rmsd']))
    equil_rmsd = rmsd_mat[:, equil_frac:]
    eq_mean = equil_rmsd.mean()
    eq_sd = equil_rmsd.mean(axis=1).std(ddof=1)
    summary = pd.DataFrame([{'Replica': f'R{r + 1}', 'Seed': reps[r]['seed'], 'Initial_RMSD_A': round(reps[r]['rmsd_initial'], 4), 'Equilibrium_RMSD_mean_A': round(equil_rmsd[r].mean(), 4), 'Final_Energy_kcal_mol': round(final_e[r], 3)} for r in range(N_REPLICAS)])
    summary.to_csv(os.path.join(C.TABLES, 'Table_S4_Replica_Summary.csv'), index=False, encoding='utf-8-sig')
    pd.DataFrame({'MC_steps_x1000': x, 'RMSD_mean_A': np.round(rmsd_mean, 4), 'RMSD_SD_A': np.round(rmsd_sd, 4)}).to_csv(os.path.join(C.TABLES, 'Table_S4_RMSD_Trajectory_Mean.csv'), index=False, encoding='utf-8-sig')
    pd.DataFrame([{'Parameter': 'Contact potential', 'Value': f'E_i(d) = E_pair_i*exp(-(d-{D0_CONTACT})^2/2) + {REP_AMP}*exp(-(d-3.0)/{REP_SCALE}) + {RESTRAINT_K}*(d-d_min)^2 (MC restraint)'}, {'Parameter': 'Pair energies (kcal/mol)', 'Value': np.round(pair_es, 3).tolist()}, {'Parameter': 'Temperature', 'Value': '300 K (kT = 0.593 kcal/mol)'}, {'Parameter': 'MC steps', 'Value': MC_STEPS}, {'Parameter': 'N replicas', 'Value': N_REPLICAS}, {'Parameter': 'Seeds', 'Value': [C.GLOBAL_SEED + 1 + r for r in range(N_REPLICAS)]}, {'Parameter': 'Equilibrium RMSD mean±SD (A)', 'Value': f'{eq_mean:.3f} ± {eq_sd:.3f}'}, {'Parameter': 'Final binder-peptide energy mean±SD (kcal/mol)', 'Value': f'{final_e.mean():.3f} ± {final_e.std(ddof=1):.3f}'}, {'Parameter': 'Reported pMHC MM/GBSA (external input)', 'Value': DG_PMHC_REPORTED}]).to_csv(os.path.join(C.TABLES, 'Table_S4_MC_Config.csv'), index=False, encoding='utf-8-sig')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))
    colors = plt.cm.viridis(np.linspace(0.1, 0.9, N_REPLICAS))
    for r in range(N_REPLICAS):
        ax1.plot(x, rmsd_mat[r], color=colors[r], alpha=0.45, linewidth=1)
    ax1.fill_between(x, rmsd_mean - rmsd_sd, rmsd_mean + rmsd_sd, color='#1B5E20', alpha=0.25, label='mean ± SD (5 replicas)')
    ax1.plot(x, rmsd_mean, color='#1B5E20', linewidth=2.5, label='mean RMSD')
    ax1.set_title('Coarse-Grained Relaxation: Contact RMSD\n(Metropolis MC, 5 independent replicas)', fontsize=14, fontweight='bold')
    ax1.set_xlabel('Monte Carlo step (×10³)', fontsize=12)
    ax1.set_ylabel('Contact RMSD from minimized geometry (Å)', fontsize=12)
    ax1.legend(loc='upper right')
    ax1.grid(True, linestyle=':', alpha=0.5)
    bars = ax2.bar(['Binder:Peptide\n(replicas mean±SD)', 'Peptide:MHC\n(reported MM/GBSA)'], [final_e.mean(), DG_PMHC_REPORTED], yerr=[final_e.std(ddof=1), 0], color=['#1E88E5', '#78909C'], edgecolor='black', width=0.5, capsize=10)
    for bar, v in zip(bars, [final_e.mean(), DG_PMHC_REPORTED]):
        ax2.text(bar.get_x() + bar.get_width() / 2.0, v - 0.35, f'{v:.2f}' + (' ± %.2f' % final_e.std(ddof=1) if v == final_e.mean() else ' (reported)'), ha='center', va='top', fontsize=11, fontweight='bold')
    ax2.set_ylabel('Interface energy (kcal/mol)', fontsize=12)
    ax2.set_title('Binder:Peptide vs Peptide:MHC Interaction Energy', fontsize=14, fontweight='bold')
    ax2.set_ylim(-12, 0)
    ax2.grid(axis='y', linestyle='--', alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(C.RESULTS, 'Figure4_Stability_Relaxation.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'  平衡期 RMSD = {eq_mean:.3f} ± {eq_sd:.3f} Å (5 replicas)')
    print(f'  终态界面能量 = {final_e.mean():.3f} ± {final_e.std(ddof=1):.3f} kcal/mol')
    print('[Step4] 完成: Figure4 + Table_S4 已输出到 W/')
if __name__ == '__main__':
    main()
