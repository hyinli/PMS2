import sys, os, time, traceback, platform, io
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding='utf-8', errors='replace')
import common as C
STEPS = [('Step1_Signal_Extraction', 'PMS2_Step1_Signal_Extraction.py'), ('Step2_Enrichment', 'PMS2_Step2_Enrichment.py'), ('Step3_Binder_Design', 'PMS2_Step3_Binder_Design.py'), ('Step4_Stability', 'PMS2_Step4_Stability_Test.py'), ('Step5_Specificity', 'PMS2_Step5_Specificity.py'), ('Step6_Mutation_Robustness', 'PMS2_Step6_Mutation_Robustness.py'), ('Step7_Ternary_Complex', 'PMS2_Step7_Ternary_Complex.py'), ('Figure2B_Radar', 'PMS2_Figure2B_Radar.py')]
import importlib

def main():
    log_path = os.path.join(C.W_DIR, 'run_log.txt')
    summary_path = os.path.join(C.W_DIR, 'run_summary.txt')
    log_lines = []

    def log(msg):
        line = f'[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}'
        print(line)
        log_lines.append(line)
    import numpy, pandas, matplotlib, scipy, seaborn, gseapy
    log(f'Python {sys.version.split()[0]} | {platform.platform()}')
    log(f'numpy {numpy.__version__}, pandas {pandas.__version__}, matplotlib {matplotlib.__version__}, scipy {scipy.__version__}, seaborn {seaborn.__version__}, gseapy {gseapy.__version__}')
    log(f'Global seed = {C.GLOBAL_SEED}; Epitope = {C.EPITOPE}; Binder = {C.BINDER}')
    results = {}
    for name, mod_file in STEPS:
        mod_name = mod_file[:-3]
        log(f'===== RUN {name} ({mod_file}) =====')
        t0 = time.time()
        try:
            mod = importlib.import_module(mod_name)
            importlib.reload(mod)
            mod.main()
            dt = time.time() - t0
            log(f'OK  {name}  ({dt:.1f} s)')
            results[name] = 'OK'
        except Exception as e:
            dt = time.time() - t0
            log(f'FAIL {name}  ({dt:.1f} s): {e}')
            log_lines.extend(('    ' + ln for ln in traceback.format_exc().splitlines()))
            results[name] = f'FAIL: {e}'
    log('===== DONE =====')
    with open(log_path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(log_lines))
    with open(summary_path, 'w', encoding='utf-8') as f:
        f.write('PMS2 论文计算流程 — 真实运行汇总\n')
        f.write(f'运行时间: {time.strftime('%Y-%m-%d %H:%M:%S')}\n')
        f.write(f'Python: {sys.version.split()[0]}; seed={C.GLOBAL_SEED}\n\n')
        for name, st in results.items():
            f.write(f'{name}: {st}\n')
        f.write('\n输出清单 (W/results, W/tables):\n')
        for d in (C.RESULTS, C.TABLES):
            for fn in sorted(os.listdir(d)):
                p = os.path.join(d, fn)
                f.write(f'  {os.path.relpath(p, C.W_DIR)}  ({os.path.getsize(p) / 1024:.1f} KB)\n')
    print(f'\n汇总: {summary_path}')
if __name__ == '__main__':
    main()
