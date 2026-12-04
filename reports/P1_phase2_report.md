# P1 阶段二报告：十模块供体级审计

日期：2026-12-04。数据状态：REAL_DATA_MULTIMODULE。本文为分析结果记录，不是论文 Results/Conclusions。

## 预注册
- `PREREG_multimodule.md`，写于 2026-12-04 10:48，早于本脚本运行。
- 10 个固定功能模块，CD 患者 Treatment=Pre vs Post，配对单位 Patient，α=0.05。
- 主要终点：显著性保留率；次要终点：BH 校正后保留率、方向一致性。

## 实现修正记录
- 发现 `p1_real_pilot.py` 旧版 `module_scores()` 对同一细胞的多个模块基因采用覆盖写入，而非取均值，与 `PREREG_real_pilot.md` 不符。
- 修正：新增共享实现 `scripts/p1_h5ad.py:module_scores()`，按细胞对检出基因求均值；重跑真实试点。旧输出备份为 `results/*_pre_fix.*`。
- 修正后单模块试点：细胞级 p=3.047e-05，供体级 p=0.1205，显著性**未保留**。修正前输出的"保留"结论作废。

## 关键结果（n=3,680 细胞；CD Pre 1,101 / Post 902；配对患者 15）
- 细胞级显著模块：7/10。
- 细胞级显著者中供体级仍显著：5/7，**显著性保留率=0.714**。
- 全部模块中供体级显著：5/10，**保留率=0.500**。
- BH 校正后：细胞级显著 7/10，两级均显著 3/7，**校正后保留率=0.429**。
- 方向一致性：5/10=0.500（按预注册定义，含效应近零的非显著模块；此值不要解释为"一半结论方向错误"）。
- 低检出模块：2 个（Cytotoxicity 0.462，Proliferation 0.126），按预注册仍纳入主判定。

| 模块 | 细胞级 p | 供体级 p | 方向一致 | 备注 |
|---|---:|---:|---|---|
| IFN_I | 3.05e-05 | 0.121 | 否 | 与修正后单模块试点一致 |
| AntigenPresentation | 8.47e-15 | 0.012 | 是 | BH 双显著 |
| Cytotoxicity | 0.460 | 0.151 | 否 | low_detection |
| ILC1_Th1 | 1.22e-07 | 0.041 | 是 | 未通过 BH 供体级 |
| ILC2 | 8.59e-12 | 0.0034 | 是 | BH 双显著 |
| ILC3_Th17 | 2.21e-16 | 0.0012 | 是 | BH 双显著 |
| Treg_suppression | 0.713 | 0.804 | 否 | — |
| NK_receptors | 0.028 | 0.639 | 否 | — |
| Tissue_residency | 1.35e-06 | 0.030 | 是 | 未通过 BH 供体级 |
| Proliferation | 0.555 | 0.762 | 否 | low_detection |

## 判读边界
1. 仅一个细胞区室（ILC）、一个疾病对比（CD Pre vs Post）、一个数据集；**不可外推**到其他疾病、细胞类型或平台。
2. 显著性保留率 0.714 是高估风险指标而非疾病结论：它量化"以细胞为独立单位会多报多少显著性"。
3. BH 校正后保留率降至 0.429，提示未校正阈值对结论影响较大。
4. 方向一致性采用中位数差；多个模块中位数差为 0（离散表达），因此该指标在这个对象上信息量有限。
5. 本阶段未计算方向翻转率与标签映射一致性，因为尚无第二参考/注释体系；见阶段二后续任务。

## 产物
- `results/P1_multimodule_result.json`
- `results/P1_multimodule_modules.csv`
- `results/P1_multimodule_stdout.txt`
- `scripts/p1_h5ad.py`、`scripts/p1_multimodule_audit.py`
