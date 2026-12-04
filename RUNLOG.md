# P1 运行日志

日期格式：YYYY-MM-DD HH:MM。仅记录操作，不记录未经核验的结论。

## 2026-12-04
- 10:11 建立项目目录与 README/PREREG/DATASETS/DECISIONS/RUNLOG。
- 10:12 开始阶段零：编写本体映射与供体级审计脚本骨架，使用模拟数据跑通。
- 状态：未分析真实数据，未生成论文 Results/Conclusions。
- 10:15 模拟管线跑通：2000 细胞/10 供体；细胞级 p=1.13e-4，供体级 p=0.841，显著性未保留（SIMULATED_NOT_REAL）。输出 `results/SIMULATED_p1_smoke.json/.csv`。
- 10:15 数据源可达性核验：GEO GSE282122、Zenodo 14007626、PANGEA DOI、CELLxGENE = 200；Cell Ontology OBO 超时。结果见 `results/P1_source_check.json`。
- 10:16 生成 `reports/P1_phase0_report.md`；冻结 PREREG SHA-256=c5031640…b1767。
- 10:22–10:34 下载 Zenodo 14007626 三个文件：paired_sample_list.csv、ilc_final.h5ad、UMAP_combined_objects.txt.gz；MD5 与 Zenodo API 全一致。
- 10:36 髓系对象下载失败（curl error 18，9 MB/397 MB），重命名为 `.partial`，不进入分析。
- 10:40 写入 `PREREG_real_pilot.md`（真实试点预注册，先于任何结果）。
- 10:42 运行 `p1_real_pilot.py`：15 例配对 CD 患者；细胞级 p=0.0367，供体级 p=0.0215，显著性保留；输出 `results/P1_real_pilot_result.json`。
- 10:45 生成 `reports/P1_phase1_report.md`。
- 10:47 发现单模块试点评分实现偏差：同细胞多个基因被覆盖写入而非取均值。备份旧结果为 `*_pre_fix.*`。
- 10:48 写入 `PREREG_multimodule.md`（10 个固定功能模块，先于多模块结果）。
- 10:48 修复：`scripts/p1_h5ad.py` 统一实现按细胞取检出基因均值；`p1_real_pilot.py` 改用该实现并重跑。修正后细胞级 p=3.05e-05、供体级 p=0.121，显著性未保留；此前"保留"结论作废。
- 10:49 首次运行多模块脚本因 `as_index=False` 导致 unstack 失败（TypeError: Series.dropna()），已修正 groupby 写法。
- 10:50 多模块审计完成：10 模块，细胞级显著 7，供体级保留 5（保留率 0.714），BH 后保留率 0.429，方向一致性 0.500。输出 `results/P1_multimodule_result.json/.csv`。
- 10:51 生成 `reports/P1_phase2_report.md`；状态 CONDITIONAL PASS（单区室/单对比，未做跨参考）。
- 10:52 拉取 CELLxGENE 全部公开数据集元数据（n=2,302），筛出 409 个候选；生成 `reports/P1_second_source_report.md`。
- 10:55 下载首选第二数据源 `9bfecd44…`（183,688,176 字节，与 Content-Length 一致）：IBD and HC 10x，46,700 细胞，18 供体。
- 11:03 写入 `PREREG_cross_dataset.md`：10 模块跨数据集方向翻转，B 数据 CPM10k+log1p，供体级 MWU。
- 11:05 跨数据集审计完成：方向翻转 4/10=0.400；两级均显著 0；A 无亚型标签导致标签映射不可评估。输出 `results/P1_cross_dataset_result.json/.csv`。
- 11:06 核对敏感性：4 个翻转均由 B 侧效应=0 触发；双方效应均非零的 3 模块翻转 0/3。生成 `reports/P1_cross_dataset_report.md`。
- 11:09 写入 `PREREG_second_cohort.md`：独立队列十模块供体级审计，供体均值主评分，组间 MWU。
- 11:09 首次运行误用供体内配对（供体与疾病绑定），60/60 NOT_EVALUABLE；改为预注册规定的组间比较。
- 11:10 独立队列审计完成：CD vs HC 保留率 4/10=0.400；UC vs HC 2/8=0.250（BH 后 0）；三个细胞类型分层供体级结论一致。输出 `results/P1_second_cohort_result.json/.csv`。
- 11:11 生成 `reports/P1_second_cohort_report.md`。
- 11:27 写入 `PREREG_annotation_granularity.md`：G0/G2/G5 三档注释粒度，结论一致率与方向一致率。
- 11:28 修正两处实现错误：G0 掩码类型、分层后评分数组未同步切片；未改预注册终点。
- 11:29 粒度审计完成：CD vs HC 结论一致率 0.40–0.80，UC vs HC 0.50–0.80；方向一致率最低 0.40。输出 `results/P1_annotation_granularity_result.json/.csv`。
- 11:30 生成 `reports/P1_annotation_granularity_report.md`。
- 11:54 写入 `PREREG_label_mapping.md`：两独立研究 CL 标签精确匹配审计。
- 11:59 单连接下载 colon stromal 停滞在 20 MB/180 MB，停止后改 16 段并行下载；12:05 完成并逐段校验（189,675,480 字节）。
- 12:10 CL OBO 下载两次超时，祖先层按预注册标记不可评估。
- 12:10 跨研究标签映射完成：5 vs 7 标签，精确 CL 交集 0，Jaccard 0，无命名歧义/同义合并。输出 `results/P1_label_mapping_result.json/.csv`。
- 12:11 生成 `reports/P1_label_mapping_report.md`。
- 14:11 用户要求完成剩余祖先层。CL OBO 仍不可得：purl HEAD 超时、GitHub release 代理 502、本地文件仅 10,141,696 字节且截断。
- 14:14 写入 `PREREG_label_mapping_clarification.md`：祖先关系改由 EBI OLS4 Cell Ontology 接口获取，不使用字符串近似。
- 14:14 祖先层完成：12/12 CL ID 查询成功；A→B 覆盖 3/5=0.600，B→A 0/7=0.000，共享祖先 CL:0000499、CL:0000542。更新 `results/P1_label_mapping_result.json` 与报告。至此无遗留未完成分析环节。
- 14:42 用户要求继续获取 OBO 归档。purl 单连接约 24 KB/s 超时、16 段并行全部 502、Python 直连超时。改用 GitHub raw 镜像。
- 14:44 探测确认 `raw.githubusercontent.com/obophenotype/cell-ontology/master/cl.obo` 支持 Range（19,846,560 B）。16 段 Python 并行下载逐段校验通过；文件 21,069 term，SHA-256 f6c5911182da822693ac55e5cc3ca240301ac93e9a0b2494e87909705c852941。脚本 `scripts/fetch_cl_obo.py`。
- 14:45 用本地 OBO 重跑 `p1_label_mapping.py`：A→B 0.600、B→A 0.000，与 OLS 一致；共享祖先 15（OBO 闭包含自身）。
- 14:47 交叉验证 `p1_obo_vs_ols.py`：统一定义后两者覆盖率完全相同；共享祖先 15 vs 14，差异为查询词自身；逐 ID 祖先集合 Jaccard 0.857–0.937。结果 `results/P1_obo_vs_ols_result.json`，报告已更新。
- 15:15 写入 `PREREG_permutation.md`：供体级精确置换检验（穷举 969/924 组合）。
- 15:29 置换检验完成：CELLxGENE CD vs HC 置换显著 5/10、UC vs HC 1/10、TAURUS CD vs Healthy 0/10；与 MWU 判定一致率均 0.90。输出 `results/P1_permutation_result.json/.csv`。
- 15:30 生成 `reports/P1_permutation_report.md`。
