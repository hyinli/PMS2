# P1 阶段零报告（构建与模拟跑通）

日期：2026-12-04。状态：CONDITIONAL PASS，尚未进入真实数据分析。

## 已完成
- 独立目录与项目章程：README、PREREG、DATASETS、DECISIONS、RUNLOG。
- 工具骨架：`p1_core.py`（供体级汇总、细胞级对照、Jaccard、方向翻转率）、`p1_run_simulated.py`、`p1_source_check.py`。
- 模拟数据跑通：2000 细胞 / 10 供体。细胞级 p=1.13e-4，供体级 p=0.841，显著性未保留；标签映射 Jaccard=0.50；方向翻转率=0.333。输出文件均标记 `SIMULATED_NOT_REAL`。
- 数据源 HTTP 可达性：GEO GSE282122、Zenodo 14007626、PANGEA DOI、CELLxGENE 均 200；Cell Ontology OBO 读取超时。

## 关键冻结值（SHA-256）
- PREREG.md: c503164027fc747ead7012867bf3d58e97ca48a2cbebb5e40a31df66712b1767
- p1_core.py: bc7c42af9e7af637f96150c91cca1d32b89e25c3190001ee3d073d58c6ed1051
- p1_run_simulated.py: fce799667526c4f0fcb98f96bf1c768c707ed10ff609ec5165cdc6b17e4abb37

## 限制
- 模拟数据仅验证脚本，不构成任何生物学证据。
- HTTP 200 不等于许可合规或文件完整；真实数据进入前须记录 SHA-256 与许可。
- Cell Ontology OBO 超时可能为本机代理/网络问题，需重试或改用本地镜像。

## 下一步（阶段一前置）
1. 下载并校验 TAURUS 修正版与至少 1 个对照队列；确认供体标识。
2. 建立真实细胞类型标签映射表（含失败清单）。
3. 仅在满足 ≥3 供体/组的疾病中计算主要终点。
