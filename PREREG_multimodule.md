# P1 多模块供体级审计预注册（写于任何多模块结果计算之前）

时间：2026-12-04 10:48。文件冻结后不得事后修改主要终点、基因集、分组或检验方法。
本预注册独立于 `PREREG_real_pilot.md`，是其扩展：从 1 个干扰素模块扩展到 10 个预设功能模块。

## 数据与分析对象
- TAURUS 修正版 Zenodo 14007626，`ilc_final.h5ad`，MD5 df390b48e8630129d233fa94d6c57ce7。
- 仅用 obs 的 `Patient`、`Disease`、`Treatment` 与 var 基因 symbol；不解析其他 compartments。
- 分组：Disease == "CD"；Treatment == "Pre" vs "Post"；配对单位 Patient。

## 固定基因模块（10 个，按下列基因列表原样使用，不许增删）
1. IFN_I: ISG15, IFIT1, IFIT2, IFIT3, MX1, OAS1, OAS2, STAT1, IRF7, ISG20
2. AntigenPresentation: HLA-DRA, HLA-DRB1, CD74, CIITA, TAP1, TAP2, HLA-A, HLA-B, HLA-C, B2M
3. Cytotoxicity: GZMB, PRF1, GNLY, NKG7, KLRD1, KLRF1, FGFBP2, GZMA, CTSW, CCL5
4. ILC1_Th1: IFNG, TBX21, IL12RB1, IL12RB2, STAT4, TNF, LTA, IRF1
5. ILC2: GATA3, IL5, IL13, IL4R, AREG, IL17RB, PTGDR2, IL9R
6. ILC3_Th17: RORC, IL22, IL17A, IL17F, IL23R, CCR6, AHR, IL1R1, IL7R
7. Treg_suppression: FOXP3, IL2RA, CTLA4, TIGIT, TNFRSF18, IKZF2, LRRC32
8. NK_receptors: NCAM1, KLRD1, KLRC1, NCR1, NCR3, FCGR3A, IL2RB, TYROBP
9. Tissue_residency: CD69, ITGAE, ITGA1, CCR7, SELL, CXCR6, ZNF683, RUNX3
10. Proliferation: MKI67, TOP2A, PCNA, CCNB1, CDK1, MCM2, TYMS, RRM2

## 评分与统计（预先固定）
- 每细胞模块评分 = 该细胞中该模块**已检测到（非零）基因的表达均值**；未检测到任何基因的细胞记 0（X 为 log1p 尺度）。使用共享实现 `scripts/p1_h5ad.py:module_scores`。
- 细胞级对照：Mann–Whitney U 双侧（细胞视为独立单位），报告 p 与 Post−Pre 中位数差。
- 供体级主分析：仅保留同时有 Pre 和 Post 的 CD 患者；每患者计算 Post−Pre 的细胞均值差；Wilcoxon 符号秩双侧检验。配对患者数 <3 则该模块只报告描述统计，不进入主判定。
- 多重检验：对 10 个模块的细胞级 p 和供体级 p 分别做 BH 校正，作为次要终点；主要终点使用未校正 α=0.05。

## 主要终点
1. **显著性保留率** = 细胞级 p<0.05 的模块中，供体级 p<0.05 的比例。同时报告全部 10 模块中供体级保留的比例。
2. **方向一致性** = 细胞级中位数差方向与供体级配对差中位数方向一致的模块比例。
3. **BH 校正后保留率**（次要）= 细胞级 BH q<0.05 且供体级 BH q<0.05 的模块数 / 细胞级 BH q<0.05 的模块数。

## 低检测率规则（预先固定）
若某模块在 <50% 的 CD 细胞中检测不到任何基因，标记为 `low_detection`，**仍纳入主判定**；另在敏感性描述中单列，不做事后剔除或换基因。

## 本阶段明确不做
- 不计算方向翻转率：需要第二套参考/注释体系，留待第二数据源阶段。
- 不做标签映射一致性：同上。
- 不写论文 Results/Conclusions；不外推为疾病机制。
- 不因结果方向更换基因集、分组、检验或阈值。
