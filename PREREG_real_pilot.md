# P1 真实数据试点预注册（写于任何真实结果计算之前）

时间：2026-12-04 10:40。本文件独立于已冻结的 `PREREG.md`，仅定义 ILC 对象的试点分析，不得事后修改主要终点。

## 数据
- TAURUS 修正版 Zenodo 14007626，`ilc_final.h5ad`；MD5 df390b48e8630129d233fa94d6c57ce7 已核验。
- 仅使用 obs 中的 `Patient`、`Disease`、`Treatment`、`Remission_status` 与 var 基因名；不下载/不解析其他 compartments。

## 主要终点
- 基因模块：预定义干扰素刺激基因集 ISG15, IFIT1, IFIT2, IFIT3, MX1, OAS1, OAS2, STAT1, IRF7, ISG20。细胞中取可用基因的表达均值作为模块评分（X 为 log1p 尺度）。
- 对比：CD 患者中 Treatment=Pre vs Post；以 Patient 为配对单位。
- 细胞级对照：Mann–Whitney U（把细胞当独立单位），仅作方法学对照。
- 供体级主分析：仅保留同时有 Pre 和 Post 的 CD 患者；计算每患者 Post−Pre 的模块评分差，用 Wilcoxon 符号秩检验（双侧）。
- 显著性保留率定义：细胞级 p<0.05 且供体级 p<0.05 为保留；细胞级显著而供体级不显著为丢失。
- 纳入门槛：配对患者数 ≥3；不满足则只报告描述性统计，不进入主判定。

## 禁止
- 禁止事后更换基因集、分组或检验方法。
- 禁止把此试点结果外推为疾病机制。
