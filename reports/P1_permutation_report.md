# P1 供体级精确置换检验报告

日期：2026-12-04。数据状态：REAL_DATA_EXACT_PERMUTATION。分析记录，不是论文 Results/Conclusions。

## 预注册与设计
- `PREREG_permutation.md`，写于结果计算前。
- 供体级均值的组间中位数差为统计量；穷举全部供体标签组合（TAURUS 969 种，CELLxGENE 924 种），双侧精确 p 含观察值本身。

## 结果
| 数据集 | 置换显著 /10 | MWU 显著 /10 | 判定一致率 | 最小置换 p |
|---|---:|---:|---:|---:|
| CELLxGENE CD vs HC | 5 | 4 | 0.90 | 0.0130 |
| CELLxGENE UC vs HC | 1 | 2 | 0.90 | 0.0130 |
| TAURUS CD vs Healthy | 0 | 1 | 0.90 | 0.0702 |

## 判读
1. 精确置换与 Mann–Whitney 在三个队列中各有 1 个模块判定不一致，一致率 0.90；小样本下两种供体级检验并非完全等价。
2. TAURUS 健康供体仅 3 例，最小可达双侧 p 为 2/969≈0.0021，但本队列中 10 个模块无一达到 p<0.05；此前 MWU 判为显著的 1 个模块在精确置换下不显著。
3. 结合此前结果：TAURUS ILC 的供体级证据在更保守的精确检验下进一步减弱；独立 CELLxGENE 队列 CD vs HC 仍有 5/10 模块供体级显著。
4. 限制：置换仅随机化供体标签，不解决细胞组成差异；小样本 p 值离散，不应把 0.05 附近的差异解释为稳定结论。

## 产物
- `PREREG_permutation.md`、`scripts/p1_permutation_exact.py`
- `results/P1_permutation_result.json/.csv`、`results/P1_permutation_stdout.txt`
