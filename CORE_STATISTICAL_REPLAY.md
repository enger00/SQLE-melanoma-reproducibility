# Completed core replay record

Historical version names identify the audited source files. Current candidate: V27.1.

# 核心统计复现报告

本轮重新执行了核心分析，逐字段比较结果见 replay/core_reanalysis_comparison.csv。全部 22,634 个比较项在相对容差 1e-9、绝对容差 1e-12 内一致，缺失估计按双方 NA 处理。比较项是字段级记录，不能当作独立统计检验数量。

| 模块 | 实际重算 | 复现边界 |
| --- | --- | --- |
| A | 441 例 SQLE/15 基因评分、三种选择策略、2000 次 bootstrap CI、P 与原家族 BH q | 输入是历史 TCGA 表达/临床导出。另从完整 RSEM 原矩阵重建并核对全部旧 59 基因值。 |
| B | GSE65904 214 例、GSE54467 79 例相关性、2000 次 CI、P 与两检验 BH q | 两个原选基因导出起算。上游选探针过程未完整独立重建。 |
| C | 384 同集的原调整相关、原 bootstrap CI、免疫/checkpoint 及细胞估计的 Fisher-z CI 和 BH q | 原协变量与纯度合并表。重算 full-matrix MCP-counter/xCell，保留三种模型与全部算法输出。 |
| D | TCGA、GSE65904、Hugo 的全基因排名、全部 3478 个 GSEA 记录、原始家族 P/q、NES | 原 RSEM、GEO matrix 与 GPL 映射、Hugo workbook 重建。MSigDB 2025.1.Hs 字节、完整 RNG 调用顺序和参数一致。保留 22 条 Hugo NA。 |
| E | 从两套完整原始沉积矩阵提取 SQLE 和评分，重建所有5/10/20阈值结果，包括主 10/8 对及18检验 BH q | 原始 GSE72056 为归一化 log2(TPM/10+1)，New 为 RSEM 估计计数。使用已冻结注释导出。原始注释导出构建仍未重建。 |
| F | 同集382例/189事件的连续Cox与辅助结果；Riaz49、Hugo25、Liu115的连续Logistic、Wald CI、P及原BH家族 | Cox 从旧临床表重建。Hugo 从原 workbook/metadata 重建。Riaz/Liu 从冻结基线患者表重新拟合。 |

字段核对计数如下。

```
module  status    
A_F     REPRODUCED      189
B       REPRODUCED       12
C       REPRODUCED     1436
D       REPRODUCED    20868
E       REPRODUCED      108
F       REPRODUCED       21
```

原始 patient_selection_manifest 的1321条三策略选择记录、核心流程对应的27条队列流量记录及全部18份单细胞配对观察表均一致（历史扩展流量表共52条，本轮仅复算核心27条），记录于 replay/sample_selection_checks.csv。New-derived 7/8 同向及评分阴性原值保留。CI、P 与 q 逐项比较，未通过更换截断值、方法或队列调整结果。

## 输入与软件

SOURCE_INPUT_SHA256.csv 包含 38 个已检查条目，其中 37 项与历史哈希相符。旧“缺失”清单描述的是公开包缺少的输入，本轮从本地找回多项原始字节。Liu2019_addData.zip 当前哈希与历史不符，因此排除该压缩包。独立的解压计数文件与临床表各自匹配历史哈希。仍不能声称恢复原压缩包的来源链。

实际读取了 Phase 3.5 的七项指定材料、输入台账、历史脚本和资源哈希、核心原结果 CSV、V26 补充表 S4 及结果注册表。读取并计算了 recovered_input_manifest 所列运行输入，包括两套单细胞完整矩阵、TCGA 原 RSEM、GSE65904 matrix/GPL 和 Hugo workbook。只有哈希符合的文件被用于模型。所有命令及退出状态见 replay/analysis_command_status.json。使用 R4.6.1、survival3.8.9、fgsea1.38.0、EPIC1.1.7 等记录版本，随机种子为20261201。Python包版本完整保存。Windows locale、GSEA tied ranks、eps下界和EPIC诊断警告保存在运行日志，完整拟合顺序与历史一致。

## 尚未复现的内容

REMAINING_GAPS.csv 逐项列出上游临床/纯度导出、原选探针导出、注释构建、Riaz/Liu基线抽取、Liu归档哈希冲突及全新环境安装缺口。这些项目标为 NOT_REPRODUCED 或 HASH_MISMATCH。未把获得的部分推断复现写为完整原始数据到所有结论复现。该阶段已按可得输入结束恢复。

## 文件完整性与发布

V26主稿、补充稿、正式Figure1–4/S1–S6及历史统计文件保留原位。独立运行数据在 independent_work。recalculated_results保存本次输出，reproducible_scripts保存实际执行脚本。部分脚本为有标记的原脚本段落提取，移除了不属于本轮的MI/CNA与对接执行段，统计核心未改变。公开仓库没有写入。本地 proposed_repository_updates 包含 README、CITATION、供体来源、环境及数据哈希说明。Release v1.0.0、Zenodo和许可改变仍需作者明确批准。

完整ZIP包括报告、对照CSV、运行日志、脚本、结果、哈希及本地仓库更新提案。大型原始矩阵、第三方软件缓存、GMT与完整临床输入留在 independent_work 和原项目位置，不重复装入ZIP。它们的可访问公共来源、路径、版本和SHA见 SOURCE_INPUT_SHA256.csv及dependency_hash_checks.csv。既往绘图复现范围见 Phase3.5 evidence/repository_clean_run_report.md，本轮新增的是上述统计重算。


资源字节检查发现未用于运行的 xCell 开发缓存 xCell_ImmPort.zip 与早期台账不符，已作为缓存差异保留。实际调用的 xCell.R、xCell.data.rda、MCP-counter 源码及签名、GMT 和执行脚本均通过历史哈希检查。公开更新提案已去除来源清单中的本机绝对用户名路径。该提案仅包括文档与版本/来源记录，未装入原始临床、病理、签名、矩阵、GMT 或第三方库。


## Public path mapping

Comparison: replay/core_reanalysis_comparison.csv.
Commands: replay/analysis_command_status.json.
Selection checks, resource hashes and scripts: replay/.
Input sources: SOURCE_INPUT_SHA256.csv.
Original private workspace and logs remain with the authors. Complete upstream reconstruction is outside the portable public workflow.
