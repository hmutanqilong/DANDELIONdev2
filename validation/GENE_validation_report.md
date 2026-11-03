# DANDELIONdev2 0.1.3：GENE 实际数据验证

验证日期：2026-10-26。开发分支：feat/mdact-fdr；原始基线：e98eb71。

## 实现范围

默认仍为 DACT，原输出结构保留。手动设置 method = "MDACT" 才启用新方法。
MDACT 使用 HDMT::null_estimation 估计复合零假设比例，计算原始联合统计量，
经 MDACT 复合零分布 CDF 校准后，进入原有的 per-exposure qvalue 流程。
保留原先 qvalue 失败时以 pi0 = 1 重试的策略；此次两次真实 MDACT 运行均未触发重试。
未增加 BH、JC、MaxP 或额外的边际 P 值筛选。

MDACT 的 gene_pairs 保留所有原有列，仅新增 DANDELION_qvalue。
DANDELION_pval 按约定保存未经 CDF 校准的联合分数；
DANDELION_qvalue 来源于校准后的 P，内部仍按 q <= target_fdr 筛选。
完整结果中另存 mat.p_calibrated、mat.q、diagnostics 和用于更新阈值的上下文。
GENE 和 SNP 共用新计算逻辑；本报告记录 GENE 验证，后续 SNP 实际数据验证见 [SNP 报告](SNP_validation_report.md)。

## 数据和参数

使用用户提供的 T1D / M1.001 / CD4stim8hr 数据与原始结果，
固定原结果的 1,295 个 peripheral candidates，使用相同 hg38 注释过滤、
dist = 5e6、burden_threshold = 2.7e-6。
主要比较使用 target_fdr = 0.1；0.05 用于验证阈值更新。
DPG 数按 gene_pairs$med_gene 去重；IRF4 pairs 指 peripheral 注释为 IRF4 的配对。

| 运行 | FDR 阈值 | pairs | DPG | IRF4 pairs |
|---|---:|---:|---:|---:|
| 用户提供的原始 DACT | 0.1 | 9,690 | 9,021 | 9,018 |
| 新版默认 DACT | 0.1 | 9,690 | 9,021 | 9,018 |
| 新版 MDACT | 0.1 | 853 | 138 | 8 |
| 新版 MDACT 独立重跑 | 0.05 | 257 | 55 | 0 |

新版 DACT 的完整 RDS（除时间戳外）以及注释后的全部 pairs、列和顺序，
均通过与用户提供原始结果的数值比较（容差 1e-12）。
DACT 验证使用 20 个外部 worker 分批调用原有计算，再按原始顺序拼接完整矩阵；
每个 exposure 的检验集合和统计计算保持不变。
曾启动的原包全量串行重跑因速度原因中止，最终对照为用户提供的原始 RDS/TSV，
不将中止运行计为完成。

两次 MDACT 均有 1,295 个成功 exposure，无估计失败，无 qvalue 重试。
FDR 0.1 的 853 pairs 中，原始 trans P 和 burden P 均小于 0.05，
最大值分别为 0.005284515 和 0.0343909。这是结果检查，未用于额外筛选。
经验 CDF 有有限样本非单调现象时，使用限制到 [0,1] 的累积最大值修复；
0.1 运行中有 23 个 exposure 的修复幅度超过 1e-10，最大约 0.006334。
相关诊断保存在 mdact_diagnostics.tsv。

## 不重跑分析即可更新 FDR

完整 RDS 读回后，将 0.1 更新至 0.05，完整结果与独立 0.05 重跑一致；
重新 annotation_gene 后的 pairs 和 region 注释也一致。
再将 0.05 放宽至 0.1，可恢复原始完整结果。
本次更新耗时 6.89 秒；独立 MDACT 分析约 10.5 分钟。

~~~r
library(DANDELIONdev2)

# 初次分析：在现有 dandelion() 参数中加入 method = "MDACT"
# 保存完整返回对象，而不仅是 gene_pairs。
saveRDS(med_assoc, "med_assoc.rds")

med_assoc <- readRDS("med_assoc.rds")
med_assoc_005 <- update_fdr(med_assoc, target_fdr = 0.05)
med_assoc_anno_005 <- annotation_gene(
  med_assoc_005$calc_pair, gene_info = gencode,
  gene_id_col = "gene_id", symbol_col = "gene_name"
)
gene_pairs_005 <- med_assoc_anno_005$gene_pair_annotated
~~~

MDACT 使用已保存的所有 q 值，允许收紧或放宽阈值。
旧 DACT 完整结果也可使用 update_fdr，但需提供原始 p_burden；
其 q 值按原有流程从已保存的 mat.p 重新计算，原输出结构不变。

## 验证记录

- 打包后的测试：160 项断言通过，0 失败，0 警告；1 项因 data-raw 不随包发布而跳过。
- R CMD check：0 errors、0 warnings、2 NOTEs。NOTE 为 Windows 下未安装可选 pbmcapply，以及原有内置数据导致安装体积约 5.3 MB。
- 已验证默认兼容性、GENE/SNP 路径、空输出、NA 对齐、CDF 数值、失败诊断、PSOCK、
  阈值收紧与放宽、RDS 往返和注释结果。
- 独立代码审查发现并修复 PSOCK 未继承显式 lib.loc 的问题，已增加回归测试。
- 运行记录：0.05 分析保存全部结果后，验证脚本在运行中被编辑，导致脚本末尾读取错误；
  随后用独立固定脚本核验完整结果、矩阵和注释，全部通过。该次脚本退出不计为成功退出。

日志：
- [DACT 完整兼容性](../.validation/dact-comparison.log)
- [MDACT 与阈值更新](../.validation/mdact-comparison.log)
- [R CMD check](../.validation/DANDELIONdev2.Rcheck/00check.log)
- [打包测试](../.validation/DANDELIONdev2.Rcheck/tests/testthat.Rout)

## 交付文件

结果位于 .validation/results/gene_level：

- [MDACT FDR 0.1 gene_pairs](../.validation/results/gene_level/mdact_gene_pairs.tsv)
- [MDACT 完整结果，可更新阈值](../.validation/results/gene_level/mdact_result.rds)
- [MDACT FDR 0.05 gene_pairs](../.validation/results/gene_level/mdact_updated_005_gene_pairs.tsv)
- [IRF4 配对及原始 trans/burden P](../.validation/results/gene_level/IRF4_MDACT_evidence.tsv)
- [结果汇总](../.validation/results/gene_level/comparison_summary.tsv)
- [复现入口](README.md)

安装包：
- [源代码包](../DANDELIONdev2_0.1.3.tar.gz)
- [Windows 二进制包](../.validation/results/DANDELIONdev2_0.1.3.zip)

最终版本安装在 .validation/final-library，用于验证。
原始输入和用户运行脚本未改动，系统安装包未替换。
修改位于本地开发分支，未推送 GitHub。
