# DANDELIONdev2 0.1.3：SNP 实际数据验证

日期：2026-10-26。开发分支：feat/mdact-fdr；旧包基线：e98eb71（0.1.2）。
本报告承接 [GENE 验证](GENE_validation_report.md)，主要 SNP 阈值为 FDR 0.05。

## 结果

数据为用户提供的 eQTLGen trans-eQTL、eBMD GWAS 和 Ribs burden。
按原脚本构造 1,553 个候选 SNP，输入 trans 矩阵包含 15,057 个基因；
使用原有 hg19 参考、cis 注释、GWAS P < 5e-5、burden 阈值 2.7e-6、
burden 基因周围 ±100 kb，以及分析距离 5 Mb。

| 运行 | FDR | pairs | DPG | peripheral SNP |
|---|---:|---:|---:|---:|
| 用户提供的原始 DACT | 0.05 | 28 | 7 | 27 |
| 新版默认 DACT | 0.05 | 28 | 7 | 27 |
| MDACT | 0.05 | 502 | 101 | 333 |
| MDACT 独立直接重跑 | 0.01 | 152 | 45 | 130 |

DPG 按 gene_pairs$med_gene 去重。MDACT 的 502 pairs 包含原始 DACT 的全部 28 pairs。
502 pairs 的输入 trans P 和 burden P 均小于 0.05，最大值分别为
0.0054125 和 0.0052318311；未加入任何额外边际 P 值筛选。
本次 SNP 结果数量增加，与此前 GENE 结果数量减少的方向不同。
这些真实数据结果验证了实现和输出行为，不能仅凭数量变化估计 power 或实际假阳性率。

## 兼容性与免重跑验证

- 新版默认 DACT 的完整注释表与用户原始 TSV 逐行逐列一致，数值容差 1e-12。
- 两个原始命中 SNP 加一个未命中 SNP，直接调用旧包与新版，完整结果和注释一致；
  全量 DACT 的对应 P 和显著性矩阵列也与旧包一致。
- MDACT 的三个真实 SNP 串行结果，与全量分批结果的原始分数、校准 P、q 和显著性矩阵一致。
- 从保存的完整 RDS 更新 0.05 → 0.01，完整结果与独立直接重跑一致；
  SNP 注释和 region 也一致。再次放宽 0.01 → 0.05 恢复完整结果和注释。
- 独立核验中 update_fdr() 用时 5.56 秒，不重新估计零假设比例或重算 MDACT。
- gene_pairs 保留原有列，仅增加 DANDELION_qvalue；
  DANDELION_pval 与完整对象的未校准联合分数一致，筛选使用校准 P 得到的 q。

原始完整 SNP RDS 未提供，所以未声称全部旧版/新版矩阵都已逐元素比较。
原始 TSV 的 nearest_dist_bp 列全为空，核对时明确按数值列读取，
避免 TSV 自动推断为 logical；原文件没有更改。
完整对象比较仅排除运行时间戳。

## 诊断与运行方式

两次 MDACT 都有 1,553 个成功 exposure，无计算失败、无 qvalue 重试、
无幅度超过 1e-10 的 CDF 修复，raw CDF 未出现负值。
HDMT 对输入 P 值并列记录了 KS 检验提示（1,553 个 exposure），
保留于 diagnostics$message；未导致计算失败。

全量 DACT 使用 16 个外部验证 worker，MDACT 0.05 使用 8 个，
按每批 20 个 SNP 调用包内 med_gene()，保留每个 SNP 的完整 target-gene 集合；
最后恢复原始候选顺序并调用 calc_pair()。MDACT 0.01 直接调用 dandelion()，
使用 4 个 PSOCK worker 和 chunk_size = 1553。上述完整结果的一致性已核验。

初始 MDACT 0.05 原生并行尝试因数据传输耗时中止，未产生最终结果；
最终表格采用完成的分批运行。验证脚本中的时间戳比较和 TSV 类型读取问题
已经修正，未修改统计实现。

## 安装包与代码状态

本次 SNP 验证没有修改包内统计实现，没有新增 BH、JC、MaxP 或额外筛选。
0.1.3 源码包与当前 28 个 R/C++/文档文件内容一致
（RcppExports.cpp 仅存在换行编码差异），最终安装版本回归测试通过。
此前同一源码包 R CMD check 为 0 errors、0 warnings、2 NOTEs：
Windows 未安装可选 pbmcapply，以及原有内置数据带来的安装体积。
原始输入、用户脚本和系统安装版本均保留；没有推送 GitHub。

## 文件与复现

- [MDACT FDR 0.05 gene_pairs](../.validation/results/snp_level/mdact_gene_pairs.tsv)
- [MDACT 完整结果，可更新阈值](../.validation/results/snp_level/mdact_result.rds)
- [更新至 FDR 0.01 的 gene_pairs](../.validation/results/snp_level/mdact_updated_001_gene_pairs.tsv)
- [配对的 trans/burden P 证据](../.validation/results/snp_level/mdact_pair_evidence.tsv)
- [诊断表](../.validation/results/snp_level/mdact_diagnostics.tsv)
- [汇总表](../.validation/results/snp_level/comparison_summary.tsv)
- [SNP 复现说明](SNP_README.md)
- [DACT 兼容性日志](../.validation/snp-dact-comparison.log)
- [MDACT 完整一致性日志](../.validation/snp-mdact-comparison.log)
- [最终包测试日志](../.validation/snp-package-check.log)
- [Windows 安装包](../.validation/results/DANDELIONdev2_0.1.3.zip)
- [源码包](../DANDELIONdev2_0.1.3.tar.gz)

~~~r
library(DANDELIONdev2)

# 在原 SNP 调用中设置 method = "MDACT", target_fdr = 0.05。
# 保存 dandelion() 的完整返回对象。
fit <- readRDS(".validation/results/snp_level/mdact_result.rds")
fit_001 <- update_fdr(fit, target_fdr = 0.01)
anno_001 <- annotation_snp(fit_001$calc_pair,
  cis_gene_anno = cis_gene_anno, snp_info = snp_info,
  gene_info = gene_position_hg19, gene_id_col = "gene_name")
gene_pairs_001 <- anno_001$gene_pair_annotated
~~~

GENE 主阈值 0.1 与 SNP 主阈值 0.05 均完成真实数据验证。
默认 DACT、手动启用 MDACT、两种模式、约定的输出字段，以及保存完整结果后调整 FDR，
都已在本次开发范围内验证。
