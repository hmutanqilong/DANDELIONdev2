# DANDELIONdev2 0.1.4 region 验证

本次仅改变 region 的合并规则。使用当前上游 DANDELION 的区间间隔规则：同一染色体内按起点排序，下一个基因起点不超过当前区域最右端 + loci_window 时合并，并更新区域最右端。默认 500 kb，包含边界，支持传递合并；区域总跨度可以超过 500 kb。

保留 dev 的字段、行顺序、基因映射及名称格式：名称去重、排序后以 `|` 连接，例如 `A|B|C`。SNP 模式使用已注释 peripheral 基因的坐标。未修改 DACT/MDACT、per-exposure FDR、update_fdr 或 P/q 值计算。

## 真实数据

重新注释已保存的 0.1.3 结果，不重跑统计分析。移除 region 字段后，对完整新旧对象执行 `identical()`，六组均通过；新分组与固定的上游源码在相同参考基因表下逐行一致（上游标签转为 dev 格式后比较）。

| 模式 | 方法 / FDR | pairs | DPG | 原 region 数 | 新 region 数 | region 标签变化的 pair 数 |
|---|---|---:|---:|---:|---:|---:|
| GENE | DACT / 0.1 | 9690 | 9021 | 99 | 94 | 109 |
| GENE | MDACT / 0.1 | 853 | 138 | 115 | 111 | 49 |
| GENE | MDACT / 0.05 | 257 | 55 | 85 | 85 | 0 |
| SNP | DACT / 0.05 | 28 | 7 | 12 | 12 | 0 |
| SNP | MDACT / 0.05 | 502 | 101 | 179 | 176 | 14 |
| SNP | MDACT / 0.01 | 152 | 45 | 82 | 82 | 0 |

pairs、DPG 数量及所有非 region 字段均未变化。原结果未覆盖；新 TSV/RDS 位于 `.validation/results/region_v014/{gene_level,snp_level}/`，汇总为同目录下 `summary.tsv`。

## 验证与复现

- 完整本地测试：168 项断言通过，0 失败、0 错误、0 跳过；覆盖长基因、嵌套基因、链式合并、恰好 500 kb 与多 1 bp 的边界、不同染色体、参考表乱序和输出格式。新增测试在旧版本先观察到预期失败。
- R CMD check：0 errors、0 warnings、2 notes。Notes 为 Windows 环境缺少可选 pbmcapply，以及包内数据导致安装大小 5.3 MB。
- 独立代码审查无发现。
- 源码包：`DANDELIONdev2_0.1.4.tar.gz`；Windows 安装包：`.validation/results/DANDELIONdev2_0.1.4.zip`。仅安装于隔离验证库，系统 R 包未替换。

在仓库根目录运行：

```powershell
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/reannotate_regions.R
```

此本地验证脚本依赖已准备的真实数据结果、`.validation/region-library` 中的 0.1.4，以及 `../DANDELION_debug/audit_20261026/upstream_comparison/upstream_current.R`。上游固定提交为 `f471153bfa3c0069cd68a67565000889c7cdf5d1`，比较函数为 `combine_gene_loci`。

日常使用安装后的 0.1.4，直接用原始统计结果重新注释即可：

```r
library(DANDELIONdev2)
med_assoc_anno <- annotation_gene(med_assoc$calc_pair, gene_info = gencode,
                                gene_id_col = "gene_id", symbol_col = "gene_name")
gene_pairs <- med_assoc_anno$gene_pair_annotated
```

SNP 模式同样重新调用 `annotation_snp()`，保留原分析的注释输入和参数。历史 GENE/SNP 验证报告记录的是 0.1.3 的统计与默认兼容性验证；本报告单独记录 0.1.4 的 region 规则变化。
