# DANDELIONdev2：整合 GBAT 与 DANDELION

## 目标与交付

建立独立 R 包 `DANDELIONdev2`，实现：

**基因型＋表达数据 → GBAT trans P 值 → burden 联合中介分析 → 基因对注释与基因链。**

- 本地新目录：`F:\Tql\Project\Core_Gene_Investigation\DANDELIONdev2`。
- GitHub 新建私有仓库：`hmutanqilong/DANDELIONdev2`。
- 原 `DANDELIONdev` 和 `gbatR` fork 保持原样。
- 第一版完成示例贯通和旧结果回归，不新增真实队列分析。

## 独立建包与代码来源

- 以本地 DANDELIONdev 0.1.4 当前源码为基础，纳入现有未提交测试，记录来源 commit 和本地差异。
- 纳入 [gbatR](https://github.com/hmutanqilong/gbatR) 固定版本 `a7411d8a5fc1cb2a611446e33eaa37fee6f698f6` 的计算模块，保留 GPL-3、原作者和来源说明。
- 更新包名、Rcpp 注册、动态库、数据引用及 PSOCK 工作进程命名空间，确保新旧包可以同时安装。
- 不复制原 `.git`、编译产物、安装库和分析缓存；GitHub 仅提交源码、文档、测试及可公开示例，真实研究数据留在本地。

## 接口与统计衔接

保留现有 `med_gene()`、`dandelion()`、注释、基因链和 FDR 更新接口，新增 GBAT 运行与格式转换两个入口：

| 接口 | 职责 |
|---|---|
| `run_gbat()` | 运行表达预处理、SVA、cvBLUP 和 trans 检验；返回分染色体完整 P 值矩阵、遗传力、Pearson R、诊断和参数 |
| `as_dandelion_input()` | 接收新结果对象，或已有 GBAT 输出目录／矩阵列表及配套质控表，生成 DANDELION 输入和匹配审计 |

具体规则：

- 矩阵始终为“靶基因 × 调控基因”，按基因 ID 对齐；不自动转换 symbol/Ensembl ID。
- 调控基因要求成功估计、有限且位于 `[0,1]` 的遗传力，以及 `Pearson R > 0.1`；已有结果缺少必要质控信息时明确报错。
- 中介分析使用通过质控候选的完整 trans P 值，不按 trans 显著性或 burden 显著性预筛检验集合。未检验和失败项保留为 `NA`。
- GBAT 独立 FDR／显著基因对功能保留为单独分析步骤，不决定中介分析输入。
- 保留 DANDELION 默认 `method = "DACT"`、`target_fdr = 0.1`、`dist = 5e6`，继续支持 MDACT。
- GBAT 预测窗口单独使用 `cis_window = 1e5`。统一基因区间字段；预测用 TSS 必须明确提供，或根据链方向从区间推导，不能直接把所有基因的 `start` 当作 TSS。
- 用户依次调用 `run_gbat()` → `as_dandelion_input()` → `dandelion(periph_mode = "GENE")`，分别完成 GBAT 分析、格式转换与中介分析；转换函数不运行中介分析。注释和基因链继续使用现有显式接口，文档提供完整串联示例。

## GBAT 必要修复

- 检查表达、协变量和 PLINK 样本 ID；读取实际 PED 输出后按 ID 重排，拒绝重复或缺失标识。
- 检查 PLINK 退出状态，使用独立临时文件，避免失败后误读上次输出；不再自动复用目录中的旧 `sva.txt`。
- 移除 REML 失败后赋值 `h2 = 0.05` 的处理，避免重复拟合，并记录收敛状态。
- 修复静默吞掉异常、空矩阵维度错误、单列降维和标准化函数硬编码基因列名的问题。
- 输入或工具配置错误立即停止；单基因拟合失败记录原因、发出警告并排除，不能伪造成功结果或静默省略 SVA 校正。
- 保留上游正常计算路径的统计方法，包括 `phenix` 标准化；GBAT 专用依赖按阶段检查，单独使用原 DANDELION 功能无需加载这些依赖。

## 验收与发布

- **兼容性：**原 SNP／GENE、DACT／MDACT 测试通过；相同输入下新旧包的统计矩阵和结果表一致，数值容差 `1e-12`，仅忽略时间戳等非统计字段。
- **接口正确性：**覆盖样本乱序、负链 TSS、矩阵方向、染色体合并、缺失质控、非法 P 值及空结果。
- **失败处理：**验证 PLINK 失败不会使用旧文件，REML／SVA 失败留下可追踪诊断。
- **完整流程：**使用上游 GBAT 示例实际运行 PLINK、SVA、BLUP 和 trans 检验，接入明确标注的模拟 burden；不要求小示例产生显著发现。另用足量模拟数据覆盖 DACT/MDACT。
- **安装与并行：**验证新旧包共存、Rcpp 加载和 Windows PSOCK；完成 `R CMD check`，新增 Linux 基础测试 CI。
- 验证完成后提交至新私有仓库，提供安装说明、完整示例及验证报告。

当前为规划阶段，尚未创建目录或仓库，也未修改源码。已找到 R 4.4.1 和主要 GBAT 依赖目录；当前只读环境无法创建 R 临时目录，实际运行验证将在实施阶段进行。
