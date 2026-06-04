# GP960 生长筛选分析流水线 (Growth Screen Pipeline)

[English Version](./README.md)

这是一个基于 Python 的分析流水线，专门用于处理由 GP960 系统生成的高通量微生物生长曲线筛选数据。

该流水线能够将原始的板式 Excel 文件转换为标准化的 OD 表格，清理低质量测量数据，计算胁迫相关的适应性指标（Fitness），提取生长特征，并生成可视化摘要，用于筛选耐受性菌株或基因。

## 主要功能

- **多设计支持**：支持单重复（Single-replicate）、双重复（Double-replicate，仅胁迫条件）和三重复（Triplicate）实验设计的原始 `.xlsx` 文件处理。
- **数据清理**：使用可配置的 OD 阈值清理异常或低生长曲线。
- **适应性指标**：计算相对适应性 (RF) 或绝对适应性 (AF)、基于 AUC 的适应性以及综合胁迫耐受性评分。
- **深度特征提取**：提取 50 多个生长特征，包括最大 OD、AUC、生长速率、倍增时间以及 Gompertz 模型参数。
- **可视化**：生成生长曲线图、相关性热图、特征散点图、Top 菌株图和比较点图。

## 工作原理

### 1. 数据标准化

流水线将 GP960 原始 Excel 文件（时间点为列，孔位为行）解析为“Tidy”格式：

- **时间**：作为索引（行）。
- **孔位/基因**：作为列。
- 来自多个板的数据将被合并为每个实验条件（如胁迫 vs 非胁迫）的单个 CSV 文件。

### 2. 数据清理与筛选

为了确保分析的鲁棒性，流水线会自动过滤低质量的生长曲线：

- **基于阈值**：在非胁迫条件下未达到最小 OD（例如 OD > 1.0）的菌株将被标记。
- **异常检测**：具有过度噪声或非生物性跳跃的曲线将从高级适应性排名中剔除。

### 3. 适应性计算 (RF & AF)

根据具体的实验设计，流水线计算相对适应性或绝对适应性：

- **相对适应性 (Relative Fitness, RF)**：用于包含胁迫和非胁迫对照的单重复和三重复设计。它将突变体的胁迫生长与其自身的非胁迫生长进行归一化，并与对照组（如空载对照 VC）进行比较：

$$
RF = \frac{OD_{mutant, stress} / OD_{mutant, nonstress}}{OD_{control, stress} / OD_{control, nonstress}}
$$

- **绝对适应性 (Absolute Fitness, AF)**：用于仅在单胁迫条件下进行（无非胁迫对照）的双重复设计。它直接将突变体的胁迫生长与对照组进行比较：

$$
AF = \frac{OD_{mutant, stress}}{OD_{control, stress}}
$$

除了终点 OD，流水线还会计算：

- **AUC 适应性**：基于曲线下面积（计算 RF 或 AF）。
- **速率适应性**：基于最大比生长速率 ($\mu$)（计算 RF 或 AF）。
- **综合适应性 (Comprehensive Fitness)**：加权评分（通常为 40% OD + 40% AUC + 20% Rate）。
- **耐受性评分 (Tolerance Score)**：综合评分经**迟滞期惩罚 (Lag Phase Penalty)** ($1/LagRatio$) 修正后的得分。

### 4. 生长特征提取

利用 `scipy.optimize` 和 `numpy`，流水线可以提取 50 多个特征：

- **Logistic/Gompertz 拟合**：提取环境容纳量 ($K$)、生长速率 ($r$) 和拐点。
- **Mu 计算**：通过滑动窗口对数线性回归计算最大比生长速率。
- **阶段检测**：自动识别迟滞期、对数期和稳定期。

## 仓库结构

```text
GP960-growth-screen-pipeline/
|-- src/
|   |-- data_processing/
|   |   |-- single_replicate/    # 标准单重复工作流
|   |   |-- double_replicate/    # 双重复工作流（仅胁迫条件）
|   |   `-- triple_replicate/    # 标准三重复工作流
|   `-- pipline/                 # 用于各种实验的 Bash 批处理脚本
|-- config/                      # 实验设计映射和配置
`-- data/                        # 本地数据（Git 已忽略）
    |-- raw/                     # 原始 GP960 Excel 文件
    `-- results/                 # 生成的分析结果
```

## 安装

```bash
git clone https://github.com/gaodandan-ai/GP960-growth-screen-pipeline.git
cd GP960-growth-screen-pipeline
conda env create -f environmental.yml
conda activate gp960_analysis
```

## 快速开始 (一键流水线运行)

流水线针对不同的实验设计提供了预置的 Bash 批处理脚本（位于 `src/pipline/` 目录下）。运行这些脚本即可一键自动执行数据预处理、清理、适应性计算、生长动力学特征提取、多特征筛选及所有图表的生成。

### 1. 运行单重复工作流 (Single-Replicate)

```bash
# 赋予执行权限并运行
chmod +x src/pipline/single/single_thermal_all.bash
./src/pipline/single/single_thermal_all.bash
```

### 2. 运行双重复工作流 (Double-Replicate, 应力单条件)

常用于仅在应力环境下进行双重复筛选，计算绝对适应性 (AF)：

```bash
bash src/pipline/double/double_Glu_OE_48H.bash
```

### 3. 运行三重复工作流 (Triple-Replicate)

常用于有对照组与应力组的三重复筛选，计算相对适应性 (RF)：

```bash
bash src/pipline/triple/triple_AS_KO_24H.bash
```

---

## 输入数据准备规范

在运行任何一键 Bash 流水线前，请确保将您的原始数据按照如下规范放置在 `data/raw/` 目录下：

1. **原始 OD 数据 (Raw OD Data)**:
   - GP960 系统中导出的 Excel 电子表格文件（`.xlsx` 或 `.csv`），将其放入对应的子目录中（例如 `data/raw/triple_replicate/AS-KO-24H/`）。
   - 文件内部格式必须是：**时间点为列（如分钟为单位），孔位/样品名为行**。
2. **板图与基因映射文件 (Plate-to-Gene Mapping)**:
   - 一个包含样品物理孔位与基因 locus tag 及基因名称的 Excel 映射文件。
   - 文件必须包含样品 ID 或 locus tag 列（自动识别列名：`id`, `gene`, `old_locus_tag`）以及基因名称列（自动识别列名：`gene_name`, `name`）。

---

## 如何配置与修改 Bash 流水线参数

每个 Bash 脚本（如 `src/pipline/triple/triple_AS_KO_24H.bash`）都在文件头部定义了全部的核心配置变量和筛选阈值。在运行脚本前，您可以直接打开对应的 `.bash` 文件，根据具体实验自定义修改以下变量：

### 1. 基础路径与文件定义

- `RAW_DIR`: 您的原始 OD 数据文件夹路径（例如 `${BASE_DIR}/data/raw/triple_replicate/AS-KO-24H`）。
- `MAPPING_FILE`: 您的基因映射文件路径（例如 `${BASE_DIR}/data/raw/triple_replicate/AS-KO-24H/TFoverpress_plate_gene_mapping.xlsx`）。
- `RESULT_DIR`: 本次分析的输出结果目录（例如 `${BASE_DIR}/data/results/triple_replicate/AS_KO_24H`）。

### 2. 生长曲线分析参数

- `MAX_TIME`: 生长分析的最大时间窗口限制（单位：**小时**，例如 `24` 或 `48`）。流水线会自动截断多余的时间点，避免后期蒸发或过饱和对计算造成干扰。

### 3. 筛选耐受基因的阈值（在脚本中的 step4 中配置）

在调用 `04.plot_gene_od.py` 的那一步中，您可以通过修改以下阈值来微调判定哪些基因属于耐受基因并为其生成对比曲线：

- `--threshold_rf_od`: 相对终点 OD 适应性阈值（默认 `1.05`，即相比对照组生长提升 5% 以上）。
- `--threshold_rf_auc`: 相对 AUC 适应性阈值（默认 `1.05`）。
- `--threshold_rf_mu`: 相对生长速率适应性阈值（默认 `1.05`）。
- `--threshold_comprehensive_rf`: 相对综合评分阈值（默认 `1.05`）。
- *注：若您想绘制所有基因，可将相应阈值设为低值或删除对应参数。*

---

## 典型输出目录结构

流水线一键运行完成后，会在您配置的 `RESULT_DIR` 下自动生成标准化的 10 步输出结构：

```text
data/results/<design>/<condition>/
|-- 01.ppraw_data/                   # 1. 预处理：标准化合并后的长格式 (Tidy) 原始 OD 表
|-- 02.cleaned_data/                 # 2. 数据清理：经过异常过滤、空值填充及重复平均后的数据
|-- 03.stress_tolerance_analysis/    # 3. 适应性分析：RF/AF 计算结果，包含综合排名表及指标分布直方图
|-- 04.gene_growth_curves/           # 4. 生长曲线可视化：
|   |-- all_genes_growth_curves_combined.pdf               # 所有基因单页合并汇总图（直接保存在根目录）
|   |-- all_stress_tolerant_genes_growth_curves_combined.pdf # 耐受基因单页合并汇总图（直接保存在根目录）
|   |-- all_genes/                                         # 所有基因多页对比曲线 PDF 目录
|   `-- comprehensive_rf/                                  # 仅耐受基因多页对比曲线 PDF 目录
|-- 05.full_features/                # 5. 特征提取：拟合提取的 50+ 个基本与生长模型深度特征矩阵 (all_features_raw_50plus.csv)
|-- 06.plot_feature_selection/       # 6. 特征共线性 Pearson 相关热图及筛选出的独立代表性特征列表
|-- 07.select_features_RF/           # 7. 特征矩阵：基于 Step 6 特征的相对/绝对适应度整合矩阵
|-- 08.top_strains/                  # 8. 优选：各个特征维度下前 N (默认 10) 优势菌株的筛选结果与全菌株排名表
|-- 09.plot_top_curves_by_feature/   # 9. 绘图：各特征 Top 菌株的排名柱状图及 Top 对比生长曲线 PDF (内置异常 NaN 过滤保护)
`-- 10.dotplot/                      # 10. 综合可视化：反映所有优选候选菌株在多项关键特征上的表现气泡图
```

## 注意事项

- **时效单位**：输入数据表的时间单位为分钟，但流水线配置文件（如 Bash 中的 `MAX_TIME`）及输出的图表时间轴均已标准化为**小时**（由程序自动除以 60.0）。
- **合并汇总 PDF 预览**：为了方便快速预览合并图像，所有的 `*_combined.pdf` 汇总文件已修改为直接保存在 `04.gene_growth_curves/` 主目录下，以便于查阅，而不必进入多级子文件夹。
- **NaN 容错保护**：对于在某些非生物特征拟合失败（如 BIC、decline_fraction 出现 NaN）的菌株，Step 9 会在绘制排名 PDF 时自动剔除 NaN 行，确保生成的 PDF 页面具有标准宽高，防止由于坐标越界导致 PDF 严重横向拉伸。
