#!/bin/bash
# 自动定位路径
SCRIPT_PATH=$(readlink -f "$0")
PIPELINE_DIR=$(dirname "$SCRIPT_PATH")
BASE_DIR=$(dirname $(dirname $(dirname "$PIPELINE_DIR")))
PROC_DIR="${BASE_DIR}/src/data_processing/triple_replicate"
RESULT_DIR="${BASE_DIR}/data/results/3_triple/thermal_OE"
RAW_DIR="${BASE_DIR}/data/raw/triple_replicate"

# 设置最大时间限制（小时）
MAX_TIME=24

# step1: pp_rawdata.py
python ${PROC_DIR}/01.pp_rawdata.py \
    --rawdata_dir ${RAW_DIR}/thermal_OE \
    --plate_file ${RAW_DIR}/thermal_OE/TFoverpress_plate_gene_mapping.xlsx \
    --result_dir ${RESULT_DIR}/01.ppraw_data \
    --c1_label nonstress \
    --c2_label stress

## step2: data_cleaning.py
python ${PROC_DIR}/02.data_cleaning.py \
    --input_dir ${RESULT_DIR}/01.ppraw_data \
    --output_dir ${RESULT_DIR}/02.cleaned_data \
    --mapping_file ${RAW_DIR}/thermal_OE/TFoverpress_plate_gene_mapping.xlsx \
    --threshold 0

## step3: calculate_fitness.py
## 权重配置用于计算综合适应性评分 (comprehensive fitness score)
## --weight_red          最终OD的权重 (最终生物量)
## --weight_auc          生长曲线下面积 (AUC) 的权重 (累积生长量)
## --weight_mu           最大生长速率 (mu) 的权重 (生长速度)
## --weight_lag          延滞期 (lag phase) 的权重
## --weight_time_to_max  达到最大OD所需时间的权重
python ${PROC_DIR}/03.calculate_fitness.py \
    --input_dir ${RESULT_DIR}/02.cleaned_data \
    --output_dir ${RESULT_DIR}/03.stress_tolerance_analysis \
    --time_max ${MAX_TIME} \
    --weight_red 0.4 \
    --weight_mu 0.2 \
    --weight_lag 0.0 \
    --weight_auc 0.4 \
    --weight_time_to_max 0.0

## step4: plot_gene_od.py
## 绘制基因生长曲线，comprehensive下按RF和AF分类保存
## --threshold_comprehensive_tolerant 1.05  综合耐受评分阈值 (Mutant/Control 的 胁迫/非胁迫 比值，或绝对比值)
## --threshold_comprehensive_sensitive 0.95 综合敏感评分阈值
## --top_n 20                          如果过滤结果为空，则强制绘制综合评分最高的前 20 个基因
## --mapping_file                      指定基因与微孔板的映射表文件
python ${PROC_DIR}/04.plot_gene_od.py \
    --input_dir ${RESULT_DIR}/02.cleaned_data \
    --output_dir ${RESULT_DIR}/04.gene_growth_curves \
    --analysis_dir ${RESULT_DIR}/03.stress_tolerance_analysis \
    --time_max ${MAX_TIME} \
    --threshold_comprehensive_tolerant 1.05 \
    --threshold_comprehensive_sensitive 0.95 \
    --top_n 20 \
    --mapping_file ${RAW_DIR}/thermal_OE/TFoverpress_plate_gene_mapping.xlsx

## step5: calculate_full_features.py
python ${PROC_DIR}/05.calculate_full_features.py \
    --input_dir ${RESULT_DIR}/02.cleaned_data \
    --output_dir ${RESULT_DIR}/05.full_features \
    --time_max ${MAX_TIME}

## step6: plot_raw_correlation_heatmap_exact.py
python ${PROC_DIR}/06.plot_raw_correlation_heatmap_exact.py \
    --input ${RESULT_DIR}/05.full_features/all_features_raw_50plus.csv \
    --output_dir ${RESULT_DIR}/06.plot_feature_selection

## step7: calculate_rf_matrix.py
python ${PROC_DIR}/07.calculate_rf_matrix.py \
    --input_features ${RESULT_DIR}/05.full_features/all_features_raw_50plus.csv \
    --input_selected ${RESULT_DIR}/06.plot_feature_selection/selected_features_list.csv \
    --output_dir ${RESULT_DIR}/07.select_features_RF

## step8: screen_top_strains_per_feature.py
python ${PROC_DIR}/08.screen_top_strains_per_feature.py \
    --input ${RESULT_DIR}/07.select_features_RF/rf_matrix_final.csv \
    --output_dir ${RESULT_DIR}/08.top_strains \
    --top_n 10

## step9: plot_top_strains_curves.py
python ${PROC_DIR}/09.plot_top_strains_curves.py \
    --input_dir ${RESULT_DIR}/02.cleaned_data \
    --top_file ${RESULT_DIR}/08.top_strains/top_strains_per_feature.csv \
    --output_dir ${RESULT_DIR}/09.plot_top_curves_by_feature \
    --top_n 10 \
    --time_max ${MAX_TIME} \
    --mapping_file ${RAW_DIR}/thermal_OE/TFoverpress_plate_gene_mapping.xlsx

## step10: plot_dotplot.py
python ${PROC_DIR}/10.plot_dotplot.py \
    --top5_file ${RESULT_DIR}/08.top_strains/top_strains_per_feature.csv \
    --output_dir ${RESULT_DIR}/10.dotplot