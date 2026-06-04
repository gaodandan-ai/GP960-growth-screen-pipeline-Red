#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
04b.plot_top_genes.py
单独绘制 Top 10 胁迫耐受性过表达基因的生长曲线（合并图及单基因图）
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# 设置中文字体和图表样式
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'SimHei', 'Arial Unicode MS']
plt.rcParams['axes.unicode_minus'] = False
sns.set_style("whitegrid")

def normalize_column_names(df, condition):
    """标准化控制组的列名，处理基因列表"""
    if condition in ['con_stress', 'con_nonstress']:
        new_df_data = {}
        for col in df.columns:
            if ';' in col:
                if '-' in col:
                    gene_part = col.split('-', 1)[1]
                else:
                    gene_part = col
                genes = gene_part.split(';')
                for gene in genes:
                    if gene.strip():
                        new_df_data[gene.strip()] = df[col].values
            elif '-' in col:
                gene_part = col.split('-', 1)[1]
                if gene_part.strip():
                     new_df_data[gene_part.strip()] = df[col].values
            else:
                new_df_data[col] = df[col].values
        return pd.DataFrame(new_df_data, index=df.index)
    return df

def load_time_series_data(data_dir):
    """加载时间序列数据"""
    data_files = {
        'mut_stress': 'mutant_stress_OD_cleaned.csv',
        'mut_nonstress': 'mutant_nonstress_OD_cleaned.csv', 
        'con_stress': 'Ctrol_stress_OD_cleaned.csv',
        'con_nonstress': 'Ctrol_nonstress_OD_cleaned.csv'
    }
    data_dict = {}
    for condition, filename in data_files.items():
        file_path = Path(data_dir) / filename
        if file_path.exists():
            df = pd.read_csv(file_path, index_col=0)
            df = normalize_column_names(df, condition)
            df.index = df.index / 60.0  # 分钟转换为小时
            data_dict[condition] = df
    return data_dict

def get_top_genes(analysis_dir, top_n=10):
    """从 stress_tolerant_genes.csv 中获取综合 fitness 排名前 N 的基因"""
    file_path = Path(analysis_dir) / 'stress_tolerant_genes.csv'
    if file_path.exists():
        df = pd.read_csv(file_path)
        # 已经在 step3 中按 comprehensive_rf 排降序
        top_df = df.head(top_n)
        print(f"成功获取 Top {top_n} 胁迫耐受基因: {top_df['gene'].tolist()}")
        return top_df
    else:
        print(f"错误: 无法找到分析结果文件 {file_path}")
        return pd.DataFrame()

def plot_single_gene_curve(data_dict, gene, display_name, output_path, time_max=30):
    """为单个基因绘制并保存单独的生长曲线"""
    condition_labels = {
        'mut_stress': 'Mutant + Stress',
        'mut_nonstress': 'Mutant + Non-stress', 
        'con_stress': 'Control + Stress',
        'con_nonstress': 'Control + Non-stress'
    }
    condition_colors = {
        'mut_stress': '#d62728',
        'mut_nonstress': '#2ca02c',
        'con_stress': '#ff7f0e',
        'con_nonstress': '#1f77b4'
    }
    
    fig, ax = plt.subplots(figsize=(8, 6), dpi=150)
    curves_plotted = 0
    for condition, label in condition_labels.items():
        if condition in data_dict and gene in data_dict[condition].columns:
            time_points = data_dict[condition].index.values
            od_values = data_dict[condition][gene].values
            ax.plot(time_points, od_values,
                    color=condition_colors[condition],
                    label=label,
                    linewidth=2.5,
                    alpha=0.9)
            curves_plotted += 1
            
    ax.set_title(f'Growth Curve: {display_name}', fontsize=14, fontweight='bold', pad=15)
    ax.set_xlabel('Time (h)', fontsize=12)
    ax.set_ylabel('OD600', fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, time_max)
    ax.set_ylim(0, None)
    ax.legend(fontsize=10, loc='best')
    
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close(fig)

def plot_top_grid(data_dict, top_genes, gene_map, output_dir, time_max=30, top_n=10):
    """绘制 Top 基因的合并网格图"""
    condition_labels = {
        'mut_stress': 'Mutant + Stress',
        'mut_nonstress': 'Mutant + Non-stress', 
        'con_stress': 'Control + Stress',
        'con_nonstress': 'Control + Non-stress'
    }
    condition_colors = {
        'mut_stress': '#d62728',
        'mut_nonstress': '#2ca02c',
        'con_stress': '#ff7f0e',
        'con_nonstress': '#1f77b4'
    }
    
    n_cols = 5
    n_rows = (len(top_genes) + n_cols - 1) // n_cols
    fig_height = max(5, 4.2 * n_rows)
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(22, fig_height), constrained_layout=True)
    fig.suptitle(f'Top {top_n} Stress-Tolerant Genes Growth Curves', fontsize=18, fontweight='bold')
    
    if n_rows == 1 and n_cols == 1:
        axes = [axes]
    elif n_rows == 1:
        axes = axes
    else:
        axes = axes.flatten()
    
    for i, gene in enumerate(top_genes):
        ax = axes[i]
        for condition, label in condition_labels.items():
            if condition in data_dict and gene in data_dict[condition].columns:
                time_points = data_dict[condition].index.values
                od_values = data_dict[condition][gene].values
                ax.plot(time_points, od_values,
                        color=condition_colors[condition],
                        linewidth=2.2,
                        alpha=0.85)
                
        display_name = gene
        if gene in gene_map and pd.notna(gene_map[gene]):
            display_name = f"{gene} ({gene_map[gene]})"
            
        ax.set_title(f'{display_name}', fontsize=13, fontweight='bold')
        ax.set_xlabel('Time (h)', fontsize=10)
        ax.set_ylabel('OD600', fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, time_max)
        ax.set_ylim(0, None)
        
    for i in range(len(top_genes), len(axes)):
        axes[i].set_visible(False)
        
    fig.legend(labels=['Mutant + Stress', 'Mutant + Non-stress', 'Control + Stress', 'Control + Non-stress'],
               loc='lower center', bbox_to_anchor=(0.5, -0.03), ncol=4, fontsize=13)
    
    # 保存为 PDF
    pdf_path = Path(output_dir) / f'top{top_n}_stress_tolerant_genes_curves.pdf'
    fig.savefig(pdf_path, dpi=150, bbox_inches='tight')
    
    # 保存为 JPG
    pdf_path = Path(output_dir) / f'top{top_n}_stress_tolerant_genes_curves.pdf'
    fig.savefig(pdf_path, bbox_inches='tight')
    plt.close(fig)
    print(f"Top {top_n} 合并网格图已保存到 PDF & JPG!")

def main():
    import argparse
    parser = argparse.ArgumentParser(description='绘制耐受性显著提升的Top基因生长曲线')
    parser.add_argument('--input_dir', type=str, required=True, help='数据输入目录(02.cleaned_data)')
    parser.add_argument('--output_dir', type=str, required=True, help='图表保存目录')
    parser.add_argument('--analysis_dir', type=str, required=True, help='分析结果目录(03.stress_tolerance_analysis)')
    parser.add_argument('--mapping_file', type=str, required=True, help='基因映射 Excel 路径')
    parser.add_argument('--top_n', type=int, default=10, help='绘制的Top基因数量')
    parser.add_argument('--time_max', type=float, default=30.0, help='最大显示时间')
    args = parser.parse_args()
    
    # 加载映射
    gene_map = {}
    try:
        df_map = pd.read_excel(args.mapping_file)
        tag_col = None
        name_col = None
        for col in df_map.columns:
            if col.lower() in ['old_locus_tag', 'gene', 'id']: tag_col = col
            if col.lower() in ['gene_name', 'name']: name_col = col
        if tag_col and name_col:
            gene_map = pd.Series(df_map[name_col].values, index=df_map[tag_col]).to_dict()
    except Exception as e:
        print(f"加载基因映射文件失败: {e}")
        
    # 获取 top 基因
    top_df = get_top_genes(args.analysis_dir, top_n=args.top_n)
    if top_df.empty:
        return
        
    top_genes = top_df['gene'].tolist()
    
    # 加载数据
    data_dict = load_time_series_data(args.input_dir)
    
    # 创建输出目录
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # 1. 绘制合并网格图
    plot_top_grid(data_dict, top_genes, gene_map, output_dir, args.time_max, top_n=args.top_n)
    
    # 2. 绘制并保存单基因图
    indiv_dir = output_dir / 'top_genes_individual'
    indiv_dir.mkdir(parents=True, exist_ok=True)
    
    print("\n绘制单基因单独曲线...")
    for gene in top_genes:
        display_name = gene
        if gene in gene_map and pd.notna(gene_map[gene]):
            display_name = f"{gene} ({gene_map[gene]})"
        
        single_path = indiv_dir / f"{gene}_growth_curve.pdf"
        plot_single_gene_curve(data_dict, gene, display_name, single_path, args.time_max)
        print(f"  已保存 {gene} 曲线至: {single_path}")
        
    print("\nTop 基因图表绘制完成！")

if __name__ == '__main__':
    main()
