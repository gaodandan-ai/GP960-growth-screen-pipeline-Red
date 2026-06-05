#!/usr/bin/env python3
"""
04.plot_gene_od.py
绘制all基因在四种条件下的时间-OD分布图

"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from matplotlib.backends.backend_pdf import PdfPages
import warnings
warnings.filterwarnings('ignore')

# 设置中文字体和图表样式
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'SimHei', 'Arial Unicode MS']
plt.rcParams['axes.unicode_minus'] = False
sns.set_style("whitegrid")

def normalize_column_names(df, condition):
    """
    标准化列名，处理不同条件文件间的命名不一致问题
    
    Parameters:
    df (DataFrame): 原始数据框
    condition (str): 条件名称
    
    Returns:
    DataFrame: 标准化列名后的数据框
    """
    if condition in ['con_stress', 'con_nonstress']:
        # Control条件文件的列名格式: ctrol1-Cgl0419;Cgl1715;... 或 ctrol-VC
        new_df_data = {}
        vc_data = None
        
        for col in df.columns:
            if 'VC' in col:
                vc_data = df[col].values
                new_df_data[col] = vc_data
            
            if '-' in col:
                # 提取基因ID部分
                gene_part = col.split('-', 1)[1]
                if ';' in gene_part:
                    genes = gene_part.split(';')
                    for gene in genes:
                        if gene.strip():
                            new_df_data[gene.strip()] = df[col].values
                else:
                    # 单个基因或 VC
                    new_df_data[gene_part.strip()] = df[col].values
        
        # 如果有 VC 数据，但某些基因没有对应列，可以在这里处理
        # 但通常绘图时会检查，所以这里保证 VC 列存在即可
        
        # 创建新的DataFrame
        new_df = pd.DataFrame(new_df_data, index=df.index)
        print(f"  标准化 {condition} 列名: 从 {len(df.columns)} 列扩展到 {len(new_df.columns)} 列")
        return new_df
    
    return df

def load_time_series_data(data_dir):
    """
    加载四种条件下的时间序列OD数据
    
    Parameters:
    data_dir (str): 数据目录路径
    
    Returns:
    dict: 包含四种条件数据的字典
    """
    data_files = {
        'mut_stress': '01.mutant_stress_OD_cleaned.csv',
        'mut_nonstress': '02.mutant_nonstress_OD_cleaned.csv', 
        'con_stress': '03.Ctrol_stress_OD_cleaned.csv',
        'con_nonstress': '04.Ctrol_nonstress_OD_cleaned.csv'
    }
    
    data_dict = {}
    
    for condition, filename in data_files.items():
        file_path = Path(data_dir) / filename
        if file_path.exists():
            # 所有文件现在都有时间列作为第一列
            df = pd.read_csv(file_path, index_col=0)
            # 标准化列名
            df = normalize_column_names(df, condition)
            # 时间已经是小时，不需要转换
            df.index = df.index
            
            data_dict[condition] = df
            print(f"已加载 {condition} 数据: {df.shape}, 时间范围: {df.index.min():.1f}-{df.index.max():.1f}小时")
        else:
            print(f"警告: 文件 {filename} 不存在")
    
    return data_dict

def get_all_genes(result_dir, kind='stress', threshold_rf_red=None, threshold_comprehensive_rf=None,
                  threshold_red=None, threshold_comprehensive_af=None,
                  threshold_rf_nonstress=0.95, threshold_comprehensive_rf_nonstress=0.95,
                  threshold_af_nonstress=0.95, threshold_comprehensive_af_nonstress=0.95,
                  mode='rf', top_n=None):
    """
    从指定CSV文件中获取并过滤基因列表
    """
    analysis_dir = Path(result_dir)
    file_path = analysis_dir / 'all_genes_analysis.csv'
    
    if file_path.exists():
        df = pd.read_csv(file_path)
        if kind == 'stress':
            if mode == 'af':
                sort_col = 'comprehensive_af'
                if sort_col not in df.columns:
                    print(f"警告: 列 '{sort_col}' 不存在于 {file_path} 中，无法获取 '{mode}' 模式下的基因。")
                    return []
                t_comp = threshold_comprehensive_af if threshold_comprehensive_af is not None else 1.05
                filtered_df = df[
                    df['comprehensive_af'] >= t_comp
                ]
            else:
                sort_col = 'comprehensive_rf'
                if sort_col not in df.columns:
                    print(f"警告: 列 '{sort_col}' 不存在于 {file_path} 中，无法获取 '{mode}' 模式下的基因。")
                    return []
                t_comp_rf = threshold_comprehensive_rf if threshold_comprehensive_rf is not None else 1.05
                filtered_df = df[
                    df['comprehensive_rf'] >= t_comp_rf
                ]
                
            filtered_df = filtered_df.sort_values(sort_col, ascending=False)
            all_genes = filtered_df['gene'].tolist()
            if not all_genes and top_n is not None:
                fallback_df = df.sort_values(sort_col, ascending=False).head(top_n)
                all_genes = fallback_df['gene'].tolist()
                print(f"过滤后的耐受(tolerant {mode.upper()})基因数量为0，强制获取综合评分最高的前 {len(all_genes)} 个基因")
            else:
                print(f"获取到过滤后的耐受(tolerant {mode.upper()})基因数量: {len(all_genes)}")
            return all_genes
        else:
            if mode == 'af':
                sort_col = 'comprehensive_af'
                if sort_col not in df.columns:
                    print(f"警告: 列 '{sort_col}' 不存在于 {file_path} 中，无法获取 '{mode}' 模式下的基因。")
                    return []
                t_comp = threshold_comprehensive_af_nonstress if threshold_comprehensive_af_nonstress is not None else 0.95
                filtered_df = df[
                    df['comprehensive_af'] < t_comp
                ]
            else:
                sort_col = 'comprehensive_rf'
                if sort_col not in df.columns:
                    print(f"警告: 列 '{sort_col}' 不存在于 {file_path} 中，无法获取 '{mode}' 模式下的基因。")
                    return []
                t_comp_rf = threshold_comprehensive_rf_nonstress if threshold_comprehensive_rf_nonstress is not None else 0.95
                filtered_df = df[
                    df['comprehensive_rf'] < t_comp_rf
                ]
            
            filtered_df = filtered_df.sort_values(sort_col, ascending=True)
            all_genes = filtered_df['gene'].tolist()
            if not all_genes and top_n is not None:
                fallback_df = df.sort_values(sort_col, ascending=True).head(top_n)
                all_genes = fallback_df['gene'].tolist()
                print(f"过滤后的敏感(sensitive {mode.upper()})基因数量为0，强制获取综合评分最低的前 {len(all_genes)} 个基因")
            else:
                print(f"获取到过滤后的敏感(sensitive {mode.upper()})基因数量: {len(all_genes)}")
            return all_genes
    else:
        print(f"警告: 文件 {file_path} 不存在")
        # Fallback to check stress_tolerant_genes.csv or nonstress_tolerant_genes.csv
        fallback_path = analysis_dir / ('stress_tolerant_genes.csv' if kind == 'stress' else 'nonstress_tolerant_genes.csv')
        if fallback_path.exists():
            df = pd.read_csv(fallback_path)
            all_genes = df['gene'].tolist()
            return all_genes
        return []


def plot_top_grid(data_dict, top_genes, gene_map, output_dir, time_max=30, top_n=10, title=None, filename_prefix='top'):
    """绘制 Top 基因的合并网格图（分页输出，避免超大图像崩溃）"""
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
    
    n_genes = len(top_genes)
    if n_genes == 0:
        return
        
    chunk_size = 20  # 每页最多20个子图 (4行5列)
    n_cols_max = 5
    
    pdf_path = Path(output_dir) / f'{filename_prefix}{top_n}_genes_curves.pdf'
    
    # 统一纵轴最大值计算
    global_max_od = 0.0
    for condition in condition_labels.keys():
        if condition in data_dict:
            cols = [g for g in top_genes if g in data_dict[condition].columns]
            if cols:
                df_filtered = data_dict[condition]
                df_time_filtered = df_filtered[df_filtered.index <= time_max]
                if not df_time_filtered.empty:
                    max_val = df_time_filtered[cols].max().max()
                    if pd.notna(max_val) and max_val > global_max_od:
                        global_max_od = max_val
    y_max = max(0.1, global_max_od * 1.05) if global_max_od > 0 else 1.0

    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(pdf_path) as pdf:
        for start in range(0, n_genes, chunk_size):
            subset = top_genes[start:start + chunk_size]
            n_cols = min(n_cols_max, len(subset))
            n_rows = (len(subset) + n_cols - 1) // n_cols
            fig_height = max(5, 4.2 * n_rows)
            fig_width = max(20, 3.5 * n_cols)
            
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(fig_width, fig_height), constrained_layout=True)
            page_title = title if title else f'Top {top_n} Genes Growth Curves'
            if n_genes > chunk_size:
                page_num = (start // chunk_size) + 1
                total_pages = (n_genes + chunk_size - 1) // chunk_size
                page_title += f' (Page {page_num}/{total_pages})'
            fig.suptitle(page_title, fontsize=18, fontweight='bold')
            
            if n_rows == 1 and n_cols == 1:
                axes = [axes]
            elif n_rows == 1:
                axes = axes
            else:
                axes = axes.flatten()
                
            for i, gene in enumerate(subset):
                ax = axes[i]
                for condition, label in condition_labels.items():
                    if condition in data_dict:
                        col_name = None
                        if not condition.startswith('con_'):
                            if gene in data_dict[condition].columns:
                                col_name = gene
                        else:
                            for col in data_dict[condition].columns:
                                if 'VC' in col:
                                    col_name = col
                                    break
                        if col_name:
                            time_points = data_dict[condition].index.values
                            od_values = data_dict[condition][col_name].values
                            ax.plot(time_points, od_values,
                                    color=condition_colors[condition],
                                    label=label,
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
                ax.set_ylim(0, y_max)
                
            for i in range(len(subset), len(axes)):
                axes[i].set_visible(False)
                
            handles_dict = {}
            for ax in axes[:len(subset)]:
                h, l = ax.get_legend_handles_labels()
                for handle, label in zip(h, l):
                    if label not in handles_dict:
                        handles_dict[label] = handle
            if handles_dict:
                fig.legend(list(handles_dict.values()), list(handles_dict.keys()),
                           loc='lower center', bbox_to_anchor=(0.5, -0.03), ncol=4, fontsize=13)
                           
            pdf.savefig(fig, dpi=150, bbox_inches='tight')
            
            if start == 0:
                pdf_path = Path(output_dir) / f'{filename_prefix}{top_n}_genes_curves.pdf'
                fig.savefig(pdf_path, bbox_inches='tight')
                
            plt.close(fig)
            
    print(f"合并网格图已保存到 PDF & JPG! (共 {n_genes} 个基因)")


def plot_gene_growth_curves(data_dict, gene_list, output_dir, time_max, title='Genes Growth Curves', output_name='genes_growth_curves.pdf', chunk_size=20, n_cols_max=5, dpi=150, gene_map={}):
    """
    绘制指定基因在四种条件下的生长曲线（动态子图布局）
    """
    # 条件标签和颜色映射
    condition_labels = {
        'mut_stress': 'Mutant + Stress',
        'mut_nonstress': 'Mutant + Non-stress', 
        'con_stress': 'Control + Stress',
        'con_nonstress': 'Control + Non-stress'
    }
    
    condition_colors = {
        'mut_stress': '#d62728',      # 红色
        'mut_nonstress': '#2ca02c',   # 绿色
        'con_stress': '#ff7f0e',      # 橙色  
        'con_nonstress': '#1f77b4'    # 蓝色
    }
    
    n_genes = len(gene_list)
    if n_genes == 0:
        print("警告: 没有基因数据可绘制")
        return

    # 计算所有绘制基因在对应时间范围内的最大OD值以统一纵轴
    global_max_od = 0.0
    for condition in condition_labels.keys():
        if condition in data_dict:
            cols = []
            for gene in gene_list:
                if not condition.startswith('con_'):
                    if gene in data_dict[condition].columns:
                        cols.append(gene)
                else:
                    for col in data_dict[condition].columns:
                        if 'VC' in col:
                            cols.append(col)
                            break
            cols = list(set(cols))
            if cols:
                df_filtered = data_dict[condition]
                df_time_filtered = df_filtered[df_filtered.index <= time_max]
                if not df_time_filtered.empty:
                    max_val = df_time_filtered[cols].max().max()
                    if pd.notna(max_val) and max_val > global_max_od:
                        global_max_od = max_val
    y_max = max(0.1, global_max_od * 1.05) if global_max_od > 0 else 1.0

    output_path = Path(output_dir) / output_name
    with PdfPages(output_path) as pdf:
        for start in range(0, n_genes, chunk_size):
            subset = gene_list[start:start + chunk_size]
            n_cols = min(n_cols_max, len(subset))
            n_rows = (len(subset) + n_cols - 1) // n_cols
            fig_height = max(6, 3.5 * n_rows)
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(20, fig_height), constrained_layout=True)
            fig.suptitle(title, fontsize=16, fontweight='bold')
            if n_rows == 1 and n_cols == 1:
                axes = [axes]
            elif n_rows == 1:
                axes = axes
            else:
                axes = axes.flatten()
            for i, gene in enumerate(subset):
                ax = axes[i]
                curves_plotted = 0
                for condition, label in condition_labels.items():
                    if condition in data_dict:
                        col_name = None
                        if not condition.startswith('con_'):
                            # 突变株组找基因名
                            if gene in data_dict[condition].columns:
                                col_name = gene
                        else:
                            # 控制组统一找 VC
                            for col in data_dict[condition].columns:
                                if 'VC' in col:
                                    col_name = col
                                    break
                        
                        if col_name:
                            time_points = data_dict[condition].index.values
                            od_values = data_dict[condition][col_name].values
                            ax.plot(time_points, od_values,
                                    color=condition_colors[condition],
                                    label=label,
                                    linewidth=2,
                                    alpha=0.8)
                            curves_plotted += 1
                
                # 设置标题，包含基因名（如果有）
                display_name = gene
                if gene in gene_map and pd.notna(gene_map[gene]):
                    display_name = f"{gene} ({gene_map[gene]})"
                
                ax.set_title(f'{display_name}', fontsize=12, fontweight='bold')
                ax.set_xlabel('Time (h)', fontsize=10)
                ax.set_ylabel('OD600', fontsize=10)
                ax.grid(True, alpha=0.3)
                ax.set_xlim(0, time_max)
                ax.set_ylim(0, y_max)
                print(f"基因 {gene}: 绘制了 {curves_plotted} 条曲线")
            for i in range(len(subset), len(axes)):
                axes[i].set_visible(False)
            fig.legend(labels=['Mutant + Stress', 'Mutant + Non-stress', 'Control + Stress', 'Control + Non-stress'],
                       loc='lower center', bbox_to_anchor=(0.5, -0.02), ncol=4, fontsize=12)
            pdf.savefig(fig, dpi=dpi, bbox_inches='tight')
            plt.close(fig)
    print(f"生长曲线图已保存至: {output_path} (共{n_genes}个基因，分页输出)")


def main():
    """主函数"""
    import argparse
    parser = argparse.ArgumentParser(description='处理高通量生长曲线数据')
    parser.add_argument('--input_dir', type=str, required=True,
                        help='输入数据目录')
    parser.add_argument('--output_dir', type=str, required=True,
                        help='输出数据目录(04.gene_growth_curves)')
    parser.add_argument('--analysis_dir', type=str, required=True,
                        help='分析结果目录(03.stress_tolerance_analysis)')
    parser.add_argument('--time_max', type=float, default=25.0,
                        help='绘制的时间范围(小时)，默认25')
    parser.add_argument('--mapping_file', type=str, default=None,
                        help='基因映射文件路径 (Excel)')
    parser.add_argument('--top_n', type=int, default=10,
                        help='绘制的Top基因数量')
    # 绝对适应性阈值参数
    parser.add_argument('--threshold_red', type=float, default=None,
                        help='绝对适应性(OD)阈值')
    parser.add_argument('--threshold_auc', type=float, default=None,
                        help='绝对适应性(AUC)阈值')
    parser.add_argument('--threshold_mu', type=float, default=None,
                        help='绝对适应性(μ)阈值')
    parser.add_argument('--threshold_comprehensive_af', type=float, default=None,
                        help='综合绝对适应性(comprehensive_af)阈值')
    # 相对适应性阈值参数
    parser.add_argument('--threshold_rf_red', type=float, default=None,
                        help='相对适应性(OD)阈值')
    parser.add_argument('--threshold_rf_auc', type=float, default=None,
                        help='相对适应性(AUC)阈值')
    parser.add_argument('--threshold_rf_rate', type=float, default=None,
                        help='相对适应性(Rate)阈值')
    parser.add_argument('--threshold_rf_mu', type=float, default=None,
                        help='相对适应性(μ)阈值(作为rate的别名)')
    parser.add_argument('--threshold_comprehensive_rf', type=float, default=None,
                        help='综合相对适应性(comprehensive_rf)阈值')
    # 非胁迫阈值参数
    parser.add_argument('--threshold_rf_nonstress', type=float, default=0.95,
                        help='非胁迫相对适应性(OD)阈值')
    parser.add_argument('--threshold_comprehensive_rf_nonstress', type=float, default=0.95,
                        help='非胁迫综合相对适应性阈值')
    parser.add_argument('--threshold_af_nonstress', type=float, default=0.95,
                        help='非胁迫绝对适应性(OD)阈值')
    parser.add_argument('--threshold_comprehensive_af_nonstress', type=float, default=0.95,
                        help='非胁迫综合绝对适应性阈值')
    # 新增 tolerant / sensitive 参数支持
    parser.add_argument('--threshold_comprehensive_tolerant', '--threshold_comprehensive_toletant', type=float, default=None,
                        help='综合耐受评分阈值')
    parser.add_argument('--threshold_comprehensive_sensitive', type=float, default=None,
                        help='综合敏感评分阈值')
    # 兼容碳源
    parser.add_argument('--threshold_comprehensive', type=float, default=None,
                        help='综合评分阈值')
    args = parser.parse_args()

    # 处理 threshold_rf_mu 别名
    if args.threshold_rf_rate is None and args.threshold_rf_mu is not None:
        args.threshold_rf_rate = args.threshold_rf_mu

    # 如果指定了统一的 tolerant / sensitive 阈值，则自动应用
    if args.threshold_comprehensive_tolerant is not None:
        if args.threshold_comprehensive_rf is None:
            args.threshold_comprehensive_rf = args.threshold_comprehensive_tolerant
        if args.threshold_comprehensive_af is None:
            args.threshold_comprehensive_af = args.threshold_comprehensive_tolerant
    if args.threshold_comprehensive_sensitive is not None:
        if args.threshold_comprehensive_rf_nonstress is None:
            args.threshold_comprehensive_rf_nonstress = args.threshold_comprehensive_sensitive
        if args.threshold_comprehensive_af_nonstress is None:
            args.threshold_comprehensive_af_nonstress = args.threshold_comprehensive_sensitive

    # 设置路径
    data_dir = Path(args.input_dir)
    result_dir = Path(args.analysis_dir)
    output_dir = Path(args.output_dir)
    
    # 加载映射
    gene_map = {}
    if args.mapping_file and Path(args.mapping_file).exists():
        try:
            df_map = pd.read_excel(args.mapping_file)
            tag_col = None
            name_col = None
            for col in df_map.columns:
                if col.lower() in ['old_locus_tag', 'gene', 'id']: tag_col = col
                if col.lower() in ['gene_name', 'name']: name_col = col
            if tag_col and name_col:
                gene_map = pd.Series(df_map[name_col].values, index=df_map[tag_col]).to_dict()
                print(f"加载了 {len(gene_map)} 个基因映射")
        except Exception as e:
            print(f"加载映射文件失败: {e}")

    # 创建输出目录
    output_dir.mkdir(parents=True, exist_ok=True)
    comprehensive_dir = output_dir / 'comprehensive'
    comp_rf_dir = comprehensive_dir / 'RF'
    comp_rf_dir.mkdir(parents=True, exist_ok=True)
    comp_af_dir = comprehensive_dir / 'AF'
    comp_af_dir.mkdir(parents=True, exist_ok=True)
    
    print("=== 开始绘制all基因生长曲线 ===")
    
    # 1. 加载时间序列数据
    print("\n1. 加载时间序列数据...")
    data_dict = load_time_series_data(data_dir)
    
    if not data_dict:
        print("错误: 无法加载数据文件")
        return
    
    # 2. 获取stress与nonstress all基因列表
    print("\n2. 获取all基因列表...")
    stress_rf_all = get_all_genes(
        result_dir, kind='stress', mode='rf',
        threshold_rf_red=args.threshold_rf_red,
        threshold_comprehensive_rf=args.threshold_comprehensive_rf,
        threshold_red=args.threshold_red,
        threshold_comprehensive_af=args.threshold_comprehensive_af,
        top_n=args.top_n
    )
    stress_af_all = get_all_genes(
        result_dir, kind='stress', mode='af',
        threshold_rf_red=args.threshold_rf_red,
        threshold_comprehensive_rf=args.threshold_comprehensive_rf,
        threshold_red=args.threshold_red,
        threshold_comprehensive_af=args.threshold_comprehensive_af,
        top_n=args.top_n
    )
    nonstress_rf_all = get_all_genes(
        result_dir, kind='nonstress', mode='rf',
        threshold_rf_nonstress=args.threshold_rf_nonstress,
        threshold_comprehensive_rf_nonstress=args.threshold_comprehensive_rf_nonstress,
        threshold_af_nonstress=args.threshold_af_nonstress,
        threshold_comprehensive_af_nonstress=args.threshold_comprehensive_af_nonstress,
        top_n=args.top_n
    )
    nonstress_af_all = get_all_genes(
        result_dir, kind='nonstress', mode='af',
        threshold_rf_nonstress=args.threshold_rf_nonstress,
        threshold_comprehensive_rf_nonstress=args.threshold_comprehensive_rf_nonstress,
        threshold_af_nonstress=args.threshold_af_nonstress,
        threshold_comprehensive_af_nonstress=args.threshold_comprehensive_af_nonstress,
        top_n=args.top_n
    )
    
    # 3. 绘制stress (Relative Fitness) all综合生长曲线图（PDF）
    if stress_rf_all:
        print("\n3. 绘制stress (Relative Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, stress_rf_all, comp_rf_dir, args.time_max,
            title=f'Tolerant Genes (RF, Threshold: {args.threshold_comprehensive_rf}, Count: {len(stress_rf_all)})',
            output_name=f'tolerant_rf_{args.threshold_comprehensive_rf}_{len(stress_rf_all)}_genes.pdf',
            gene_map=gene_map
        )
    
    # 3_af. 绘制stress (Absolute Fitness) all综合生长曲线图（PDF）
    if stress_af_all:
        print("\n3_af. 绘制stress (Absolute Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, stress_af_all, comp_af_dir, args.time_max,
            title=f'Tolerant Genes (AF, Threshold: {args.threshold_comprehensive_af}, Count: {len(stress_af_all)})',
            output_name=f'tolerant_af_{args.threshold_comprehensive_af}_{len(stress_af_all)}_genes.pdf',
            gene_map=gene_map
        )
    
    # 4_rf. 绘制nonstress (Relative Fitness) all综合生长曲线图（PDF）
    if nonstress_rf_all:
        print("\n4_rf. 绘制nonstress (Relative Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, nonstress_rf_all, comp_rf_dir, args.time_max,
            title=f'Sensitive Genes (RF, Threshold: {args.threshold_comprehensive_rf_nonstress}, Count: {len(nonstress_rf_all)})',
            output_name=f'sensitive_rf_{args.threshold_comprehensive_rf_nonstress}_{len(nonstress_rf_all)}_genes.pdf',
            gene_map=gene_map
        )

    # 4_af. 绘制nonstress (Absolute Fitness) all综合生长曲线图（PDF）
    if nonstress_af_all:
        print("\n4_af. 绘制nonstress (Absolute Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, nonstress_af_all, comp_af_dir, args.time_max,
            title=f'Sensitive Genes (AF, Threshold: {args.threshold_comprehensive_af_nonstress}, Count: {len(nonstress_af_all)})',
            output_name=f'sensitive_af_{args.threshold_comprehensive_af_nonstress}_{len(nonstress_af_all)}_genes.pdf',
            gene_map=gene_map
        )
        
    # 5. 绘制各适应性指标基因生长曲线（按阈值或 Top N）
    print(f"\n5. 绘制各适应性指标基因生长曲线...")
    analysis_file = result_dir / 'all_genes_analysis.csv'
    if analysis_file.exists():
        try:
            analysis_df = pd.read_csv(analysis_file)
            metrics = [
                'relative_fitness_red',
                'absolute_fitness_red',
                'relative_fitness_auc',
                'absolute_fitness_auc',
                'relative_fitness_mu',
                'absolute_fitness_mu',
                'relative_fitness_rate',
                'absolute_fitness_rate',
                'relative_fitness_lag',
                'absolute_fitness_lag',
                'relative_fitness_time_to_max',
                'absolute_fitness_time_to_max'
            ]
            threshold_map = {
                'relative_fitness_red':  getattr(args, 'threshold_rf_red', None),
                'absolute_fitness_red':  getattr(args, 'threshold_red', None),
                'relative_fitness_auc': getattr(args, 'threshold_rf_auc', None),
                'absolute_fitness_auc': getattr(args, 'threshold_auc', None),
                'relative_fitness_mu':  getattr(args, 'threshold_rf_mu', None),
                'absolute_fitness_mu':  getattr(args, 'threshold_mu', None),
                'relative_fitness_rate': getattr(args, 'threshold_rf_rate', None),
                'absolute_fitness_rate': getattr(args, 'threshold_rate', None),
                'relative_fitness_lag':  getattr(args, 'threshold_rf_lag', None),
                'absolute_fitness_lag':  getattr(args, 'threshold_lag', None),
                'relative_fitness_time_to_max': getattr(args, 'threshold_rf_time_to_max', None),
                'absolute_fitness_time_to_max': getattr(args, 'threshold_time_to_max', None),
                'comprehensive_rf':     getattr(args, 'threshold_comprehensive_rf', None),
                'comprehensive_af':     getattr(args, 'threshold_comprehensive_af', None) if getattr(args, 'threshold_comprehensive_af', None) is not None else getattr(args, 'threshold_comprehensive', None)
            }
            for metric in metrics:
                if metric.endswith('_rate'):
                    continue
                if metric in analysis_df.columns:
                    threshold = threshold_map[metric]
                    prefix_extra = ''
                    if metric == 'comprehensive_rf':
                        metric_dir = output_dir / 'comprehensive' / 'RF'
                        display_metric = 'Comprehensive RF'
                        prefix_extra = 'rf_'
                    elif metric == 'comprehensive_af':
                        metric_dir = output_dir / 'comprehensive' / 'AF'
                        display_metric = 'Comprehensive AF'
                        prefix_extra = 'af_'
                    elif metric.startswith('relative_fitness_'):
                        sub_metric = metric[len('relative_fitness_'):]
                        metric_dir = output_dir / 'relative_fitness' / sub_metric
                        display_metric = f"Relative Fitness {sub_metric.replace('mu', 'μ').replace('_', ' ').title()}"
                    elif metric.startswith('absolute_fitness_'):
                        sub_metric = metric[len('absolute_fitness_'):]
                        metric_dir = output_dir / 'absolute_fitness' / sub_metric
                        display_metric = f"Absolute Fitness {sub_metric.replace('mu', 'μ').replace('_', ' ').title()}"
                    else:
                        metric_dir = output_dir / metric
                        display_metric = metric
                    metric_dir.mkdir(parents=True, exist_ok=True)

                    if threshold is not None:
                        filtered_df = analysis_df[analysis_df[metric] >= threshold].sort_values(by=metric, ascending=False)
                        target_genes = filtered_df['gene'].tolist()
                        print(f"  指标 {metric} 阈值限制 >= {threshold}: 筛选出 {len(target_genes)} 个基因进行绘制")
                        if len(target_genes) == 0:
                            print(f"  警告: 没有基因满足 {metric} >= {threshold}，跳过绘图")
                            continue
                        plot_top_grid(
                            data_dict, target_genes, gene_map, metric_dir,
                            args.time_max, top_n=len(target_genes),
                            title=f'Genes by {display_metric} (Threshold >= {threshold}, Count: {len(target_genes)})',
                            filename_prefix=f'{prefix_extra}threshold_{threshold}_'
                        )
                    else:
                        print(f"  绘制指标 {metric} 的 Top {args.top_n} 基因生长曲线...")
                        top_metric_df = analysis_df.sort_values(by=metric, ascending=False).head(args.top_n)
                        top_genes = top_metric_df['gene'].tolist()
                        plot_top_grid(
                            data_dict, top_genes, gene_map, metric_dir,
                            args.time_max, top_n=args.top_n,
                            title=f'Top {args.top_n} Genes by {display_metric}',
                            filename_prefix=f'{prefix_extra}top'
                        )
                else:
                    print(f"  警告: 指标 {metric} 不在分析结果中，跳过")
        except Exception as e:
            print(f"  错误: 加载或绘制基因曲线失败: {e}")
    else:
        print(f"  警告: 无法找到分析结果文件 {analysis_file}")
    
    print("\n=== 生长曲线绘制完成 ===")
    print(f"所有图片已保存至: {output_dir}")

if __name__ == "__main__":
    main()
