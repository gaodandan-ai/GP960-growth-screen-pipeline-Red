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
        # Control条件文件的列名格式: ctrol-Cgl0419;Cgl1715;... 或 Cgl0419;Cgl1715;...
        # 需要为每个基因创建单独的列
        new_df_data = {}
        
        for col in df.columns:
            # 检查是否包含分号（多个基因）
            if ';' in col:
                # 无论是否有前缀，只要有分号，就提取基因列表
                # 如果有前缀（如 ctrol-），先去掉
                if '-' in col:
                    gene_part = col.split('-', 1)[1]
                else:
                    gene_part = col
                    
                genes = gene_part.split(';')
                
                # 为每个基因创建一个列，数据相同
                for gene in genes:
                    if gene.strip():  # 确保基因名不为空
                        new_df_data[gene.strip()] = df[col].values
            
            # 检查是否有前缀（单基因情况，如 ctrol-gene）
            elif '-' in col:
                gene_part = col.split('-', 1)[1]
                if gene_part.strip():
                     new_df_data[gene_part.strip()] = df[col].values
            
            # 其他情况（纯基因名）
            else:
                new_df_data[col] = df[col].values
        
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
        'mut_stress': 'mutant_stress_OD_cleaned.csv',
        'mut_nonstress': 'mutant_nonstress_OD_cleaned.csv', 
        'con_stress': 'Ctrol_stress_OD_cleaned.csv',
        'con_nonstress': 'Ctrol_nonstress_OD_cleaned.csv'
    }
    
    data_dict = {}
    
    for condition, filename in data_files.items():
        file_path = Path(data_dir) / filename
        if file_path.exists():
            # 所有文件现在都有时间列作为第一列
            df = pd.read_csv(file_path, index_col=0)
            # 标准化列名
            df = normalize_column_names(df, condition)
            # 将时间从分钟转换为小时
            df.index = df.index / 60.0
            
            data_dict[condition] = df
            print(f"已加载 {condition} 数据: {df.shape}, 时间范围: {df.index.min():.1f}-{df.index.max():.1f}小时")
        else:
            print(f"警告: 文件 {filename} 不存在")
    
    return data_dict

def load_raw_time_series_data(raw_dir):
    """
    加载四种条件下的原始时间序列OD数据 (包含所有平行重复)
    """
    if not raw_dir or not Path(raw_dir).exists():
        return {}
    
    data_files = {
        'mut_stress': 'mutant_stress_OD.csv',
        'mut_nonstress': 'mutant_nonstress_OD.csv', 
        'con_stress': 'Ctrol_stress_OD.csv',
        'con_nonstress': 'Ctrol_nonstress_OD.csv'
    }
    
    raw_data_dict = {}
    for condition, filename in data_files.items():
        file_path = Path(raw_dir) / filename
        if file_path.exists():
            try:
                df = pd.read_csv(file_path, index_col=0)
                # 将时间从分钟转换为小时
                df.index = df.index / 60.0
                raw_data_dict[condition] = df
                print(f"  已加载原始重复数据 {condition}: {df.shape}")
            except Exception as e:
                print(f"  警告: 加载原始文件 {filename} 失败: {e}")
    return raw_data_dict

def get_replicate_values(raw_df, gene, condition):
    """
    从原始DataFrame中寻找特定基因对应的重复数据列
    """
    if raw_df is None or raw_df.empty:
        return None
    
    is_control = condition in ['con_stress', 'con_nonstress']
    
    if not is_control:
        cols = []
        for col in raw_df.columns:
            if col == gene:
                cols.append(col)
            elif col.startswith(gene + '-'):
                suffix = col[len(gene)+1:]
                if suffix.isdigit():
                    cols.append(col)
        if cols:
            return raw_df[cols]
    else:
        cols = []
        for col in raw_df.columns:
            if '-' in col:
                prefix, gene_part = col.split('-', 1)
                genes = [g.strip() for g in gene_part.split(';')]
                if gene in genes:
                    cols.append(col)
        if cols:
            return raw_df[sorted(cols)]
            
    return None

def get_all_genes(result_dir, kind='stress', threshold_rf_red=None, threshold_comprehensive_rf=None,
                  threshold_red=None, threshold_comprehensive_af=None,
                  threshold_rf_nonstress=0.95, threshold_comprehensive_rf_nonstress=0.95,
                  threshold_af_nonstress=0.95, threshold_comprehensive_af_nonstress=0.95,
                  mode='rf', top_n=None):
    """
    从指定CSV文件中获取all基因列表，并在此处按阈值进行筛选(fitness cut)
    """
    analysis_dir = Path(result_dir)
    analysis_file = analysis_dir / 'all_genes_analysis.csv'
    
    if not analysis_file.exists():
        # Fallback if all_genes_analysis.csv does not exist
        file_path = analysis_dir / ('stress_tolerant_genes.csv' if kind == 'stress' else 'nonstress_tolerant_genes.csv')
        if file_path.exists():
            df = pd.read_csv(file_path)
            return df['gene'].tolist()
        return []
        
    df = pd.read_csv(analysis_file)
    
    if kind == 'stress':
        if mode == 'af':
            sort_col = 'comprehensive_af'
            if sort_col not in df.columns:
                print(f"警告: 列 '{sort_col}' 不存在于 {analysis_file} 中，无法获取 '{mode}' 模式下的基因。")
                return []
            t_comp = threshold_comprehensive_af if threshold_comprehensive_af is not None else 1.05
            filtered_df = df[
                df['comprehensive_af'] >= t_comp
            ]
        else:
            sort_col = 'comprehensive_rf'
            if sort_col not in df.columns:
                print(f"警告: 列 '{sort_col}' 不存在于 {analysis_file} 中，无法获取 '{mode}' 模式下的基因。")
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
                print(f"警告: 列 '{sort_col}' 不存在于 {analysis_file} 中，无法获取 '{mode}' 模式下的基因。")
                return []
            t_comp = threshold_comprehensive_af_nonstress if threshold_comprehensive_af_nonstress is not None else 0.95
            filtered_df = df[
                df['comprehensive_af'] < t_comp
            ]
        else:
            sort_col = 'comprehensive_rf'
            if sort_col not in df.columns:
                print(f"警告: 列 '{sort_col}' 不存在于 {analysis_file} 中，无法获取 '{mode}' 模式下的基因。")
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



def plot_gene_growth_curves(data_dict, gene_list, output_dir, title='Genes Growth Curves', output_name='genes_growth_curves.pdf', chunk_size=20, n_cols_max=5, dpi=150, time_max=48, gene_map={}, raw_data_dict=None):
    """
    绘制指定基因在四种条件下的生长曲线（动态子图布局）
    
    Parameters:
    data_dict (dict): 包含四种条件数据的字典
    gene_list (list): 要绘制的基因列表
    output_dir (str): 输出目录路径
    title (str): 图标题
    output_name (str): 输出文件名（含扩展名）
    time_max (float): 最大显示时间（小时）
    gene_map (dict): 基因ID到名称的映射
    raw_data_dict (dict): 原始数据字典，用于获取生物学重复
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
    output_path = Path(output_dir) / output_name
    
    is_pdf = output_name.lower().endswith('.pdf')
    
    # 如果不是 PDF，则表示绘制单个 JPG 图像文件，需要将所有基因画在同一张图内
    if not is_pdf:
        chunk_size = n_genes
        
    def render_pages(pdf=None):
        for start in range(0, n_genes, chunk_size):
            subset = gene_list[start:start + chunk_size]
            n_cols = min(n_cols_max, len(subset))
            n_rows = (len(subset) + n_cols - 1) // n_cols
            fig_height = max(6, 3.5 * n_rows)
            # 使用 max(20, 3.5 * n_cols) 动态扩展宽度，防止 10 列 subplot 时内容重叠挤压
            fig_width = max(20, 3.5 * n_cols)
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(fig_width, fig_height), constrained_layout=True)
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
                    if condition in data_dict and gene in data_dict[condition].columns:
                        time_points = data_dict[condition].index.values
                        od_values = data_dict[condition][gene].values
                        
                        has_replicates = False
                        if raw_data_dict and condition in raw_data_dict:
                            rep_df = get_replicate_values(raw_data_dict[condition], gene, condition)
                            if rep_df is not None and not rep_df.empty:
                                has_replicates = True
                                rep_df = rep_df.reindex(data_dict[condition].index, method='nearest')
                                # 计算前5个时间点三个重复的均值 baseline
                                baseline = np.nanmean(rep_df.iloc[:5].values)
                                # 所有数据点减去 baseline，负值当成 0
                                rep_df_adj = np.clip(rep_df - baseline, 0, None)
                                # 均值线和标准差
                                od_values_adj = rep_df_adj.mean(axis=1).fillna(0).values
                                std_values = rep_df_adj.std(axis=1).fillna(0).values
                                
                                ax.plot(time_points, od_values_adj,
                                        color=condition_colors[condition],
                                        label=label,
                                        linewidth=2,
                                        alpha=0.8)
                                
                                lower_bound = np.clip(od_values_adj - std_values, 0, None)
                                upper_bound = od_values_adj + std_values
                                ax.fill_between(time_points,
                                                lower_bound,
                                                upper_bound,
                                                color=condition_colors[condition],
                                                alpha=0.15)
                                curves_plotted += 1
                                
                        if not has_replicates:
                            # 降级方案：使用 cleaned 数据并减去前5个点均值
                            baseline = np.nanmean(od_values[:5])
                            od_values_adj = np.clip(od_values - baseline, 0, None)
                            ax.plot(time_points, od_values_adj,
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
                ax.set_ylim(0, None)
                print(f"基因 {gene}: 绘制了 {curves_plotted} 条曲线")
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
                           loc='lower center', bbox_to_anchor=(0.5, -0.02), ncol=4, fontsize=12)
            if is_pdf and pdf is not None:
                pdf.savefig(fig, dpi=dpi, bbox_inches='tight')
            else:
                fig.savefig(output_path, dpi=dpi, bbox_inches='tight')
            plt.close(fig)

    if is_pdf:
        with PdfPages(output_path) as pdf:
            render_pages(pdf)
        print(f"生长曲线图已保存至 PDF: {output_path} (共{n_genes}个基因，分页输出)")
    else:
        render_pages()
        print(f"生长曲线图已保存至图片: {output_path} (共{n_genes}个基因，单页合并)")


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


def plot_single_top_gene_curve(data_dict, gene, display_name, output_path, time_max=30, raw_data_dict=None):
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
            
            has_replicates = False
            if raw_data_dict and condition in raw_data_dict:
                rep_df = get_replicate_values(raw_data_dict[condition], gene, condition)
                if rep_df is not None and not rep_df.empty:
                    has_replicates = True
                    rep_df = rep_df.reindex(data_dict[condition].index, method='nearest')
                    # 计算前5个时间点三个重复的均值 baseline
                    baseline = np.nanmean(rep_df.iloc[:5].values)
                    # 所有数据点减去 baseline，负值当成 0
                    rep_df_adj = np.clip(rep_df - baseline, 0, None)
                    # 均值线和标准差
                    od_values_adj = rep_df_adj.mean(axis=1).fillna(0).values
                    std_values = rep_df_adj.std(axis=1).fillna(0).values
                    
                    ax.plot(time_points, od_values_adj,
                            color=condition_colors[condition],
                            label=label,
                            linewidth=2.5,
                            alpha=0.9)
                    
                    lower_bound = np.clip(od_values_adj - std_values, 0, None)
                    upper_bound = od_values_adj + std_values
                    ax.fill_between(time_points,
                                    lower_bound,
                                    upper_bound,
                                    color=condition_colors[condition],
                                    alpha=0.15)
                    curves_plotted += 1
            
            if not has_replicates:
                # 降级方案：使用 cleaned 数据并减去前5个点均值
                baseline = np.nanmean(od_values[:5])
                od_values_adj = np.clip(od_values - baseline, 0, None)
                ax.plot(time_points, od_values_adj,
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


def plot_top_grid(data_dict, top_genes, gene_map, output_dir, time_max=30, top_n=10, raw_data_dict=None, title=None, filename_prefix='top'):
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
        
    chunk_size = 20  # 每页最多20个子图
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
            fig_width = max(22, 3.5 * n_cols)
            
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
                    if condition in data_dict and gene in data_dict[condition].columns:
                        time_points = data_dict[condition].index.values
                        od_values = data_dict[condition][gene].values
                        
                        has_replicates = False
                        if raw_data_dict and condition in raw_data_dict:
                            rep_df = get_replicate_values(raw_data_dict[condition], gene, condition)
                            if rep_df is not None and not rep_df.empty:
                                has_replicates = True
                                rep_df = rep_df.reindex(data_dict[condition].index, method='nearest')
                                baseline = np.nanmean(rep_df.iloc[:5].values)
                                rep_df_adj = np.clip(rep_df - baseline, 0, None)
                                od_values_adj = rep_df_adj.mean(axis=1).fillna(0).values
                                std_values = rep_df_adj.std(axis=1).fillna(0).values
                                
                                ax.plot(time_points, od_values_adj,
                                        color=condition_colors[condition],
                                        label=label,
                                        linewidth=2.2,
                                        alpha=0.85)
                                
                                lower_bound = np.clip(od_values_adj - std_values, 0, None)
                                upper_bound = od_values_adj + std_values
                                ax.fill_between(time_points,
                                                lower_bound,
                                                upper_bound,
                                                color=condition_colors[condition],
                                                alpha=0.15)
                                                
                        if not has_replicates:
                            baseline = np.nanmean(od_values[:5])
                            od_values_adj = np.clip(od_values - baseline, 0, None)
                            ax.plot(time_points, od_values_adj,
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
    parser.add_argument('--time_max', type=float, default=48.0,
                        help='最大显示时间（小时），默认48小时')
    parser.add_argument('--mapping_file', type=str, default=None,
                        help='基因映射文件路径 (Excel)')
    parser.add_argument('--raw_dir', type=str, default=None,
                        help='原始数据目录（包含未均一化的重复数据），用于绘制误差棒')
    parser.add_argument('--top_n', type=int, default=10,
                        help='绘制的Top基因数量')
    # 阈值参数（absolute fitness）
    parser.add_argument('--threshold_red', type=float, default=None,
                        help='绝对适应性(OD)阈值')
    parser.add_argument('--threshold_auc', type=float, default=None,
                        help='绝对适应性(AUC)阈值')
    parser.add_argument('--threshold_mu', type=float, default=None,
                        help='绝对适应性(μ)阈值')
    parser.add_argument('--threshold_comprehensive_af', type=float, default=None,
                        help='综合绝对适应性(comprehensive_af)阈值')
    # 阈值参数（relative fitness）
    parser.add_argument('--threshold_rf_red', type=float, default=None,
                        help='相对适应性(OD)阈值')
    parser.add_argument('--threshold_rf_auc', type=float, default=None,
                        help='相对适应性(AUC)阈值')
    parser.add_argument('--threshold_rf_mu', type=float, default=None,
                        help='相对适应性(μ)阈值')
    parser.add_argument('--threshold_comprehensive_rf', type=float, default=None,
                        help='综合相对适应性(comprehensive_rf)阈值')
    # 阈值参数（nonstress）
    parser.add_argument('--threshold_rf_nonstress', type=float, default=0.95,
                        help='非胁迫相对适应性(OD)阈值')
    parser.add_argument('--threshold_comprehensive_rf_nonstress', type=float, default=0.95,
                        help='非胁迫综合相对适应性阈值')
    parser.add_argument('--threshold_af_nonstress', type=float, default=0.95,
                        help='绝对适应性(OD)低阈值')
    parser.add_argument('--threshold_comprehensive_af_nonstress', type=float, default=0.95,
                        help='绝对综合适应性低阈值')
    # 新增 tolerant / sensitive 参数支持
    parser.add_argument('--threshold_comprehensive_tolerant', '--threshold_comprehensive_toletant', type=float, default=None,
                        help='综合耐受评分阈值')
    parser.add_argument('--threshold_comprehensive_sensitive', type=float, default=None,
                        help='综合敏感评分阈值')
    args = parser.parse_args()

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
    
    # 自动识别 raw_dir
    raw_dir = args.raw_dir
    if not raw_dir:
        if data_dir.name == '02.cleaned_data':
            auto_raw_dir = data_dir.parent / '01.ppraw_data'
            if auto_raw_dir.exists():
                raw_dir = auto_raw_dir
                print(f"自动检测到原始数据目录: {raw_dir}")
    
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
    all_genes_dir = output_dir / 'all_genes'
    all_genes_dir.mkdir(parents=True, exist_ok=True)
    
    print("=== 开始绘制all基因生长曲线 ===")
    print(f"时间范围设置: 0 - {args.time_max} 小时")
    
    # 1. 加载时间序列数据
    print("\n1. 加载时间序列数据...")
    data_dict = load_time_series_data(data_dir)
    
    if not data_dict:
        print("错误: 无法加载数据文件")
        return
        
    # 加载原始重复数据
    raw_data_dict = load_raw_time_series_data(raw_dir)
    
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
            data_dict, stress_rf_all, comp_rf_dir,
            title=f'Tolerant Genes (RF, Threshold: {args.threshold_comprehensive_rf}, Count: {len(stress_rf_all)})',
            output_name=f'tolerant_rf_{args.threshold_comprehensive_rf}_{len(stress_rf_all)}_genes.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        
        # 3b. 绘制stress all合并生长曲线图（单页 PDF）
        print("\n3b. 绘制stress (Relative Fitness) all合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, stress_rf_all, comp_rf_dir,
            title=f'Tolerant Genes (RF, Threshold: {args.threshold_comprehensive_rf}, Count: {len(stress_rf_all)}) (Combined)',
            output_name=f'tolerant_rf_{args.threshold_comprehensive_rf}_{len(stress_rf_all)}_genes_combined.pdf',
            chunk_size=len(stress_rf_all),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("警告: 无法获取stress RF all基因列表，跳过stress-tolerant (RF)绘图")

    # 3_af. 绘制stress (Absolute Fitness) all综合生长曲线图（PDF）
    if stress_af_all:
        print("\n3_af. 绘制stress (Absolute Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, stress_af_all, comp_af_dir,
            title=f'Tolerant Genes (AF, Threshold: {args.threshold_comprehensive_af}, Count: {len(stress_af_all)})',
            output_name=f'tolerant_af_{args.threshold_comprehensive_af}_{len(stress_af_all)}_genes.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        
        # 3b_af. 绘制stress all合并生长曲线图（单页 PDF）
        print("\n3b_af. 绘制stress (Absolute Fitness) all合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, stress_af_all, comp_af_dir,
            title=f'Tolerant Genes (AF, Threshold: {args.threshold_comprehensive_af}, Count: {len(stress_af_all)}) (Combined)',
            output_name=f'tolerant_af_{args.threshold_comprehensive_af}_{len(stress_af_all)}_genes_combined.pdf',
            chunk_size=len(stress_af_all),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("警告: 无法获取stress AF all基因列表，跳过stress-tolerant (AF)绘图")
        
    # 4_rf. 绘制nonstress (Relative Fitness) all综合生长曲线图（PDF）
    if nonstress_rf_all:
        print("\n4_rf. 绘制nonstress (Relative Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, nonstress_rf_all, comp_rf_dir,
            title=f'Sensitive Genes (RF, Threshold: {args.threshold_comprehensive_rf_nonstress}, Count: {len(nonstress_rf_all)})',
            output_name=f'sensitive_rf_{args.threshold_comprehensive_rf_nonstress}_{len(nonstress_rf_all)}_genes.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        
        # 4b_rf. 绘制nonstress all合并生长曲线图（单页 PDF）
        print("\n4b_rf. 绘制nonstress (Relative Fitness) all合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, nonstress_rf_all, comp_rf_dir,
            title=f'Sensitive Genes (RF, Threshold: {args.threshold_comprehensive_rf_nonstress}, Count: {len(nonstress_rf_all)}) (Combined)',
            output_name=f'sensitive_rf_{args.threshold_comprehensive_rf_nonstress}_{len(nonstress_rf_all)}_genes_combined.pdf',
            chunk_size=len(nonstress_rf_all),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("警告: 无法获取nonstress RF all基因列表，跳过nonstress-tolerant (RF)绘图")

    # 4_af. 绘制nonstress (Absolute Fitness) all综合生长曲线图（PDF）
    if nonstress_af_all:
        print("\n4_af. 绘制nonstress (Absolute Fitness) all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, nonstress_af_all, comp_af_dir,
            title=f'Sensitive Genes (AF, Threshold: {args.threshold_comprehensive_af_nonstress}, Count: {len(nonstress_af_all)})',
            output_name=f'sensitive_af_{args.threshold_comprehensive_af_nonstress}_{len(nonstress_af_all)}_genes.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        
        # 4b_af. 绘制nonstress all合并生长曲线图（单页 PDF）
        print("\n4b_af. 绘制nonstress (Absolute Fitness) all合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, nonstress_af_all, comp_af_dir,
            title=f'Sensitive Genes (AF, Threshold: {args.threshold_comprehensive_af_nonstress}, Count: {len(nonstress_af_all)}) (Combined)',
            output_name=f'sensitive_af_{args.threshold_comprehensive_af_nonstress}_{len(nonstress_af_all)}_genes_combined.pdf',
            chunk_size=len(nonstress_af_all),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("警告: 无法获取nonstress AF all基因列表，跳过nonstress-tolerant (AF)绘图")

    
    # 5. 绘制所有基因的综合生长曲线图（PDF）
    print("\n5. 绘制所有基因的综合生长曲线图...")
    all_genes = []
    for cond in ['mut_stress', 'mut_nonstress', 'con_stress', 'con_nonstress']:
        if cond in data_dict:
            all_genes = sorted(list(data_dict[cond].columns))
            break
            
    if all_genes:
        plot_gene_growth_curves(
            data_dict, all_genes, all_genes_dir,
            title='ALL Genes Growth Curves',
            output_name='all_genes_growth_curves.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        
        # 5b. 绘制所有基因合并生长曲线图（单页 PDF）
        print("\n5b. 绘制所有基因合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, all_genes, all_genes_dir,
            title='ALL Genes Growth Curves (Combined)',
            output_name='all_genes_growth_curves_combined.pdf',
            chunk_size=len(all_genes),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("错误: 无法获取基因列表来绘制所有基因 of the图")
    
    # 6. 绘制各适应性指标基因生长曲线（按阈值或 Top N）
    print(f"\n6. 绘制各适应性指标基因生长曲线...")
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
                'relative_fitness_rate': getattr(args, 'threshold_rf_mu', None),
                'absolute_fitness_rate': getattr(args, 'threshold_mu', None),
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
                            args.time_max, top_n=len(target_genes), raw_data_dict=raw_data_dict,
                            title=f'Genes by {display_metric} (Threshold >= {threshold}, Count: {len(target_genes)})',
                            filename_prefix=f'{prefix_extra}threshold_{threshold}_'
                        )
                    else:
                        print(f"  绘制指标 {metric} 的 Top {args.top_n} 基因生长曲线...")
                        top_metric_df = analysis_df.sort_values(by=metric, ascending=False).head(args.top_n)
                        top_genes = top_metric_df['gene'].tolist()
                        plot_top_grid(
                            data_dict, top_genes, gene_map, metric_dir,
                            args.time_max, top_n=args.top_n, raw_data_dict=raw_data_dict,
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
