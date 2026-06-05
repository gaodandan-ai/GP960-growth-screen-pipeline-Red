#!/usr/bin/env python3
"""
04.plot_gene_od.py
绘制all基因在胁迫条件与对照下的时间-OD分布图 (双重复)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from matplotlib.backends.backend_pdf import PdfPages
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'SimHei', 'Arial Unicode MS']
plt.rcParams['axes.unicode_minus'] = False
sns.set_style("whitegrid")

def normalize_column_names(df, condition):
    """
    标准化列名，处理对照组列名格式
    """
    if condition in ['con_stress']:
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
        
        new_df = pd.DataFrame(new_df_data, index=df.index)
        print(f"  标准化 {condition} 列名: 从 {len(df.columns)} 列扩展到 {len(new_df.columns)} 列")
        return new_df
    return df

def load_time_series_data(data_dir):
    """加载时间序列OD数据"""
    data_files = {
        'mut_stress': 'mutant_stress_OD_cleaned.csv',
        'con_stress': 'Ctrol_stress_OD_cleaned.csv'
    }
    data_dict = {}
    for condition, filename in data_files.items():
        file_path = Path(data_dir) / filename
        if file_path.exists():
            df = pd.read_csv(file_path, index_col=0)
            df = normalize_column_names(df, condition)
            df.index = df.index / 60.0  # 分钟转小时
            data_dict[condition] = df
            print(f"已加载 {condition} 数据: {df.shape}, 时间范围: {df.index.min():.1f}-{df.index.max():.1f}小时")
        else:
            print(f"警告: 文件 {filename} 不存在")
    return data_dict

def load_raw_time_series_data(raw_dir):
    """加载原始包含重复的OD数据"""
    if not raw_dir or not Path(raw_dir).exists():
        return {}
    data_files = {
        'mut_stress': 'mutant_stress_OD.csv',
        'con_stress': 'Ctrol_stress_OD.csv'
    }
    raw_data_dict = {}
    for condition, filename in data_files.items():
        file_path = Path(raw_dir) / filename
        if file_path.exists():
            try:
                df = pd.read_csv(file_path, index_col=0)
                df.index = df.index / 60.0
                raw_data_dict[condition] = df
                print(f"  已加载原始重复数据 {condition}: {df.shape}")
            except Exception as e:
                print(f"  警告: 加载原始文件 {filename} 失败: {e}")
    return raw_data_dict

def get_replicate_values(raw_df, gene, condition):
    """从原始DataFrame中寻找特定基因对应的重复数据列"""
    if raw_df is None or raw_df.empty:
        return None
    is_control = (condition == 'con_stress')
    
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

def get_all_genes(result_dir, kind='stress', threshold_red=None, threshold_comprehensive=None,
                  threshold_red_nonstress=0.95, threshold_comprehensive_nonstress=0.95, top_n=None):
    """从 all_genes_analysis.csv 中获取耐受/敏感基因列表，并按阈值进行筛选(fitness cut)"""
    analysis_dir = Path(result_dir)
    analysis_file = analysis_dir / 'all_genes_analysis.csv'
    
    if not analysis_file.exists():
        file_path = analysis_dir / ('stress_tolerant_genes.csv' if kind == 'stress' else 'nonstress_tolerant_genes.csv')
        if file_path.exists():
            df = pd.read_csv(file_path)
            return df['gene'].tolist()
        return []
        
    df = pd.read_csv(analysis_file)
    
    # 优先使用 comprehensive_af；若不存在，回退到 comprehensive_rf
    comp_col = 'comprehensive_af' if 'comprehensive_af' in df.columns else 'comprehensive_rf'
    od_col   = 'absolute_fitness_red' if 'absolute_fitness_red' in df.columns else 'relative_fitness_red'
    
    if kind == 'stress':
        t_comp = threshold_comprehensive if threshold_comprehensive is not None else 1.05
        filtered_df = df[
            df[comp_col] >= t_comp
        ]
        sort_col = comp_col
        ascending = False
    else:
        t_comp = threshold_comprehensive_nonstress if threshold_comprehensive_nonstress is not None else 0.95
        filtered_df = df[
            df[comp_col] < t_comp
        ]
        sort_col = comp_col
        ascending = True
        
    filtered_df = filtered_df.sort_values(sort_col, ascending=ascending)
    all_genes = filtered_df['gene'].tolist()
    if not all_genes and top_n is not None:
        fallback_df = df.sort_values(sort_col, ascending=ascending).head(top_n)
        all_genes = fallback_df['gene'].tolist()
        print(f"过滤后的胁迫{ '耐受' if kind == 'stress' else '不耐受(敏感)' }基因数为0，强制获取综合评分最高(耐受)或最低(敏感)的前 {len(all_genes)} 个基因")
    else:
        print(f"获取到过滤后的胁迫{ '耐受' if kind == 'stress' else '不耐受(敏感)' }基因数: {len(all_genes)}")
    return all_genes



def plot_gene_growth_curves(data_dict, gene_list, output_dir, title='Genes Growth Curves', output_name='genes_growth_curves.pdf', chunk_size=20, n_cols_max=5, dpi=150, time_max=48, gene_map={}, raw_data_dict=None):
    """绘制指定基因在胁迫与对照条件下的生长曲线"""
    condition_labels = {
        'mut_stress': 'Mutant + Stress',
        'con_stress': 'Control + Stress'
    }
    condition_colors = {
        'mut_stress': '#d62728',  # 红色
        'con_stress': '#ff7f0e'   # 橙色
    }
    
    n_genes = len(gene_list)
    if n_genes == 0:
        print("警告: 没有基因数据可绘制")
        return
    output_path = Path(output_dir) / output_name
    is_pdf = output_name.lower().endswith('.pdf')
    
    if not is_pdf:
        chunk_size = n_genes
        
    def render_pages(pdf=None):
        for start in range(0, n_genes, chunk_size):
            subset = gene_list[start:start + chunk_size]
            n_cols = min(n_cols_max, len(subset))
            n_rows = (len(subset) + n_cols - 1) // n_cols
            fig_height = max(6, 3.5 * n_rows)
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
                                # 用前5个点的均值作为基准线扣除
                                baseline = np.nanmean(rep_df.iloc[:5].values)
                                rep_df_adj = np.clip(rep_df - baseline, 0, None)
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
                            baseline = np.nanmean(od_values[:5])
                            od_values_adj = np.clip(od_values - baseline, 0, None)
                            ax.plot(time_points, od_values_adj,
                                    color=condition_colors[condition],
                                    label=label,
                                    linewidth=2,
                                    alpha=0.8)
                            curves_plotted += 1
                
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
                           loc='lower center', bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=12)
            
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

def plot_top_grid(data_dict, top_genes, gene_map, output_dir, time_max=30, top_n=10, raw_data_dict=None, title=None, filename_prefix='top'):
    """绘制 Top 基因的合并网格图（分页输出，避免超大图像崩溃）"""
    condition_labels = {
        'mut_stress': 'Mutant + Stress',
        'con_stress': 'Control + Stress'
    }
    condition_colors = {
        'mut_stress': '#d62728',
        'con_stress': '#ff7f0e'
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
                           loc='lower center', bbox_to_anchor=(0.5, -0.03), ncol=2, fontsize=13)
                           
            pdf.savefig(fig, dpi=150, bbox_inches='tight')
            
            if start == 0:
                pdf_path = Path(output_dir) / f'{filename_prefix}{top_n}_genes_curves.pdf'
                fig.savefig(pdf_path, bbox_inches='tight')
                
            plt.close(fig)
            
    print(f"合并网格图已保存到 PDF & JPG! (共 {n_genes} 个基因)")


def main():
    import argparse
    parser = argparse.ArgumentParser(description='处理高通量生长曲线数据 (双重复画图)')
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
                        help='原始数据目录，用于绘制误差棒')
    parser.add_argument('--top_n', type=int, default=10,
                        help='绘制的Top基因数量')
    parser.add_argument('--threshold_red', type=float, default=None,
                        help='绝对适应性(OD)筛选阈值')
    parser.add_argument('--threshold_auc', type=float, default=None,
                        help='绝对适应性(AUC)筛选阈值')
    parser.add_argument('--threshold_mu', type=float, default=None,
                        help='绝对适应性(生长速率μ)筛选阈值')
    parser.add_argument('--threshold_comprehensive', type=float, default=None,
                        help='综合绝对适应性筛选阈值')
    parser.add_argument('--threshold_red_nonstress', type=float, default=0.95,
                        help='敏感菌株OD筛选低阈值')
    parser.add_argument('--threshold_comprehensive_nonstress', type=float, default=0.95,
                        help='敏感菌株综合指标筛选低阈值')
    # 新增 tolerant / sensitive 参数支持
    parser.add_argument('--threshold_comprehensive_tolerant', '--threshold_comprehensive_toletant', type=float, default=None,
                        help='综合耐受评分阈值')
    parser.add_argument('--threshold_comprehensive_sensitive', type=float, default=None,
                        help='综合敏感评分阈值')
    args = parser.parse_args()

    # 如果指定了统一 of tolerant / sensitive 阈值，则自动应用
    if args.threshold_comprehensive_tolerant is not None:
        if args.threshold_comprehensive is None:
            args.threshold_comprehensive = args.threshold_comprehensive_tolerant
    if args.threshold_comprehensive_sensitive is not None:
        if args.threshold_comprehensive_nonstress is None:
            args.threshold_comprehensive_nonstress = args.threshold_comprehensive_sensitive

    data_dir = Path(args.input_dir)
    result_dir = Path(args.analysis_dir)
    output_dir = Path(args.output_dir)
    
    raw_dir = args.raw_dir
    if not raw_dir:
        if data_dir.name == '02.cleaned_data':
            auto_raw_dir = data_dir.parent / '01.ppraw_data'
            if auto_raw_dir.exists():
                raw_dir = auto_raw_dir
                print(f"自动检测到原始数据目录: {raw_dir}")
    
    gene_map = {}
    if args.mapping_file and Path(args.mapping_file).exists():
        try:
            df_map = pd.read_excel(args.mapping_file)
            tag_col, name_col = None, None
            for col in df_map.columns:
                if col.lower() in ['old_locus_tag', 'gene', 'id']: tag_col = col
                if col.lower() in ['gene_name', 'name']: name_col = col
            if tag_col and name_col:
                gene_map = pd.Series(df_map[name_col].values, index=df_map[tag_col]).to_dict()
                print(f"加载了 {len(gene_map)} 个基因映射")
        except Exception as e:
            print(f"加载映射文件失败: {e}")

    output_dir.mkdir(parents=True, exist_ok=True)
    
    print("=== 开始绘制all基因生长曲线 ===")
    print(f"时间范围设置: 0 - {args.time_max} 小时")
    
    data_dict = load_time_series_data(data_dir)
    if not data_dict:
        print("错误: 无法加载数据文件")
        return
        
    raw_data_dict = load_raw_time_series_data(raw_dir)
    
    stress_all = get_all_genes(
        result_dir, kind='stress',
        threshold_red=args.threshold_red,
        threshold_comprehensive=args.threshold_comprehensive,
        threshold_red_nonstress=args.threshold_red_nonstress,
        threshold_comprehensive_nonstress=args.threshold_comprehensive_nonstress,
        top_n=args.top_n
    )
    nonstress_all = get_all_genes(
        result_dir, kind='nonstress',
        threshold_red=args.threshold_red,
        threshold_comprehensive=args.threshold_comprehensive,
        threshold_red_nonstress=args.threshold_red_nonstress,
        threshold_comprehensive_nonstress=args.threshold_comprehensive_nonstress,
        top_n=args.top_n
    )
    comprehensive_dir = output_dir / 'comprehensive'
    comp_af_dir = comprehensive_dir / 'AF'
    comp_af_dir.mkdir(parents=True, exist_ok=True)
    all_genes_dir = output_dir / 'all_genes'
    all_genes_dir.mkdir(parents=True, exist_ok=True)

    if stress_all:
        print("\n3. 绘制stress all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, stress_all, comp_af_dir,
            title=f'Tolerant Genes (AF, Threshold: {args.threshold_comprehensive}, Count: {len(stress_all)})',
            output_name=f'tolerant_af_{args.threshold_comprehensive}_{len(stress_all)}_genes.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        print("\n3b. 绘制stress all合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, stress_all, comp_af_dir,
            title=f'Tolerant Genes (AF, Threshold: {args.threshold_comprehensive}, Count: {len(stress_all)}) (Combined)',
            output_name=f'tolerant_af_{args.threshold_comprehensive}_{len(stress_all)}_genes_combined.pdf',
            chunk_size=len(stress_all),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("警告: 无法获取胁谱耐受基因列表，跳过胁迫耐受基因曲线绘制")

    if nonstress_all:
        print("\n4. 绘制nonstress all综合生长曲线图...")
        plot_gene_growth_curves(
            data_dict, nonstress_all, comp_af_dir,
            title=f'Sensitive Genes (AF, Threshold: {args.threshold_comprehensive_nonstress}, Count: {len(nonstress_all)})',
            output_name=f'sensitive_af_{args.threshold_comprehensive_nonstress}_{len(nonstress_all)}_genes.pdf',
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
        print("\n4b. 绘制nonstress all合并生长曲线图 (单页 PDF)...")
        plot_gene_growth_curves(
            data_dict, nonstress_all, comp_af_dir,
            title=f'Sensitive Genes (AF, Threshold: {args.threshold_comprehensive_nonstress}, Count: {len(nonstress_all)}) (Combined)',
            output_name=f'sensitive_af_{args.threshold_comprehensive_nonstress}_{len(nonstress_all)}_genes_combined.pdf',
            chunk_size=len(nonstress_all),
            n_cols_max=15,
            time_max=args.time_max,
            gene_map=gene_map,
            raw_data_dict=raw_data_dict
        )
    else:
        print("警告: 无法获取敏感基因列表，跳过敏感基因曲线绘制")
    
    print("\n5. 绘制所有基因的综合生长曲线图...")
    all_genes = []
    for cond in ['mut_stress', 'con_stress']:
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
    
    print(f"\n6. 绘制各适应性指标基因生长曲线...")
    analysis_file = result_dir / 'all_genes_analysis.csv'
    if analysis_file.exists():
        try:
            analysis_df = pd.read_csv(analysis_file)
            metrics = [
                # 绝对适应性 (5个指标)
                'absolute_fitness_red',
                'absolute_fitness_auc',
                'absolute_fitness_mu',
                'absolute_fitness_lag',
                'absolute_fitness_time_to_max'
            ]
            threshold_map = {
                'absolute_fitness_red':         getattr(args, 'threshold_red', None),
                'absolute_fitness_auc':         getattr(args, 'threshold_auc', None),
                'absolute_fitness_mu':          getattr(args, 'threshold_mu', None),
                'absolute_fitness_lag':         None,
                'absolute_fitness_time_to_max': None,
                'comprehensive_af': (
                    getattr(args, 'threshold_comprehensive_af', None)
                    or getattr(args, 'threshold_comprehensive', None)
                )
            }
            for metric in metrics:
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
                        # 过滤满足阈值的基因
                        filtered_df = analysis_df[analysis_df[metric] >= threshold].sort_values(by=metric, ascending=False)
                        target_genes = filtered_df['gene'].tolist()
                        print(f"  指标 {metric} 阈值限制 >= {threshold}: 筛选出 {len(target_genes)} 个基因进行绘制")
                        
                        if len(target_genes) == 0:
                            print(f"  警告: 没有基因满足指标 {metric} >= {threshold} 的条件，跳过绘图")
                            continue
                            
                        plot_top_grid(
                            data_dict, target_genes, gene_map, metric_dir, 
                            args.time_max, top_n=len(target_genes), raw_data_dict=raw_data_dict,
                            title=f'Genes by {display_metric} (Threshold >= {threshold}, Count: {len(target_genes)})',
                            filename_prefix=f'{prefix_extra}threshold_{threshold}_'
                        )
                    else:
                        # 默认使用 Top N 逻辑
                        print(f"  绘制指标 {metric} 的 Top {args.top_n} 基因生长曲线...")
                        top_metric_df = analysis_df.sort_values(by=metric, ascending=False).head(args.top_n)
                        top_genes = top_metric_df['gene'].tolist()
                        
                        plot_top_grid(
                            data_dict, top_genes, gene_map, metric_dir, 
                            args.time_max, top_n=args.top_n, raw_data_dict=raw_data_dict,
                            title=f'Top {args.top_n} Genes by {display_metric}',
                            filename_prefix=f'{prefix_extra}top'
                        )
        except Exception as e:
            print(f"  错误: 加载或绘制基因曲线失败: {e}")
    else:
        print(f"  警告: 无法找到分析结果文件 {analysis_file}")

    print("\n=== 生长曲线绘制完成 ===")

if __name__ == "__main__":
    main()
