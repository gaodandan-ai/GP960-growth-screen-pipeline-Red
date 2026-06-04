#!/usr/bin/env python3
"""
09.plot_top_strains_curves.py
绘制各特征Top N菌株的生长曲线 (双重复)。
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from matplotlib.backends.backend_pdf import PdfPages
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial', 'SimHei']
plt.rcParams['axes.unicode_minus'] = False
sns.set_style("whitegrid")

def normalize_column_names(df, condition):
    """
    标准化对照组的列名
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
            df.index = df.index / 60.0
            data_dict[condition] = df
            print(f"Loaded {condition}: {df.shape}")
        else:
            print(f"Warning: {filename} not found")
    return data_dict

def load_raw_time_series_data(raw_dir):
    """加载包含原始重复的OD数据"""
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
    """提取生物学重复"""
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

def plot_growth_curves_by_feature(data_dict, top_file, output_dir, output_name='top_strains_curves_by_feature.pdf', time_max=48, gene_map={}, raw_data_dict=None, top_n=5):
    output_path = Path(output_dir) / output_name
    output_dir = Path(output_dir)
    
    df = pd.read_csv(top_file)
    
    all_strains_file = Path(top_file).parent / 'all_strains_ranking_per_feature.csv'
    all_df = None
    if all_strains_file.exists():
        all_df = pd.read_csv(all_strains_file)
        print(f"Loaded all strains ranking from: {all_strains_file}")
    
    # 动态确定绝对/相对适应性列名
    val_col = 'AF_Value' if 'AF_Value' in (all_df.columns if all_df is not None else df.columns) else 'RF_Value'
    metric_label = 'AF' if val_col == 'AF_Value' else 'RF'
    xlabel_text = 'Absolute Fitness (AF) Value' if val_col == 'AF_Value' else 'Relative Fitness (RF) Value'
    
    condition_labels = {
        'mut_stress': 'Mutant + Stress',
        'con_stress': 'Control + Stress'
    }
    
    condition_colors = {
        'mut_stress': '#d62728',
        'con_stress': '#ff7f0e'
    }
    
    features = df['Feature'].unique()
    
    for feature in features:
        feature_pdf_path = output_dir / f"{feature}_ranking.pdf"
        
        with PdfPages(feature_pdf_path) as pdf:
            # 第一页：排序图
            if all_df is not None:
                feat_all_df = all_df[all_df['Feature'] == feature].sort_values('Rank', ascending=False)
                feat_all_df = feat_all_df.dropna(subset=[val_col])
                if not feat_all_df.empty:
                    genes = feat_all_df['Gene'].values
                    rf_values = feat_all_df[val_col].values
                    
                    names = []
                    for g in genes:
                        if g in gene_map and pd.notna(gene_map[g]):
                            names.append(f"{g} ({gene_map[g]})")
                        else:
                            names.append(g)
                            
                    fig_height = max(10, len(genes) * 0.22)
                    fig_rank, ax_rank = plt.subplots(figsize=(10, fig_height))
                    
                    norm = plt.Normalize(rf_values.min(), rf_values.max() if rf_values.max() != rf_values.min() else rf_values.min() + 1)
                    colors = plt.cm.viridis(norm(rf_values))
                    
                    bars = ax_rank.barh(names, rf_values, color=colors, edgecolor='none', height=0.7)
                    
                    max_val = max(rf_values)
                    offset = max_val * 0.005 if max_val > 0 else 0.005
                    for bar in bars:
                        width = bar.get_width()
                        ax_rank.text(width + offset, bar.get_y() + bar.get_height()/2, 
                                     f'{width:.3f}', 
                                     va='center', ha='left', fontsize=8, color='black')
                                     
                    ax_rank.set_title(f"Strains Ranking for Feature: {feature}", fontsize=14, fontweight='bold', pad=15)
                    ax_rank.set_xlabel(xlabel_text, fontsize=12)
                    ax_rank.set_ylabel("Strains", fontsize=12)
                    ax_rank.grid(True, axis='x', alpha=0.3)
                    
                    min_lim = min(0, rf_values.min() * 1.1)
                    max_lim = rf_values.max() * 1.15 if rf_values.max() > 0 else 1.15
                    ax_rank.set_xlim(left=min_lim, right=max_lim)
                    
                    pdf.savefig(fig_rank, bbox_inches='tight')
                    plt.close(fig_rank)
            
            # 第二页：Top N 菌株生长曲线
            if all_df is not None:
                feature_df = all_df[all_df['Feature'] == feature].sort_values('Rank').head(top_n)
            else:
                feature_df = df[df['Feature'] == feature].sort_values('Rank').head(top_n)
            n_plots = len(feature_df)
            n_cols = 3
            n_rows = (n_plots + n_cols - 1) // n_cols
            
            fig_curves, axes = plt.subplots(n_rows, n_cols, figsize=(18, 5 * n_rows), constrained_layout=True)
            if n_rows == 1 and n_cols == 1:
                axes = np.array([axes])
            axes = axes.flatten() if isinstance(axes, np.ndarray) else [axes]
            
            fig_curves.suptitle(f"Top {n_plots} Strains Curves for Feature: {feature}", fontsize=16, fontweight='bold', y=1.02)
            
            for i, (_, row) in enumerate(feature_df.iterrows()):
                gene = row['Gene']
                rank = row['Rank']
                rf_val = row[val_col]
                
                ax = axes[i]
                curves_found = False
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
                                        label=label, linewidth=2, alpha=0.8)
                                curves_found = True
                                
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
                                    label=label, linewidth=2, alpha=0.8)
                            curves_found = True
                
                display_name = gene
                if gene in gene_map and pd.notna(gene_map[gene]):
                    display_name = f"{gene} ({gene_map[gene]})"
                
                title = f"{display_name} (Rank {rank})\n{metric_label} = {rf_val:.2f}"
                ax.set_title(title, fontsize=12, fontweight='bold')
                ax.set_xlabel('Time (h)')
                ax.set_ylabel('OD600')
                ax.set_xlim(0, time_max)
                ax.grid(True, alpha=0.3)
                
                if not curves_found:
                    ax.text(0.5, 0.5, "Data Not Found", ha='center', va='center')
                
            for i in range(n_plots, len(axes)):
                axes[i].set_visible(False)
                
            handles, labels = axes[0].get_legend_handles_labels()
            if handles:
                fig_curves.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=2, fontsize=12)
                
            pdf.savefig(fig_curves, bbox_inches='tight')
            plt.close(fig_curves)
            
        print(f"Saved ranking & curves to: {feature_pdf_path}")
        
    # 2. 兼容性：生成原有的统一 PDF 仅包含曲线
    with PdfPages(output_path) as pdf:
        for feature in features:
            if all_df is not None:
                feature_df = all_df[all_df['Feature'] == feature].sort_values('Rank').head(top_n)
            else:
                feature_df = df[df['Feature'] == feature].sort_values('Rank').head(top_n)
            n_plots = len(feature_df)
            n_cols = 3
            n_rows = (n_plots + n_cols - 1) // n_cols
            
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(18, 5 * n_rows), constrained_layout=True)
            if n_rows == 1 and n_cols == 1:
                axes = np.array([axes])
            axes = axes.flatten() if isinstance(axes, np.ndarray) else [axes]
            
            fig.suptitle(f"Top {top_n} Strains for Feature: {feature}", fontsize=16, fontweight='bold', y=1.02)
            
            for i, (_, row) in enumerate(feature_df.iterrows()):
                gene = row['Gene']
                rank = row['Rank']
                rf_val = row[val_col]
                
                ax = axes[i]
                curves_found = False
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
                                        label=label, linewidth=2, alpha=0.8)
                                curves_found = True
                                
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
                                    label=label, linewidth=2, alpha=0.8)
                            curves_found = True
                
                display_name = gene
                if gene in gene_map and pd.notna(gene_map[gene]):
                    display_name = f"{gene} ({gene_map[gene]})"
                
                title = f"{display_name} (Rank {rank})\n{metric_label} = {rf_val:.2f}"
                ax.set_title(title, fontsize=12, fontweight='bold')
                ax.set_xlabel('Time (h)')
                ax.set_ylabel('OD600')
                ax.set_xlim(0, time_max)
                ax.grid(True, alpha=0.3)
                
                if not curves_found:
                    ax.text(0.5, 0.5, "Data Not Found", ha='center', va='center')
                
            for i in range(n_plots, len(axes)):
                axes[i].set_visible(False)
                
            handles, labels = axes[0].get_legend_handles_labels()
            if handles:
                fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=2, fontsize=12)
                
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)
            
    print(f"Saved unified curves to: {output_path}")

def main():
    import argparse
    parser = argparse.ArgumentParser(description='Plot top strains growth curves (double replicate)')
    parser.add_argument('--input_dir', type=str, required=True, help='Path to cleaned data directory')
    parser.add_argument('--top_file', '--top5_file', dest='top_file', type=str, required=True, help='Path to top_strains_per_feature.csv')
    parser.add_argument('--output_dir', type=str, required=True)
    parser.add_argument('--top_n', type=int, default=5, help='Number of top strains to plot curves for')
    parser.add_argument('--time_max', type=float, default=48.0, help='Max time to plot (hours)')
    parser.add_argument('--mapping_file', type=str, default=None, help='Excel file containing gene mapping')
    parser.add_argument('--raw_dir', type=str, default=None, help='原始数据目录，用于绘制误差棒')
    args = parser.parse_args()
    
    data_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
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
                print(f"Loaded {len(gene_map)} gene mappings")
        except Exception as e:
            print(f"Error loading mapping file: {e}")

    data_dict = load_time_series_data(args.input_dir)
    raw_data_dict = load_raw_time_series_data(raw_dir)
    plot_growth_curves_by_feature(data_dict, args.top_file, output_dir, time_max=args.time_max, gene_map=gene_map, raw_data_dict=raw_data_dict, top_n=args.top_n)

if __name__ == "__main__":
    main()
