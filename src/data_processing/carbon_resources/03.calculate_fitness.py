#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
双重复胁迫耐受性分析 (只计算绝对适应性)
分析基因过表达实验中哪些基因在胁迫条件下表现出明显的耐受性。
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from scipy.optimize import curve_fit
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['font.family'] = ['DejaVu Sans', 'sans-serif']
plt.rcParams['axes.unicode_minus'] = False

class StressToleranceAnalyzer:
    def __init__(self, data_dir, af_threshold_stress=1.05, comprehensive_af_threshold_stress=1.05):
        """初始化分析器"""
        self.data_dir = Path(data_dir)
        self.results = {}
        self.af_threshold_stress = af_threshold_stress
        self.comprehensive_af_threshold_stress = comprehensive_af_threshold_stress
        
    def load_data(self, time_max_h=None):
        """加载数据并根据 time_max_h 进行时间截断"""
        print("正在加载清理后的数据...")
        
        cleaned_data_dir = self.data_dir
        self.mutant_stress = pd.read_csv(cleaned_data_dir / "mutant_stress_OD_cleaned.csv", index_col=0)
        self.ctrl_stress   = pd.read_csv(cleaned_data_dir / "Ctrol_stress_OD_cleaned.csv",   index_col=0)
        
        # 统一时间截断
        if time_max_h is not None:
            time_max_min = time_max_h * 60.0
            print(f"应用时间截断: {time_max_h} 小时 ({time_max_min} 分钟)")
            self.mutant_stress = self.mutant_stress[self.mutant_stress.index <= time_max_min]
            self.ctrl_stress = self.ctrl_stress[self.ctrl_stress.index <= time_max_min]

        # 统一 strip 列名
        for df in [self.mutant_stress, self.ctrl_stress]:
            df.columns = df.columns.str.strip()
        
        self.time_points = self.mutant_stress.index.values
        self.genes = list(self.mutant_stress.columns)
        
        print(f"数据加载完成:")
        print(f"- 时间点: {len(self.time_points)} 个 ({self.time_points[0]:.1f} - {self.time_points[-1]:.1f} 分钟)")
        print(f"- 基因数: {len(self.genes)} 个")
        
    def logistic_growth(self, t, K, r, t0):
        """Logistic生长模型"""
        return K / (1 + np.exp(-r * (t - t0)))
    
    def calculate_growth_parameters(self, od_values, time_points):
        """计算生长参数"""
        try:
            od_values = np.array(od_values)
            max_limit = 200 if np.nanmax(od_values) > 10 else 20
            valid_idx = (od_values > 0) & (od_values < max_limit) & np.isfinite(od_values)
            
            if np.sum(valid_idx) < 10:
                return None
                
            od_clean = od_values[valid_idx]
            time_clean = time_points[valid_idx]
            
            try:
                K_init = np.max(od_clean)
                r_init = 0.01
                t0_init = np.median(time_clean)
                
                popt, _ = curve_fit(self.logistic_growth, time_clean, od_clean, 
                                  p0=[K_init, r_init, t0_init], 
                                  maxfev=1000, bounds=([0.1, 0.001, 0], [max_limit, 1, 3000]))
                K, r, t0 = popt
            except:
                K = np.max(od_clean)
                r = 0.01
                t0 = time_clean[np.argmax(np.gradient(od_clean))]
            
            final_od = od_clean[-1]
            max_growth_rate = r * K / 4
            
            lag_time = 0
            initial_od = od_clean[0]
            threshold = initial_od * 2
            lag_idx = np.where(od_clean >= threshold)[0]
            if len(lag_idx) > 0:
                lag_time = time_clean[lag_idx[0]]
            
            if hasattr(np, 'trapezoid'):
                auc = np.trapezoid(od_clean, time_clean)
            else:
                auc = np.trapz(od_clean, time_clean)
            
            return {
                'final_od': final_od,
                'max_growth_rate': max_growth_rate,
                'lag_time': lag_time,
                'auc': auc,
                'carrying_capacity': K,
                'growth_rate_constant': r,
                'inflection_point': t0
            }
        except Exception as e:
            print(f"计算生长参数时出错: {e}")
            return None
    
    def find_control_column(self, gene):
        """查找基因对应的对照组列名"""
        gene = gene.strip()
        for col in self.ctrl_stress.columns:
            col_gene_part = col.split('-', 1)[-1] if '-' in col else col
            col_genes = [g.strip() for g in col_gene_part.split(';')]
            if gene in col_genes:
                return col
        return None
    
    def analyze_gene_performance(self):
        """分析每个基因的生长性能并计算绝对适应性"""
        print("正在分析基因生长性能（计算绝对适应性）...")
        gene_results = []
        
        for i, gene in enumerate(self.genes):
            if i % 500 == 0:
                print(f"处理进度: {i+1}/{len(self.genes)}")
            
            try:
                gene_col = gene
                if gene_col not in self.mutant_stress.columns:
                    continue
                
                mut_stress_data = self.mutant_stress[gene_col].values
                ctrl_col = self.find_control_column(gene)
                if ctrl_col is None:
                    continue
                
                con_stress_data = self.ctrl_stress[ctrl_col].values
                
                mut_stress_params = self.calculate_growth_parameters(mut_stress_data, self.time_points)
                con_stress_params = self.calculate_growth_parameters(con_stress_data, self.time_points)
                
                if any(params is None for params in [mut_stress_params, con_stress_params]):
                    continue
                
                # 计算绝对适应性 (Absolute Fitness: 突变胁迫 / 对照胁迫)
                absolute_fitness_od = mut_stress_params['final_od'] / con_stress_params['final_od'] if con_stress_params['final_od'] > 0 else 0
                absolute_fitness_auc = mut_stress_params['auc'] / con_stress_params['auc'] if con_stress_params['auc'] > 0 else 0
                absolute_fitness_mu = mut_stress_params['max_growth_rate'] / con_stress_params['max_growth_rate'] if con_stress_params['max_growth_rate'] > 0 else 0
                
                # 计算滞后期比例
                absolute_lag_ratio = mut_stress_params['lag_time'] / con_stress_params['lag_time'] if con_stress_params['lag_time'] > 0 else 1
                
                # 综合绝对适应性评分 (权重: 最终OD 40%, AUC 40%, 生长速率 20%)
                comprehensive_af = (absolute_fitness_od * 0.4 + absolute_fitness_auc * 0.4 + absolute_fitness_mu * 0.2)
                
                # 胁迫耐受性评分 (考虑滞后期惩罚)
                lag_penalty = 1 / max(absolute_lag_ratio, 0.1) if absolute_lag_ratio > 1 else 1
                tolerance_score = comprehensive_af * lag_penalty * 100
                
                gene_results.append({
                    'gene': gene,
                    'mut_stress_final_od': mut_stress_params['final_od'],
                    'con_stress_final_od': con_stress_params['final_od'],
                    'mut_stress_auc': mut_stress_params['auc'],
                    'con_stress_auc': con_stress_params['auc'],
                    'mut_stress_growth_rate': mut_stress_params['max_growth_rate'],
                    'con_stress_growth_rate': con_stress_params['max_growth_rate'],
                    'absolute_fitness_od': absolute_fitness_od,
                    'absolute_fitness_auc': absolute_fitness_auc,
                    'absolute_fitness_mu': absolute_fitness_mu,
                    'comprehensive_af': comprehensive_af,
                    'absolute_lag_ratio': absolute_lag_ratio,
                    'tolerance_score': tolerance_score,
                    'control_column': ctrl_col
                })
                
            except Exception as e:
                print(f"处理基因 {gene} 时出错: {e}")
                continue
        
        self.results_df = pd.DataFrame(gene_results)
        print(f"成功分析了 {len(self.results_df)} 个基因")
        
    def filter_stress_tolerant_genes(self, af_threshold_stress=1.05, comprehensive_af_threshold_stress=1.05):
        """筛选胁迫耐受性基因（基于绝对适应性） - 修改为不进行过滤"""
        print("不进行阈值过滤，输出所有基因...")
        tolerant_genes = self.results_df.copy()
        tolerant_genes = tolerant_genes.sort_values('comprehensive_af', ascending=False)
        return tolerant_genes
    
    def generate_summary_statistics(self):
        """生成汇总统计"""
        print("生成汇总统计...")
        summary = {
            'total_genes': len(self.results_df),
            'absolute_fitness_od_stats': self.results_df['absolute_fitness_od'].describe(),
            'absolute_fitness_auc_stats': self.results_df['absolute_fitness_auc'].describe(),
            'comprehensive_af_stats': self.results_df['comprehensive_af'].describe(),
            'tolerance_score_stats': self.results_df['tolerance_score'].describe()
        }
        return summary
    
    def plot_tolerance_distribution(self, output_dir, af_threshold_stress, comprehensive_af_threshold_stress):
        """绘制耐受性指标分布图"""
        print("绘制耐受性指标分布图...")
        
        # 所有的可能适应性指标列表
        metrics = [
            'relative_fitness_od',
            'relative_fitness_auc',
            'relative_fitness_rate',
            'relative_fitness_mu',
            'comprehensive_rf',
            'absolute_fitness_od',
            'absolute_fitness_auc',
            'absolute_fitness_mu',
            'comprehensive_af'
        ]
        
        # 为每个存在的指标绘制分布图，不加阈值红/紫线，仅保留 1.0 参考线
        for metric in metrics:
            if metric in self.results_df.columns:
                fig, ax = plt.subplots(1, 1, figsize=(8, 6))
                
                # 设定颜色
                color = 'skyblue'
                if 'comprehensive' in metric:
                    color = 'lightgreen'
                elif 'absolute' in metric:
                    color = 'lightcoral'
                
                # 画直方图
                ax.hist(self.results_df[metric], bins=50, alpha=0.7, color=color, edgecolor='black')
                ax.axvline(1.0, color='black', linestyle='-', alpha=0.5, label='Neutral (value=1.0)')
                
                # 处理标题 and 坐标轴标签
                display_name = metric.replace('_', ' ').title().replace('Od', 'OD').replace('Auc', 'AUC').replace('Rf', 'RF').replace('Af', 'AF')
                ax.set_xlabel(display_name)
                ax.set_ylabel('Number of Genes')
                ax.set_title(f'{display_name} Distribution')
                ax.legend()
                
                fig.tight_layout()
                fig.savefig(output_dir / f"{metric}_distribution.pdf", dpi=300, bbox_inches='tight')
                plt.close(fig)
                print(f"已输出分布图: {metric}_distribution.pdf")
                
        # 3) 耐受性评分分布 -> PDF
        if 'tolerance_score' in self.results_df.columns:
            fig3, ax3 = plt.subplots(1, 1, figsize=(8, 6))
            ax3.hist(self.results_df['tolerance_score'], bins=50, alpha=0.7, color='orange', edgecolor='black')
            ax3.set_xlabel('Stress Tolerance Score')
            ax3.set_ylabel('Number of Genes')
            ax3.set_title('Stress Tolerance Score Distribution')
            fig3.tight_layout()
            fig3.savefig(output_dir / "tolerance_score_distribution.pdf", dpi=300, bbox_inches='tight')
            plt.close(fig3)
            
        # 4) 相对适应性/绝对适应性散点图 -> PDF (不添加红/紫阈值线)
        fig4, ax4 = plt.subplots(1, 1, figsize=(8, 6))
        
        # 判断是用相对适应性还是绝对适应性画散点图
        x_metric = 'relative_fitness_od' if 'relative_fitness_od' in self.results_df.columns else 'absolute_fitness_od'
        y_metric = 'comprehensive_rf' if 'comprehensive_rf' in self.results_df.columns else 'comprehensive_af'
        
        if x_metric in self.results_df.columns and y_metric in self.results_df.columns:
            scatter = ax4.scatter(self.results_df[x_metric], self.results_df[y_metric], 
                                  c=self.results_df['tolerance_score'], cmap='viridis', alpha=0.6)
            ax4.axhline(1.0, color='black', linestyle='-', alpha=0.3)
            ax4.axvline(1.0, color='black', linestyle='-', alpha=0.3)
            
            x_label = x_metric.replace('_', ' ').title().replace('Od', 'OD')
            y_label = y_metric.replace('_', ' ').title().replace('Rf', 'RF').replace('Af', 'AF')
            ax4.set_xlabel(x_label)
            ax4.set_ylabel(y_label)
            ax4.set_title(f'{x_label} vs {y_label}')
            plt.colorbar(scatter, ax=ax4, label='Stress Tolerance Score')
            fig4.tight_layout()
            fig4.savefig(output_dir / "rf_vs_comprehensive_scatter.pdf", dpi=300, bbox_inches='tight')
            plt.close(fig4)
        
    def save_results(self, output_dir, af_threshold_stress, comprehensive_af_threshold_stress):
        """保存分析结果"""
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        
        print(f"保存结果到 {output_dir}")
        
        # 保存完整结果
        self.results_df.to_csv(output_dir / "all_genes_analysis.csv", index=False)
        
        # 筛选并保存胁迫耐受性基因
        tolerant_genes = self.filter_stress_tolerant_genes(af_threshold_stress, comprehensive_af_threshold_stress)
        tolerant_genes.to_csv(output_dir / "stress_tolerant_genes.csv", index=False)
        
        # 将各适应性指标的排序结果保存到同一个 Excel 文件的不同 Sheet 中
        fitness_metrics = [
            'absolute_fitness_od',
            'absolute_fitness_auc',
            'absolute_fitness_mu',
            'comprehensive_af'
        ]
        
        excel_path = output_dir / "fitness_sorted_ranks.xlsx"
        try:
            with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
                for metric in fitness_metrics:
                    if metric in self.results_df.columns:
                        sorted_df = self.results_df.sort_values(by=metric, ascending=False)
                        sorted_df.to_excel(writer, sheet_name=metric, index=False)
            print(f"已将排序结果保存至单张 Excel 表的不同 Sheet: {excel_path.name}")
        except Exception as e:
            print(f"保存 Excel 排序文件出错: {e}")
            
        # 删除原有的旧排序 CSV 文件以减少冗余
        for metric in fitness_metrics:
            old_csv_path = output_dir / f"{metric}.csv"
            if old_csv_path.exists():
                try:
                    old_csv_path.unlink()
                    print(f"已删除旧 of 排序 CSV 文件: {old_csv_path.name}")
                except Exception as e:
                    print(f"删除旧文件 {old_csv_path.name} 失败: {e}")
        
        # 保存汇总统计
        summary = self.generate_summary_statistics()
        with open(output_dir / "summary_statistics.txt", 'w', encoding='utf-8') as f:
            f.write("胁迫耐受性分析汇总报告（基于绝对适应性）\n")
            f.write("=" * 50 + "\n\n")
            f.write(f"总基因数: {summary['total_genes']}\n")
            f.write(f"胁迫耐受性基因数: {len(tolerant_genes)} ({len(tolerant_genes)/summary['total_genes']*100:.2f}%)\n\n")
            
            f.write("绝对适应性 (最终OD) 统计:\n")
            f.write(str(summary['absolute_fitness_od_stats']) + "\n\n")
            
            f.write("绝对适应性 (AUC) 统计:\n")
            f.write(str(summary['absolute_fitness_auc_stats']) + "\n\n")
            
            f.write("综合绝对适应性统计:\n")
            f.write(str(summary['comprehensive_af_stats']) + "\n\n")
            
            f.write("胁迫耐受性评分统计:\n")
            f.write(str(summary['tolerance_score_stats']) + "\n\n")
            
            f.write(f"胁迫耐受性基因数量: {len(tolerant_genes)}\n")
            f.write(f"胁迫耐受性基因比例: {len(tolerant_genes)/summary['total_genes']*100:.2f}%\n")
        
        self.plot_tolerance_distribution(output_dir, af_threshold_stress, comprehensive_af_threshold_stress)
        
        print("结果保存完成!")
        return tolerant_genes

def main():
    import argparse
    parser = argparse.ArgumentParser(description='处理高通量生长曲线数据 (双重复绝对适应性)')
    parser.add_argument('--input_dir', type=str, required=True,
                        help='输入数据目录(02.cleaned_data)')
    parser.add_argument('--output_dir', type=str, required=True,
                        help='输出数据目录(03.stress_tolerance_analysis)')
    parser.add_argument('--rf_threshold_stress', dest='af_threshold_stress', type=float, default=1.05,
                        help='绝对适应性(OD)阈值,默认1.05')
    parser.add_argument('--comprehensive_rf_threshold_stress', dest='comprehensive_af_threshold_stress', type=float, default=1.05,
                        help='综合绝对适应性阈值,默认1.05')
    # 额外保留无用的参数，保证bash脚本调用时的兼容性
    parser.add_argument('--rf_threshold_nonstress', type=float, default=0.95)
    parser.add_argument('--comprehensive_rf_threshold_nonstress', type=float, default=0.95)
    
    parser.add_argument('--time_max', type=float, default=None,
                        help='最大计算时间（小时），默认使用全部数据')
    args = parser.parse_args()

    analyzer = StressToleranceAnalyzer(
        args.input_dir,
        args.af_threshold_stress,
        args.comprehensive_af_threshold_stress
    )
    
    analyzer.load_data(time_max_h=args.time_max)
    analyzer.analyze_gene_performance()
    tolerant_genes = analyzer.save_results(
        args.output_dir,
        args.af_threshold_stress,
        args.comprehensive_af_threshold_stress
    )
    
    print("\n" + "="*60)
    print("前10个最佳胁迫耐受性基因:")
    print("="*60)
    
    if len(tolerant_genes) > 0:
        top_genes = tolerant_genes.head(10)
        for i, (_, gene_data) in enumerate(top_genes.iterrows(), 1):
            print(f"{i:2d}. {gene_data['gene']}")
            print(f"    综合绝对适应性评分: {gene_data['tolerance_score']:.2f}")
            print(f"    综合绝对适应性 (comprehensive_af): {gene_data['comprehensive_af']:.3f}")
            print(f"    绝对适应性(OD): {gene_data['absolute_fitness_od']:.3f}")
            print(f"    胁迫条件最终OD: {gene_data['mut_stress_final_od']:.3f}")
            print()
    else:
        print("未找到符合条件的胁迫耐受性基因，建议调整筛选阈值")
    
    print(f"详细结果已保存到: {args.output_dir}")

if __name__ == "__main__":
    main()