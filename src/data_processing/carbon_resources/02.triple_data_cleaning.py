#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
数据清理脚本 (三重复)
清理Carbon Resources胁迫耐受性分析中的异常数据 (对应 01.triple_pp_rawdata.py 输出)

清理规则：
1. 删除plate-gene-mapping.xlsx中available=0基因
2. 对于所有文件: 先计算三个生物学重复的平均OD,作为该基因的OD值
3. 删除平均OD或最大OD小于某一个阈值的基因，如OD<1
4. 对于GOE文件: 删除异常基因所在列
5. 对于Control文件: 只计算平均值，不删除基因列
"""

import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

class DataCleaner:
    def __init__(self, data_dir, output_dir, mapping_file):
        """初始化数据清理器"""
        self.data_dir = Path(data_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # 数据文件路径
        self.file_paths = {
            f'mutant_stress': self.data_dir / f"mutant_stress_OD.csv", 
            f'ctrl_stress': self.data_dir / f"Ctrol_stress_OD.csv"
        }
        
        # 基因映射文件
        self.mapping_file = mapping_file
        self.genes_to_remove = set()
        
    def load_gene_mapping(self):
        """加载基因映射文件，识别available=False的基因"""
        print("加载基因映射文件...")
        
        try:
            mapping_df = pd.read_excel(self.mapping_file)
            print(f"基因映射文件列名: {mapping_df.columns.tolist()}")
            print(f"基因映射文件形状: {mapping_df.shape}")
            
            # 查找available列
            available_col = None
            for col in mapping_df.columns:
                if 'available' in col.lower() or 'avail' in col.lower() or 'avalible' in col.lower():
                    available_col = col
                    break
            
            if available_col is None:
                print("未找到available列")
                return set()
            
            print(f"找到available列: {available_col}")
            
            # 查找基因ID列
            gene_col = None
            for col in mapping_df.columns:
                if 'gene' in col.lower():
                    gene_col = col
                    break
            
            if gene_col is None:
                for col in mapping_df.columns:
                    if 'id' in col.lower():
                        gene_col = col
                        break
            
            if gene_col is None:
                gene_col = mapping_df.columns[0]
            
            print(f"使用基因ID列: {gene_col}")
            
            # 筛选available=0的基因
            unavailable_mask = mapping_df[available_col] == 0
            unavailable_genes = mapping_df[unavailable_mask][gene_col].tolist()
            
            unavailable_genes = list(set([str(gene).strip() for gene in unavailable_genes if pd.notna(gene)]))
            
            print(f"找到 {len(unavailable_genes)} 个不可用基因")
            return set(unavailable_genes)
            
        except Exception as e:
            print(f"读取基因映射文件时出错: {e}")
            return set()
    
    def load_od_data(self):
        """加载OD数据文件"""
        print("加载OD数据文件...")
        self.od_data = {}
        
        for name, file_path in self.file_paths.items():
            if file_path.exists():
                df = pd.read_csv(file_path, index_col=0)
                self.od_data[name] = df
                print(f"{name}: {df.shape}")
            else:
                print(f"文件不存在: {file_path}")
    
    def calculate_replicate_averages(self):
        """计算所有文件中生物学重复的平均值，并输出突变组的重复间 CV"""
        print("计算生物学重复的平均值...")
        self.replicate_cv = {}
        
        for file_key in self.od_data.keys():
            print(f"\n处理 {file_key}:")
            df = self.od_data[file_key]
            columns = df.columns.tolist()
            
            if file_key in ['mutant_stress']:
                # Mutant文件：标准格式 xxxx-1, xxxx-2, xxxx-3...
                gene_groups = {}
                for col in columns:
                    if '-' in col:
                        gene_name = col.rsplit('-', 1)[0]
                        if gene_name not in gene_groups:
                            gene_groups[gene_name] = []
                        gene_groups[gene_name].append(col)
                
                print(f"  发现 {len(gene_groups)} 个基因")
                
                # 动态计算期望的重复数
                expected_reps = max(len(cols) for cols in gene_groups.values()) if gene_groups else 2
                print(f"  检测到突变组期望重复数: {expected_reps}")
                
                averaged_data = pd.DataFrame(index=df.index)
                cv_rows = {}  # gene -> mean_CV
                
                for gene_name, replicate_cols in gene_groups.items():
                    rep_df = df[replicate_cols]
                    avg_values = rep_df.mean(axis=1)
                    averaged_data[gene_name] = avg_values
                    
                    if len(replicate_cols) < expected_reps:
                        print(f"  警告: 基因 {gene_name} 的重复数不足 {expected_reps} 个: {replicate_cols}")
                    
                    # 计算 CV = std/mean
                    std_ts = rep_df.std(axis=1)
                    mean_ts = rep_df.mean(axis=1).replace(0, np.nan)
                    cv_ts = (std_ts / mean_ts.abs()).replace([np.inf, -np.inf], np.nan)
                    cv_rows[gene_name] = cv_ts.mean()
                
                self.od_data[file_key] = averaged_data
                self.replicate_cv[file_key] = pd.Series(cv_rows, name='mean_CV')
            
            elif file_key in ['ctrl_stress']:
                # Control文件: 自动检测所有以 'ctrol' 开头并以 '-' 结尾的重复组前缀，如 ctrol1-, ctrol2-, ctrol3- 等
                import re
                prefixes = set()
                for col in columns:
                    match = re.match(r'^(ctrol\d+-)', col)
                    if match:
                        prefixes.add(match.group(1))
                prefixes = sorted(list(prefixes))
                
                if not prefixes:
                    prefixes = ['ctrol1-', 'ctrol2-']
                
                replicate_groups = {pfx: [] for pfx in prefixes}
                for col in columns:
                    for prefix in prefixes:
                        if col.startswith(prefix):
                            replicate_groups[prefix].append(col)
                            break
                
                group_sizes_str = ", ".join([f"{pfx}({len(replicate_groups[pfx])})" for pfx in prefixes])
                print(f"  自动检测到对照组重复前缀: {prefixes}")
                print(f"  发现对照组重复组: {group_sizes_str}")
                
                averaged_data = pd.DataFrame(index=df.index)
                max_cols = max(len(cols) for cols in replicate_groups.values())
                
                for i in range(max_cols):
                    replicate_cols = [
                        replicate_groups[pfx][i]
                        for pfx in prefixes
                        if i < len(replicate_groups[pfx])
                    ]
                    if len(replicate_cols) < len(prefixes):
                        print(f"  警告: 位置 {i} 只有 {len(replicate_cols)} 个重复，小于期望 of {len(prefixes)} 个重复，跳过")
                        continue
                    avg_values = df[replicate_cols].mean(axis=1)
                    col_name = replicate_groups[prefixes[0]][i].replace(prefixes[0], '')
                    averaged_data[col_name] = avg_values
                
                self.od_data[file_key] = averaged_data
            
            n_orig = len(columns)
            n_avg  = len(self.od_data[file_key].columns)
            print(f"  原始列数: {n_orig}  →  平均后列数: {n_avg}")
    
    def identify_low_od_genes(self, threshold=1.0):
        """
        识别在突变组中平均OD或最大OD小于 threshold 的基因。
        """
        print(f"识别突变组中平均OD或最大OD < {threshold} 的基因...")
        low_od_genes = set()
        
        for condition_name in ['mutant_stress']:
            if condition_name not in self.od_data:
                continue
            data = self.od_data[condition_name]
            print(f"\n  分析 {condition_name}:")

            avg_od = data.mean(axis=0)
            max_od = data.max(axis=0)

            low_avg = avg_od[avg_od < threshold].index.tolist()
            low_max = max_od[max_od < threshold].index.tolist()
            cond_low = set(low_avg + low_max)
            low_od_genes.update(cond_low)

            print(f"    平均OD < {threshold}: {len(low_avg)} 个基因")
            print(f"    最大OD < {threshold}: {len(low_max)} 个基因")
            print(f"    该条件下合计: {len(cond_low)} 个")

        print(f"\n突变组低OD基因总数: {len(low_od_genes)}")
        return low_od_genes

    def clean_goe_files(self, genes_to_remove):
        """清理GOE文件，直接删除整列"""
        print("清理GOE文件...")
        goe_files = ['mutant_stress']
        
        for file_key in goe_files:
            if file_key in self.od_data:
                original_data = self.od_data[file_key].copy()
                cols_to_remove = [col for col in original_data.columns if col in genes_to_remove]
                cleaned_data = original_data.drop(columns=cols_to_remove)
                
                print(f"{file_key}:")
                print(f"  原始基因数: {len(original_data.columns)}")
                print(f"  删除基因数: {len(cols_to_remove)}")
                print(f"  剩余基因数: {len(cleaned_data.columns)}")
                
                output_file = self.output_dir / f"{self.file_paths[file_key].name.replace('.csv', '_cleaned.csv')}"
                cleaned_data.to_csv(output_file)
                print(f"  保存到: {output_file}")
    
    def clean_control_files(self):
        """处理control文件，保存两个生物学重复的平均值"""
        print("处理Control文件...")
        control_files = ['ctrl_stress']
        
        for file_key in control_files:
            if file_key in self.od_data:
                print(f"\n处理 {file_key}:")
                averaged_data = self.od_data[file_key]
                output_file = self.output_dir / f"{self.file_paths[file_key].name.replace('.csv', '_cleaned.csv')}"
                averaged_data.to_csv(output_file)
                print(f"  列数: {len(averaged_data.columns)}")
                print(f"  保存到: {output_file}")
            else:
                print(f"警告: {file_key} 数据未加载")
    
    def save_replicate_cv(self):
        """保存重复间 CV 报告。"""
        if not hasattr(self, 'replicate_cv') or not self.replicate_cv:
            return
        cv_df = pd.DataFrame(self.replicate_cv).rename(
            columns={'mutant_stress': 'CV_stress'})
        cv_file = self.output_dir / 'replicate_cv.csv'
        cv_df.to_csv(cv_file)
        print(f"\n重复间 CV 文件已保存: {cv_file}")
        
        high_cv_thresh = 0.3
        for col in cv_df.columns:
            high = cv_df[cv_df[col] > high_cv_thresh][col]
            if not high.empty:
                print(f"  警告: {col} 中 {len(high)} 个基因的平均 CV > {high_cv_thresh:.0%}，建议检查实验重复性")

    def generate_cleaning_report(self, unavailable_genes, low_od_genes, total_genes_to_remove):
        """生成清理报告"""
        report_file = self.output_dir / "data_cleaning_report.txt"
        
        with open(report_file, 'w', encoding='utf-8') as f:
            f.write("数据清理报告\n")
            f.write("=" * 50 + "\n\n")
            
            f.write("清理规则:\n")
            f.write("1. 删除plate-gene-mapping.xlsx中available=0的基因\n")
            f.write("2. 对所有文件计算生物学重复的平均值\n")
            f.write("3. 删除突变组中在胁迫条件下平均OD或最大OD小于阈值的基因\n")
            f.write("4. GOE文件删除异常基因列，Control文件保留所有基因\n\n")
            
            f.write("清理结果:\n")
            f.write(f"不可用基因数量: {len(unavailable_genes)}\n")
            f.write(f"低OD基因数量: {len(low_od_genes)}\n")
            f.write(f"总删除基因数量: {len(total_genes_to_remove)}\n\n")
            
            if len(unavailable_genes) > 0:
                f.write("不可用基因列表:\n")
                for gene in sorted(unavailable_genes):
                    f.write(f"  {gene}\n")
                f.write("\n")
            
            if len(low_od_genes) > 0:
                f.write("低OD基因列表（前50个）:\n")
                for gene in sorted(list(low_od_genes)[:50]):
                    f.write(f"  {gene}\n")
                f.write("\n")
            
            f.write("文件处理情况:\n")
            for name, file_path in self.file_paths.items():
                if name in self.od_data:
                    final_cols = len(self.od_data[name].columns)
                    f.write(f"{file_path.name}: 最终基因数/列数 {final_cols}\n")
        
        print(f"清理报告保存到: {report_file}")
    
    def run_cleaning(self, threshold):
        """执行完整的数据清理流程"""
        print("开始数据清理流程...")
        
        unavailable_genes = self.load_gene_mapping()
        self.load_od_data()
        self.calculate_replicate_averages()
        low_od_genes = self.identify_low_od_genes(threshold)
        total_genes_to_remove = unavailable_genes | low_od_genes
        
        print(f"\n总计需要删除的基因数量: {len(total_genes_to_remove)}")
        
        self.clean_goe_files(total_genes_to_remove)
        self.clean_control_files()
        self.generate_cleaning_report(unavailable_genes, low_od_genes, total_genes_to_remove)
        self.save_replicate_cv()
        
        print("\n数据清理完成!")
        return total_genes_to_remove

def main():
    import argparse
    parser = argparse.ArgumentParser(description='处理高通量生长曲线数据 (三重复 Carbon Resources)')
    parser.add_argument('--input_dir', type=str, required=True,
                        help='输入数据目录(01.ppraw_data)')
    parser.add_argument('--output_dir', type=str, required=True,
                        help='输出数据目录(02.cleaned_data)')
    parser.add_argument('--mapping_file', type=str, required=True,
                        help='基因映射文件路径')
    parser.add_argument('--threshold', type=float, required=True,
                        help='处理的OD值阈值，如: 1')
    args = parser.parse_args()
    
    cleaner = DataCleaner(args.input_dir, args.output_dir, args.mapping_file)
    
    try:
        removed_genes = cleaner.run_cleaning(args.threshold)
        print(f"\n清理完成!")
        print(f"删除了 {len(removed_genes)} 个异常基因（仅从GOE文件中删除）")
        print(f"清理后的数据保存在: {args.output_dir}")
    except Exception as e:
        print(f"数据清理过程中出现错误: {e}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    main()