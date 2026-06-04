# -*- coding: utf-8 -*-
"""
突变菌株胁迫条件，数据处理脚本，三重复
处理突变菌株【基因过表达/TF失活/其他突变菌株】和正常对照菌株在胁迫条件下的实验数据处理,生成两个CSV文件。
"""

import pandas as pd
import numpy as np
import os
from pathlib import Path

def load_plate_gene_mapping(mapping_file):
    """加载plate-gene映射关系"""
    df = pd.read_excel(mapping_file)
    position_to_gene = {}
    for _, row in df.iterrows():
        position = str(row['location']).strip()
        gene = str(row['gene']).strip()
        position_to_gene[position] = gene
    return position_to_gene, df

def extract_gene_data_from_mtp(df_mtp, position_to_gene, plate_num, mtp_type):
    """从单个MTP sheet中提取基因数据，每个基因有三个重复"""
    if df_mtp.shape[1] < 2:
        print(f"警告: {mtp_type} sheet 列数不足，跳过处理")
        return {}, df_mtp.iloc[:, 0].dropna() if df_mtp.shape[1] > 0 else []
    
    # 获取时间列 (第二列)
    time_col = df_mtp.iloc[:, 1].dropna()
    max_rows = len(time_col)
    
    gene_stress_data = {}
    mtp_clean = mtp_type.split('(')[0].strip()
    
    if mtp_clean in ['MTP1', 'MTP2', 'MTP3']:
        mtp_num = int(mtp_clean[-1])  # 1, 2 or 3
        # MTP1: cols 1-4 (col_offset = 0)
        # MTP2: cols 5-8 (col_offset = 4)
        # MTP3: cols 9-12 (col_offset = 8)
        col_offset = (mtp_num - 1) * 4
        
        # 处理A-G行的基因数据
        for row_letter in ['A', 'B', 'C', 'D', 'E', 'F', 'G']:
            for col_idx in range(4):  # 每个MTP处理4列
                original_col = col_idx + 1 + col_offset  # 计算原始列号
                original_pos = f"{int(plate_num)}{row_letter}{original_col}"
                
                if original_pos in position_to_gene:
                    gene = position_to_gene[original_pos]
                    
                    # 每个基因有三个重复 (A1/A2/A3, A4/A5/A6, A7/A8/A9, A10/A11/A12)
                    for rep in range(3):
                        col_name = f"{row_letter}{col_idx * 3 + rep + 1}"
                        if col_name in df_mtp.columns:
                            col_data = df_mtp[col_name].dropna()
                            if len(col_data) > max_rows:
                                col_data = col_data.iloc[:max_rows]
                            elif len(col_data) < max_rows:
                                last_val = col_data.iloc[-1] if len(col_data) > 0 else 0
                                padding = [last_val] * (max_rows - len(col_data))
                                col_data = pd.concat([col_data, pd.Series(padding)])
                            gene_rep_name = f"{gene}-{rep + 1}"
                            gene_stress_data[gene_rep_name] = col_data.values
                            
    elif mtp_clean in ['MTP4']:
        # MTP4处理原始plate的H行
        row_letters = ['A', 'B', 'C', 'D', 'E', 'F']
        for row_idx, row_letter in enumerate(row_letters):
            h_col_1 = row_idx + 1   # H1-H6
            h_col_2 = row_idx + 7   # H7-H12
            
            # 处理 h_col_1 (A1/A2/A3, B1/B2/B3, ...)
            pos_1 = f"{int(plate_num)}H{h_col_1}"
            if pos_1 in position_to_gene:
                gene = position_to_gene[pos_1]
                for rep in range(3):
                    col_name = f"{row_letter}{rep + 1}"
                    if col_name in df_mtp.columns:
                        col_data = df_mtp[col_name].dropna()
                        if len(col_data) > max_rows:
                            col_data = col_data.iloc[:max_rows]
                        elif len(col_data) < max_rows:
                            last_val = col_data.iloc[-1] if len(col_data) > 0 else 0
                            padding = [last_val] * (max_rows - len(col_data))
                            col_data = pd.concat([col_data, pd.Series(padding)])
                        gene_rep_name = f"{gene}-{rep + 1}"
                        gene_stress_data[gene_rep_name] = col_data.values
                        
            # 处理 h_col_2 (A4/A5/A6, B4/B5/B6, ...)
            pos_2 = f"{int(plate_num)}H{h_col_2}"
            if pos_2 in position_to_gene:
                gene = position_to_gene[pos_2]
                for rep in range(3):
                    col_name = f"{row_letter}{rep + 4}"
                    if col_name in df_mtp.columns:
                        col_data = df_mtp[col_name].dropna()
                        if len(col_data) > max_rows:
                            col_data = col_data.iloc[:max_rows]
                        elif len(col_data) < max_rows:
                            last_val = col_data.iloc[-1] if len(col_data) > 0 else 0
                            padding = [last_val] * (max_rows - len(col_data))
                            col_data = pd.concat([col_data, pd.Series(padding)])
                        gene_rep_name = f"{gene}-{rep + 1}"
                        gene_stress_data[gene_rep_name] = col_data.values
                        
    return gene_stress_data, time_col

def extract_control_data_from_mtp(df_mtp, mtp_type, gene_mapping_df=None, plate_num=None):
    """从MTP中提取对照组数据，每个MTP有3个重复 (H1, H2, H3)"""
    if df_mtp.shape[1] < 2:
        print(f"警告: {mtp_type} sheet 列数不足，跳过对照组处理")
        return {}, df_mtp.iloc[:, 0].dropna() if df_mtp.shape[1] > 0 else []
    
    time_col = df_mtp.iloc[:, 1].dropna()
    max_rows = len(time_col)
    
    control_stress_data = {}
    
    def get_target_genes_for_mtp(mtp_type, gene_mapping_df, plate_num):
        if gene_mapping_df is None:
            return []
        
        import re
        def parse_location(location):
            match = re.match(r'(\d+)([A-H])(\d+)', str(location))
            if match:
                return int(match.group(1)), match.group(2), int(match.group(3))
            return None, None, None
        
        gene_mapping_copy = gene_mapping_df.copy()
        gene_mapping_copy[['plate', 'row', 'col']] = gene_mapping_copy['location'].apply(parse_location).apply(pd.Series)
        
        plate_id = int(plate_num)
        current_plate_data = gene_mapping_copy[gene_mapping_copy['plate'] == plate_id]
        
        mtp_clean = mtp_type.split('(')[0].strip()
        try:
            mtp_num = int(re.search(r'\d+', mtp_clean).group(0))
        except:
            mtp_num = 1
            
        target_genes = []
        if mtp_num == 1:
            target_cols = list(range(1, 5))
            for row in ['A', 'B', 'C', 'D', 'E', 'F', 'G']:
                for col in target_cols:
                    gene_data = current_plate_data[(current_plate_data['row'] == row) & (current_plate_data['col'] == col)]
                    if not gene_data.empty:
                        target_genes.extend(gene_data['gene'].tolist())
        elif mtp_num == 2:
            target_cols = list(range(5, 9))
            for row in ['A', 'B', 'C', 'D', 'E', 'F', 'G']:
                for col in target_cols:
                    gene_data = current_plate_data[(current_plate_data['row'] == row) & (current_plate_data['col'] == col)]
                    if not gene_data.empty:
                        target_genes.extend(gene_data['gene'].tolist())
        elif mtp_num == 3:
            target_cols = list(range(9, 13))
            for row in ['A', 'B', 'C', 'D', 'E', 'F', 'G']:
                for col in target_cols:
                    gene_data = current_plate_data[(current_plate_data['row'] == row) & (current_plate_data['col'] == col)]
                    if not gene_data.empty:
                        target_genes.extend(gene_data['gene'].tolist())
        else: # mtp_num == 4
            for col_idx in range(12):
                gene_data = current_plate_data[(current_plate_data['row'] == 'H') & (current_plate_data['col'] == col_idx + 1)]
                if not gene_data.empty:
                    target_genes.extend(gene_data['gene'].tolist())
                    
        return target_genes

    target_genes = get_target_genes_for_mtp(mtp_type, gene_mapping_df, plate_num)
    gene_list = ';'.join(target_genes) if target_genes else "NoGenes"
    
    # 提取对照组数据：H1, H2, H3
    for rep in range(3):
        col_name = f"H{rep + 1}"
        if col_name in df_mtp.columns:
            col_data = df_mtp[col_name].dropna()
            if len(col_data) > max_rows:
                col_data = col_data.iloc[:max_rows]
            elif len(col_data) < max_rows:
                last_val = col_data.iloc[-1] if len(col_data) > 0 else 0
                padding = [last_val] * (max_rows - len(col_data))
                col_data = pd.concat([col_data, pd.Series(padding)])
            
            output_col_name = f"ctrol{rep + 1}-{gene_list}"
            control_stress_data[output_col_name] = col_data.values
            print(f"    提取对照: {col_name} -> {output_col_name[:50]}...")
            
    return control_stress_data, time_col

def process_single_plate(file_path, position_to_gene, plate_num, gene_mapping_df=None):
    """处理单个plate文件"""
    print(f"处理文件: {file_path}")
    
    try:
        excel_file = pd.ExcelFile(file_path)
        sheet_names = excel_file.sheet_names
        print(f"发现sheets: {sheet_names}")
    except Exception as e:
        print(f"读取文件失败: {e}")
        return {}, {}, None
    
    all_gene_stress = {}
    all_control_stress = {}
    time_column = None
    
    mtp_ranges = {
        1: '(1-4)',
        2: '(5-8)', 
        3: '(9-12)',
        4: '(last'
    }
    
    for mtp_num in range(1, 5):
        mtp_name = f'MTP{mtp_num}'
        target_range = mtp_ranges[mtp_num]
        
        actual_sheet_name = None
        for s in sheet_names:
            if target_range in s:
                actual_sheet_name = s
                break
        
        if actual_sheet_name:
            try:
                df_mtp = pd.read_excel(file_path, sheet_name=actual_sheet_name, header=0)
                print(f"处理 {actual_sheet_name} (作为 {mtp_name}), 形状: {df_mtp.shape}")
                
                gene_stress, time_col = extract_gene_data_from_mtp(
                    df_mtp, position_to_gene, plate_num, mtp_name
                )
                
                control_stress, _ = extract_control_data_from_mtp(
                    df_mtp, mtp_name, gene_mapping_df, plate_num
                )
                
                all_gene_stress.update(gene_stress)
                all_control_stress.update(control_stress)
                
                if time_column is None and len(time_col) > 0:
                    time_column = time_col
                    
            except Exception as e:
                print(f"处理 {actual_sheet_name} 时出错: {e}")
                import traceback
                traceback.print_exc()
        else:
            print(f"未找到sheet包含: {target_range}")
            
    return all_gene_stress, all_control_stress, time_column

def main():
    import argparse
    parser = argparse.ArgumentParser(description='处理高通量生长曲线数据 (三重复)')
    parser.add_argument('--rawdata_dir', type=str, required=True,
                        help='原始实验数据目录')
    parser.add_argument('--plate_file', type=str, required=True,
                        help='实验对应关系文件')
    parser.add_argument('--result_dir', type=str, required=True,
                        help='处理后的结果目录')
    parser.add_argument('--c1_label', type=str, default='stress',
                        help='条件标签 (默认为 stress)')
    parser.add_argument('--c2_label', type=str, default='nonstress',
                        help='无用，仅作兼容')
    args = parser.parse_args()
    
    rawdata_dir = Path(args.rawdata_dir)
    plate_file_path = Path(args.plate_file)
    result_dir = Path(args.result_dir)
    
    result_dir.mkdir(parents=True, exist_ok=True)
    
    if not plate_file_path.exists():
        print(f"错误: 找不到 mapping 文件 {plate_file_path}")
        return
 
    position_to_gene, gene_mapping_df = load_plate_gene_mapping(plate_file_path)
    print(f"加载了 {len(position_to_gene)} 个基因映射关系")
    
    all_gene_stress_data = {}
    all_control_stress_data = {}
    time_points = None
    
    xlsx_files = sorted(list(rawdata_dir.glob('*.xlsx')))
    xlsx_files = [f for f in xlsx_files if "mapping" not in f.name.lower()]
    
    if not xlsx_files:
        print(f"警告: 在 {rawdata_dir} 未找到数据文件")
        return

    print(f"找到 {len(xlsx_files)} 个数据文件: {[f.name for f in xlsx_files]}")
    
    for plate_file in xlsx_files:
        try:
            import re
            digit_match = re.search(r'\d+', plate_file.name)
            if digit_match:
                plate_num = int(digit_match.group(0))
            else:
                plate_prefix = plate_file.name.split('-')[0]
                plate_num = int(plate_prefix)
        except ValueError:
            print(f"警告: 无法从文件名 {plate_file.name} 提取 plate 编号，跳过处理")
            continue
            
        gene_stress, control_stress, times = process_single_plate(
            plate_file, position_to_gene, plate_num, gene_mapping_df)
        
        all_gene_stress_data.update(gene_stress)
        all_control_stress_data.update(control_stress)
        
        if time_points is None:
            time_points = times
            
        print(f"从 {plate_file.name} 提取了 {len(gene_stress)} 个基因数据")
    
    print("生成CSV文件...")
    print(f"总共收集到: 基因 {len(all_gene_stress_data)}, 对照 {len(all_control_stress_data)}")
    
    if all_gene_stress_data:
        df_gene_stress = pd.DataFrame(all_gene_stress_data, index=time_points)
        filename = f"mutant_{args.c1_label}_OD.csv"
        df_gene_stress.to_csv(result_dir / filename)
        print(f"生成 {filename}: {df_gene_stress.shape}")
        
    if all_control_stress_data:
        df_control_stress = pd.DataFrame(all_control_stress_data, index=time_points)
        filename = f"Ctrol_{args.c1_label}_OD.csv"
        df_control_stress.to_csv(result_dir / filename)
        print(f"生成 {filename}: {df_control_stress.shape}")

if __name__ == "__main__":
    main()
