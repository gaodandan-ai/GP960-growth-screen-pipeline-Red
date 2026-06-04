# -*- coding: utf-8 -*-
"""
突变菌株胁迫条件，数据处理脚本，两个平行
处理突变菌株【基因过表达/TF失活/其他突变菌株】和正常对照菌株在两种条件conditon1和condition2【胁迫条件和正常条件下】的实验数据处理,生成四个CSV文件:

输入：
1. 原始实验数据文件夹，包含plate文件（Excel格式）
2. plate-gene映射文件（Excel格式）
3. 输出结果文件夹路径
4. condition1标签（例如: stress 或 nonstress）
5. condition2标签（例如: stress 或 nonstress）

输出：
1. mutant_{c1_label}_OD.csv - 突变菌株condition1条件下的OD数据
2. mutant_{c2_label}_OD.csv - 突变菌株condition2条件下的OD数据  
3. Ctrol_{c1_label}_OD.csv - 空质粒对照condition1条件下的OD数据
4. Ctrol_{c2_label}_OD.csv - 空质粒对照condition2条件下的OD数据



实验设计：
- 一共有34个plate.用于3000多个基因菌液的种子液培养。
- 每个原始plate通过5个MTP实现:MTP1(1-3), MTP2(4-6), MTP3(7-9), MTP4(10-12),MTP5(last)
- MTP1: 原始plate A-G 1-3列 -> A-G行1-6列(condition1),其中1-2列为原始plate中第1列的的两个重复,3-4列为原始plate中第2列的两个重复,5-6列为原始plate中第3列的两个重复; 
                             A-G行7-12列(condition2),其中7-8列为原始plate中第1列的的两个重复,9-10列为原始plate中第2列的两个重复,11-12列为原始plate中第3列的两个重复.
- MTP2: 原始plate A-G 4-6列 -> A-G行1-6列(condition1),其中1-2列为原始plate中第4列的的两个重复,3-4列为原始plate中第5列的两个重复,5-6列为原始plate中第6列的两个重复; 
                             A-G行7-12列(condition2),其中7-8列为原始plate中第4列的的两个重复,9-10列为原始plate中第5列的两个重复,11-12列为原始plate中第6列的两个重复.
- MTP3: 原始plate A-G 7-9列 -> A-G行1-6列(condition1),其中1-2列为原始plate中第7列的的两个重复,3-4列为原始plate中第8列的两个重复,5-6列为原始plate中第9列的两个重复; 
                             A-G行7-12列(condition2),其中7-8列为原始plate中第7列的的两个重复,9-10列为原始plate中第8列的两个重复,11-12列为原始plate中第9列的两个重复.
- MTP4: 原始plate A-G 10-12列 -> A-G行1-6列(condition1),其中1-2列为原始plate中第10列的的两个重复,3-4列为原始plate中第11列的两个重复,5-6列为原始plate中第12列的两个重复; 
                             A-G行7-12列(condition2),其中7-8列为原始plate中第10列的的两个重复,9-10列为原始plate中第11列的两个重复,11-12列为原始plate中第12列的两个重复.
- MTP5: 
        Noncondition2                           
        H1->A1,A2
        H2->B1,B2
        H3->C1,C2
        H4->D1,D2
        H5->E1,E2
        H6->F1,F2
        H7->A3,A4
        H8->B3,B4
        H9->C3,C4
        H10->D3,D4
        H11->E3,E4
        H12->F3,F4
        condition2 
        H1->A7,A8
        H2->B7,B8
        H3->C7,C8
        H4->D7,D8
        H5->E7,E8
        H6->F7,F8
        H7->A9,A10
        H8->B9,B10
        H9->C9,C10
        H10->D9,D10
        H11->E9,E10
        H12->F9,F10


对照组设计逻辑：
- 每个原始plate通过5个MTP实现:MTP1(1-3), MTP2(4-6), MTP3(7-9), MTP4(10-12),MTP5(last)
对于每个原始plate
原始plate A-G行1-3列 :condition1对照组是MTP1的H1-2,condition2对照组是MTP1的H7-8
原始plate A-G行4-6列 :condition1对照组是MTP2的H1-2,condition2对照组是MTP2的H7-8
原始plate A-G行7-9列 :condition1对照组是MTP3的H1-2,condition2对照组是MTP3的H7-8
原始plate A-G行10-12列 :condition1对照组是MTP4的H1-2,condition2对照组是MTP4的H7-8
原始plate H行1-12列 :condition1对照组是MTP5的H1-2,condition2对照组是MTP5的H7-8
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import matplotlib.pyplot as plt
import seaborn as sns
import openpyxl

def load_plate_gene_mapping(mapping_file):
    """加载plate-gene映射关系"""
    df = pd.read_excel(mapping_file)
    # 创建位置到基因的映射字典
    position_to_gene = {}
    for _, row in df.iterrows():
        position = row['location']
        gene = row['gene']
        position_to_gene[position] = gene
    return position_to_gene, df

def extract_gene_data_from_mtp(df_mtp, position_to_gene, plate_num, mtp_type):
    """从单个MTP sheet中提取基因数据，每个基因有两个重复"""
    # 检查DataFrame是否有足够的列
    if df_mtp.shape[1] < 2:
        print(f"警告: {mtp_type} sheet 列数不足，跳过处理")
        return {}, {}, df_mtp.iloc[:, 0].dropna() if df_mtp.shape[1] > 0 else []
    
    # 获取时间列
    time_col = df_mtp.iloc[:, 1].dropna()
    
    # 确保所有数据列都与时间列长度一致
    max_rows = len(time_col)
    
    gene_condition2_data = {}
    gene_condition1_data = {}
    
    if mtp_type in ['MTP1', 'MTP2', 'MTP3', 'MTP4']:
        # 计算原始plate中对应的列
        mtp_num = int(mtp_type[-1])  # 获取MTP编号
        col_offset = (mtp_num - 1) * 3
        
        # 处理A-G行的基因数据
        for row_idx, row_letter in enumerate(['A', 'B', 'C', 'D', 'E', 'F', 'G']):
            for col_triplet in range(3):
                # 原始plate中的位置
                original_col = col_triplet + 1 + col_offset
                original_pos = f"{int(plate_num)}{row_letter}{original_col}"
                
                if original_pos in position_to_gene:
                    gene = position_to_gene[original_pos]
                    
                    for rep in range(2):
                        condition1_col = f"{row_letter}{col_triplet * 2 + rep + 1}"
                        if condition1_col in df_mtp.columns:
                            condition1_data = df_mtp[condition1_col].dropna()
                            # 确保数据长度与时间列一致
                            if len(condition1_data) > max_rows:
                                condition1_data = condition1_data.iloc[:max_rows]
                            elif len(condition1_data) < max_rows:
                                # 如果数据长度不足，用最后一个值填充
                                last_val = condition1_data.iloc[-1] if len(condition1_data) > 0 else 0
                                padding = [last_val] * (max_rows - len(condition1_data))
                                condition1_data = pd.concat([condition1_data, pd.Series(padding)])
                            gene_rep_name = f"{gene}-{rep + 1}"
                            gene_condition1_data[gene_rep_name] = condition1_data.values
                    
                    for rep in range(2):
                        condition2_col = f"{row_letter}{col_triplet * 2 + rep + 7}"
                        if condition2_col in df_mtp.columns:
                            condition2_data = df_mtp[condition2_col].dropna()
                            # 确保数据长度与时间列一致
                            if len(condition2_data) > max_rows:
                                condition2_data = condition2_data.iloc[:max_rows]
                            elif len(condition2_data) < max_rows:
                                # 如果数据长度不足，用最后一个值填充
                                last_val = condition2_data.iloc[-1] if len(condition2_data) > 0 else 0
                                padding = [last_val] * (max_rows - len(condition2_data))
                                condition2_data = pd.concat([condition2_data, pd.Series(padding)])
                            gene_rep_name = f"{gene}-{rep + 1}"
                            gene_condition2_data[gene_rep_name] = condition2_data.values
    
    elif mtp_type == 'MTP5':
        for h_idx in range(12):
            original_pos = f"{int(plate_num)}H{h_idx + 1}"
            if original_pos not in position_to_gene:
                continue
            
            gene = position_to_gene[original_pos]
            group_idx = h_idx // 6
            row_letter = ['A', 'B', 'C', 'D', 'E', 'F'][h_idx % 6]
            
            base_c1 = 1 if group_idx == 0 else 3
            for rep in range(2):
                condition1_col = f"{row_letter}{base_c1 + rep}"
                if condition1_col in df_mtp.columns:
                    condition1_data = df_mtp[condition1_col].dropna()
                    if len(condition1_data) > max_rows:
                        condition1_data = condition1_data.iloc[:max_rows]
                    elif len(condition1_data) < max_rows:
                        # 如果数据长度不足，用最后一个值填充
                        last_val = condition1_data.iloc[-1] if len(condition1_data) > 0 else 0
                        padding = [last_val] * (max_rows - len(condition1_data))
                        condition1_data = pd.concat([condition1_data, pd.Series(padding)])
                    gene_rep_name = f"{gene}-{rep + 1}"
                    # MTP5 has physical condition swap: condition1_col is actually condition2 (nonstress)
                    gene_condition2_data[gene_rep_name] = condition1_data.values
            
            base_c2 = 7 if group_idx == 0 else 9
            for rep in range(2):
                condition2_col = f"{row_letter}{base_c2 + rep}"
                if condition2_col in df_mtp.columns:
                    condition2_data = df_mtp[condition2_col].dropna()
                    if len(condition2_data) > max_rows:
                        condition2_data = condition2_data.iloc[:max_rows]
                    elif len(condition2_data) < max_rows:
                        # 如果数据长度不足，用最后一个值填充
                        last_val = condition2_data.iloc[-1] if len(condition2_data) > 0 else 0
                        padding = [last_val] * (max_rows - len(condition2_data))
                        condition2_data = pd.concat([condition2_data, pd.Series(padding)])
                    gene_rep_name = f"{gene}-{rep + 1}"
                    # MTP5 has physical condition swap: condition2_col is actually condition1 (stress)
                    gene_condition1_data[gene_rep_name] = condition2_data.values
    
    return gene_condition2_data, gene_condition1_data, time_col

def extract_control_data_from_mtp(df_mtp, mtp_type, gene_mapping_df=None, plate_num=None):
    """从MTP中提取对照组数据
    
    对照组设计逻辑：
    - MTP1-4的对照逻辑：为A-G行的对应列基因提供对照
      H1-2对应condition1，H7-8对应condition2
    - MTP5的对照逻辑：为H行1-12列的基因提供对照
      H1-2对应condition1，H7-8对应condition2
    """
    # 检查DataFrame是否有足够的列
    if df_mtp.shape[1] < 2:
        print(f"警告: {mtp_type} sheet 列数不足，跳过对照组处理")
        return {}, {}, df_mtp.iloc[:, 0].dropna() if df_mtp.shape[1] > 0 else []
    
    # 获取时间列
    time_col = df_mtp.iloc[:, 1].dropna()
    # 确保所有数据列都与时间列长度一致
    max_rows = len(time_col)
    
    control_condition2_data = {}
    control_condition1_data = {}
    
    # 获取该MTP对应的目标基因列表
    def get_target_genes_for_mtp(mtp_type, gene_mapping_df, plate_num):
        """获取该MTP对应的目标基因列表"""
        if gene_mapping_df is None:
            return []
        
        # 解析位置信息
        import re
        def parse_location(location):
            match = re.match(r'(\d+)([A-H])(\d+)', location)
            if match:
                return int(match.group(1)), match.group(2), int(match.group(3))
            return None, None, None
        
        # 创建副本避免修改原始数据
        gene_mapping_copy = gene_mapping_df.copy()
        gene_mapping_copy[['plate', 'row', 'col']] = gene_mapping_copy['location'].apply(parse_location).apply(pd.Series)
        
        # 将plate_num转换为整数进行比较
        plate_id = int(plate_num)
        # 只获取当前plate的基因
        current_plate_data = gene_mapping_copy[gene_mapping_copy['plate'] == plate_id]
        
        mtp_num = int(mtp_type.replace('MTP', ''))
        target_genes = []
        
        if mtp_num <= 4:
            target_cols = [3 * mtp_num - 2, 3 * mtp_num - 1, 3 * mtp_num]
            
            for row in ['A', 'B', 'C', 'D', 'E', 'F', 'G']:
                for col in target_cols:
                    gene_data = current_plate_data[(current_plate_data['row'] == row) & (current_plate_data['col'] == col)]
                    if not gene_data.empty:
                        target_genes.extend(gene_data['gene'].tolist())
                        
        else:
            for col_idx in range(12):  # 1-12列
                gene_data = current_plate_data[(current_plate_data['row'] == 'H') & (current_plate_data['col'] == col_idx + 1)]
                if not gene_data.empty:
                    target_genes.extend(gene_data['gene'].tolist())
        
        return target_genes
    
    # 获取目标基因列表
    target_genes = get_target_genes_for_mtp(mtp_type, gene_mapping_df, plate_num)
    # 生成基因列表字符串（用分号分隔）
    gene_list = ';'.join(target_genes) if target_genes else "NoGenes"
    
    for rep in range(2):
        condition1_col = f"H{rep + 1}"
        if condition1_col in df_mtp.columns:
            condition1_data = df_mtp[condition1_col].dropna()
            # 确保数据长度与时间列一致
            if len(condition1_data) > max_rows:
                condition1_data = condition1_data.iloc[:max_rows]
            elif len(condition1_data) < max_rows:
                print(f"    警告: {condition1_col} 数据长度不足，用最后一个值填充")
                last_val = condition1_data.iloc[-1] if len(condition1_data) > 0 else 0
                padding = [last_val] * (max_rows - len(condition1_data))
                condition1_data = pd.concat([condition1_data, pd.Series(padding)])
            #
            col_name = f"ctrol{rep + 1}-{gene_list}"
            if mtp_type == 'MTP5':
                # MTP5 has physical condition swap: condition1_col is actually condition2 (nonstress)
                control_condition2_data[col_name] = condition1_data.values
                print(f"    提取 condition2 对照 (MTP5 swapped): {condition1_col} -> {col_name[:50]}...")
            else:
                control_condition1_data[col_name] = condition1_data.values
                print(f"    提取 condition1 对照: {condition1_col} -> {col_name[:50]}...")
        
        condition2_col = f"H{rep + 7}"
        if condition2_col in df_mtp.columns:
            condition2_data = df_mtp[condition2_col].dropna()
            # 确保数据长度与时间列一致
            if len(condition2_data) > max_rows:
                condition2_data = condition2_data.iloc[:max_rows]
            elif len(condition2_data) < max_rows:
                print(f"    警告: {condition2_col} 数据长度不足，用最后一个值填充")
                last_val = condition2_data.iloc[-1] if len(condition2_data) > 0 else 0
                padding = [last_val] * (max_rows - len(condition2_data))
                condition2_data = pd.concat([condition2_data, pd.Series(padding)])
            # 使用与pp_MSG.py一致的命名格式
            col_name = f"ctrol{rep + 1}-{gene_list}"
            if mtp_type == 'MTP5':
                # MTP5 has physical condition swap: condition2_col is actually condition1 (stress)
                control_condition1_data[col_name] = condition2_data.values
                print(f"    提取 condition1 对照 (MTP5 swapped): {condition2_col} -> {col_name[:50]}...")
            else:
                control_condition2_data[col_name] = condition2_data.values
                print(f"    提取 condition2 对照: {condition2_col} -> {col_name[:50]}...")
    
    return control_condition2_data, control_condition1_data, time_col

def process_single_plate(file_path, position_to_gene, plate_num, gene_mapping_df=None):
    """处理单个plate文件"""
    print(f"处理文件: {file_path}")
    
    # 读取Excel文件的所有sheet
    try:
        excel_file = pd.ExcelFile(file_path)
        sheet_names = excel_file.sheet_names
        print(f"发现sheets: {sheet_names}")
    except Exception as e:
        print(f"读取文件失败: {e}")
        return {}, {}, {}, {}, None
    
    all_gene_condition2 = {}
    all_gene_condition1 = {}
    all_control_condition2 = {}
    all_control_condition1 = {}
    time_column = None
    
    # 处理5个MTP
    mtp_mappings = {
        1: 'MTP1(1-3)',
        2: 'MTP2(4-6)', 
        3: 'MTP3(7-9)',
        4: 'MTP4(10-12)',
        5: 'MTP5(last)'
    }
    
    for mtp_num in range(1, 6):
        mtp_name = f'MTP{mtp_num}'
        actual_sheet_name = mtp_mappings[mtp_num]
        if actual_sheet_name in sheet_names:
            try:
                df_mtp = pd.read_excel(file_path, sheet_name=actual_sheet_name, header=0)
                print(f"处理 {actual_sheet_name}, 形状: {df_mtp.shape}")
                
                # 提取基因数据
                gene_condition2, gene_condition1, time_col = extract_gene_data_from_mtp(
                    df_mtp, position_to_gene, plate_num, mtp_name
                )
                
                # 提取对照组数据，传递基因映射数据和plate编号
                control_condition2, control_condition1, _ = extract_control_data_from_mtp(
                    df_mtp, mtp_name, gene_mapping_df, plate_num
                )
                
                # 合并数据
                all_gene_condition2.update(gene_condition2)
                all_gene_condition1.update(gene_condition1)
                all_control_condition2.update(control_condition2)
                all_control_condition1.update(control_condition1)
                
                # 保存时间列
                if time_column is None and len(time_col) > 0:
                    time_column = time_col
                    
            except Exception as e:
                print(f"处理 {actual_sheet_name} 时出错: {e}")
        else:
            print(f"未找到sheet: {actual_sheet_name}")
    
    return all_gene_condition2, all_gene_condition1, all_control_condition2, all_control_condition1, time_column

def process_experiment_directory(rawdata_dir, result_dir, xlsx_files, position_to_gene, gene_mapping_df, c1_label, c2_label):
    """处理单个实验目录下的所有文件并生成结果"""
    # 创建结果目录
    result_dir.mkdir(parents=True, exist_ok=True)
    
    # 初始化数据收集器
    all_gene_condition2_data = {}
    all_gene_condition1_data = {}
    all_control_condition2_data = {}
    all_control_condition1_data = {}
    time_points = None
    
    print(f"找到 {len(xlsx_files)} 个数据文件: {[f.name for f in xlsx_files]}")
    
    # 处理找到的每个文件
    for plate_file in xlsx_files:
        # 尝试从文件名提取 plate_num (支持以数字开头或包含数字的名称)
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
            
        gene_condition2, gene_condition1, control_condition2, control_condition1, times = process_single_plate(
            plate_file, position_to_gene, plate_num, gene_mapping_df)
        
        # 合并数据
        all_gene_condition2_data.update(gene_condition2)
        all_gene_condition1_data.update(gene_condition1)
        all_control_condition2_data.update(control_condition2)
        all_control_condition1_data.update(control_condition1)
        
        if time_points is None:
            time_points = times
            
        print(f"从 {plate_file.name} 提取了 {len(gene_condition2)} 个condition2基因, {len(gene_condition1)} 个condition1 基因")
    
    # 创建DataFrame并保存
    print("生成CSV文件...")
    print(f"总共收集到: condition1基因 {len(all_gene_condition1_data)}, condition2 基因 {len(all_gene_condition2_data)}")
    print(f"对照数据: condition1 {len(all_control_condition1_data)}, condition2  {len(all_control_condition2_data)}")
    
    def save_csv(data_dict, prefix, label):
        if data_dict:
            df = pd.DataFrame(data_dict, index=time_points)
            filename = f"{prefix}_{label}_OD.csv"
            df.to_csv(result_dir / filename)
            print(f"生成 {filename}: {df.shape}")
            
    save_csv(all_gene_condition1_data, "mutant", c1_label)
    save_csv(all_gene_condition2_data, "mutant", c2_label)
    save_csv(all_control_condition1_data, "Ctrol", c1_label)
    save_csv(all_control_condition2_data, "Ctrol", c2_label)

def main():
    import argparse
    import sys
    
    # 如果在 IDE 中直接点击运行（未传递任何参数），则自动注入一组默认测试路径
    if len(sys.argv) == 1:
        print("未检测到命令行参数，将使用默认路径(TF-OD/Lactic_acid)进行运行...")
        sys.argv.extend([
            '--rawdata_dir', r'C:\MR\raw\TF-OD\Lactic_acid',
            '--plate_file', r'C:\MR\raw\TF-OD\plate-gene-mapping.xlsx',
            '--result_dir', r'C:\MR\results\TF-OD\Lactic_acid\01.ppraw_data'
        ])

    parser = argparse.ArgumentParser(description='处理高通量生长曲线数据')
    parser.add_argument('--rawdata_dir', type=str, default='raw', 
                        help='原始实验数据目录，如: C:/MR/raw/TF-OD/Lactic_acid')
    parser.add_argument('--plate_file', type=str, default='raw/TF-OD/plate-gene-mapping.xlsx',
                        help='实验对应关系文件，如: C:/MR/raw/TF-OD/plate-gene-mapping.xlsx')
    parser.add_argument('--result_dir', type=str, default='results',
                        help='处理后的结果目录，如: C:/MR/results/TF-OD/Lactic_acid/01.ppraw_data')
    parser.add_argument('--c1_label', type=str, default='stress',
                    choices=['stress', 'nonstress'],  # 限制只能选择这两个值
                    help='Condition 1 的标签: stress (胁迫) 或 nonstress (无胁迫)')
    parser.add_argument('--c2_label', type=str, default='nonstress',
                    choices=['stress', 'nonstress'],  # 同样限制选择范围
                    help='Condition 2 的标签: stress (胁迫) 或 nonstress (无胁迫)')
    args = parser.parse_args()
    
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir.parent

    def resolve_input_path(value: str, base_dir: Path) -> Path:
        cleaned = value.strip().strip('"').strip("'")
        cleaned = os.path.expandvars(cleaned)
        raw_path = Path(cleaned).expanduser()

        if raw_path.is_absolute():
            return raw_path.resolve(strict=False)

        # 优先按脚本所在项目根目录解析，避免从其他工作目录启动时找不到文件。
        for candidate_base in [base_dir, Path.cwd()]:
            candidate = (candidate_base / raw_path).resolve(strict=False)
            if candidate.exists():
                return candidate

        return (base_dir / raw_path).resolve(strict=False)

    def locate_mapping_file(mapping_path: Path, rawdata_dir: Path) -> Path:
        candidate_paths = [
            mapping_path,
            rawdata_dir / mapping_path.name,
            rawdata_dir.parent / mapping_path.name,
            project_root / "raw" / "TF" / mapping_path.name,
            project_root / "raw" / "TF_X" / mapping_path.name,
        ]

        checked_paths = []
        for candidate in candidate_paths:
            resolved_candidate = candidate.resolve(strict=False)
            if resolved_candidate not in checked_paths:
                checked_paths.append(resolved_candidate)
                if resolved_candidate.exists():
                    return resolved_candidate

        return mapping_path

    # 设置路径
    rawdata_dir = resolve_input_path(args.rawdata_dir, project_root)
    plate_file_path = resolve_input_path(args.plate_file, project_root)
    result_dir = resolve_input_path(args.result_dir, project_root)
    plate_file_path = locate_mapping_file(plate_file_path, rawdata_dir)
    
    # 加载plate-gene映射
    if not plate_file_path.exists():
        print(f"错误: 找不到 mapping 文件 {plate_file_path}")
        print("请检查 --plate_file 参数，或确认映射文件位于原始数据目录或其上一级目录中。")
        return

    position_to_gene, gene_mapping_df = load_plate_gene_mapping(plate_file_path)
    print(f"加载了 {len(position_to_gene)} 个基因映射关系")
    
    # 自动识别plate文件
    xlsx_files = sorted(list(rawdata_dir.glob('*.xlsx')))
    
    # 过滤掉 mapping 文件和 Excel 临时文件
    xlsx_files = [
        f for f in xlsx_files
        if "mapping" not in f.name.lower() and not f.name.startswith("~$")
    ]
    
    if not xlsx_files:
        print(f"错误: 在 {rawdata_dir} 中未找到任何有效数据文件")
        print("请用 --rawdata_dir 指定包含 .xlsx 文件的具体实验目录。")
        return
        
    process_experiment_directory(
        rawdata_dir=rawdata_dir,
        result_dir=result_dir,
        xlsx_files=xlsx_files,
        position_to_gene=position_to_gene,
        gene_mapping_df=gene_mapping_df,
        c1_label=args.c1_label,
        c2_label=args.c2_label
    )

if __name__ == "__main__":
    main()
