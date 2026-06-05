import pandas as pd
import numpy as np
from pathlib import Path

def screen_top_strains(rf_matrix_file, output_dir, top_n=5):
    # 读取 RF 矩阵 (index=gene)
    df = pd.read_csv(rf_matrix_file, index_col=0)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # 存储结果的列表
    results = []
    
    # 记录所有上榜的基因 (用于后续画图)
    all_top_genes = set()
    
    # 遍历每一列 (每一个特征)
    for feature in df.columns:
        # 排除非数值列 (如果有)
        if df[feature].dtype == 'object':
            continue
        
        top_genes = df[feature].nlargest(top_n)
        
        for rank, (gene, rf_val) in enumerate(top_genes.items(), 1):
            results.append({
                'Feature': feature,
                'Rank': rank,
                'Gene': gene,
                'RF_Value': rf_val
            })
            all_top_genes.add(gene)
            
    # 转换为 DataFrame 并保存
    results_df = pd.DataFrame(results)
    output_csv = output_dir / 'top_strains_per_feature.csv'
    results_df.to_csv(output_csv, index=False)
    
    # 存储所有菌株排名结果的列表
    all_results = []
    
    for feature in df.columns:
        if df[feature].dtype == 'object':
            continue
        # 获取所有菌株并排序 (按值降序排列)
        sorted_strains = df[feature].sort_values(ascending=False)
        for rank, (gene, rf_val) in enumerate(sorted_strains.items(), 1):
            all_results.append({
                'Feature': feature,
                'Rank': rank,
                'Gene': gene,
                'RF_Value': rf_val
            })
            
    all_results_df = pd.DataFrame(all_results)
    all_output_csv = output_dir / 'all_strains_ranking_per_feature.csv'
    all_results_df.to_csv(all_output_csv, index=False)
    print(f"All strains ranking saved to: {all_output_csv}")
    
    # 保存为 Excel，每个特征一个 Sheet
    try:
        excel_path = output_dir / 'all_strains_rankings.xlsx'
        with pd.ExcelWriter(excel_path) as writer:
            for feature in df.columns:
                if df[feature].dtype == 'object':
                    continue
                feat_df = df[[feature]].sort_values(by=feature, ascending=False)
                feat_df.index.name = 'Gene'
                feat_df.columns = ['RF_Value']
                feat_df.insert(0, 'Rank', range(1, len(feat_df) + 1))
                # Excel sheet name limit is 31 chars
                sheet_name = feature[:30]
                feat_df.to_excel(writer, sheet_name=sheet_name)
        print(f"Excel rankings saved to: {excel_path}")
    except Exception as e:
        print(f"Warning: Error saving Excel rankings: {e}")
    
    # 保存去重后的基因列表
    gene_list_file = output_dir / 'unique_top_genes_list.txt'
    with open(gene_list_file, 'w') as f:
        for gene in sorted(list(all_top_genes)):
            f.write(f"{gene}\n")
            
    print(f"Screening complete.")
    print(f"Total unique genes selected: {len(all_top_genes)}")
    print(f"Results saved to: {output_csv}")
    print(f"Gene list saved to: {gene_list_file}")
    
    # 打印一些摘要
    print("\nTop 1 Strains for key features:")
    key_feats = ['max_Red', 'max_mu', 'AUC', 'decline_fraction', 'lag_phase']
    for feat in key_feats:
        if feat in df.columns:
            if df[feat].notna().any():
                top1 = df[feat].idxmax()
                val = df[feat].max()
                print(f"  {feat}: {top1} (RF={val:.2f})")
            else:
                print(f"  {feat}: No valid data")

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=str, required=True, help='Path to rf_matrix_final.csv')
    parser.add_argument('--output_dir', type=str, required=True)
    parser.add_argument('--top_n', type=int, default=5)
    args = parser.parse_args()
    
    screen_top_strains(args.input, args.output_dir, args.top_n)
