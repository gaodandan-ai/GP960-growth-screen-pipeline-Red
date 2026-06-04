#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
计算绝对适应性矩阵 (AF Matrix)

AF = Mut_Stress / Con_Stress

对于"越低越好"的特征（如滞后期、衰减幅度），取倒数 1/AF = Con_Stress / Mut_Stress，
使得 AF 统一变为"越高 = 该基因在胁迫下表现越好"。

输入: all_features_raw_50plus.csv (由 05 脚本生成)
      selected_features_list.csv  (含 Feature 列)
输出: rf_matrix_final.csv
"""

import pandas as pd
import numpy as np
from pathlib import Path
import argparse

LOWER_IS_BETTER = {
    'lag_phase',
    't_detect',
    't_lag_end',
    't10', 't50', 't90',
    'time_max_OD',
    't_peak_from_start',
    'Lag_cost_index',
    'decline_fraction',
    'max_decline_rate',
    'fit_RMSE',
    'AIC',
    'BIC',
    'post_plateau_noise',
}

EPSILON = 1e-9

def _safe_af(ms: pd.Series, cs: pd.Series, feature: str) -> pd.Series:
    """
    向量化计算单个特征的 AF。
    AF = ms / cs
    若 feature 在 LOWER_IS_BETTER 中则取 1/AF = cs / ms。
    """
    cs_safe = cs.where(cs.abs() > EPSILON, np.nan)
    af = ms / cs_safe

    if feature in LOWER_IS_BETTER:
        ms_safe = ms.where(ms.abs() > EPSILON, np.nan)
        af = cs / ms_safe

    return af

def main():
    parser = argparse.ArgumentParser(description='Calculate AF Matrix for Selected Features')
    parser.add_argument('--input_features', required=True,
                        help='Path to all_features_raw_50plus.csv')
    parser.add_argument('--input_selected', required=True,
                        help='Path to selected_features_list.csv')
    parser.add_argument('--output_dir', required=True, help='Output directory')
    args = parser.parse_args()

    print(f"Loading features from {args.input_features}...")
    df = pd.read_csv(args.input_features)

    print(f"Loading selected features list from {args.input_selected}...")
    df_selected = pd.read_csv(args.input_selected)
    selected_features = df_selected['Feature'].tolist()

    if 'gene' not in df.columns:
        print("Error: 'gene' column not found in input features.")
        return

    gene_list = df['gene'].tolist()
    print(f"Genes: {len(gene_list)}, Features to process: {len(selected_features)}")

    rf_data = {}
    skipped = []

    for feature in selected_features:
        ms_col = f'mut_stress_{feature}'
        cs_col = f'con_stress_{feature}'

        missing = [c for c in [ms_col, cs_col] if c not in df.columns]
        if missing:
            print(f"  Warning: Feature '{feature}' missing columns {missing}. Skipping.")
            skipped.append(feature)
            continue

        af_series = _safe_af(
            df[ms_col],
            df[cs_col],
            feature
        )
        rf_data[feature] = af_series.values

    if skipped:
        print(f"\nSkipped {len(skipped)} features due to missing columns: {skipped}")

    df_rf = pd.DataFrame(rf_data, index=gene_list)

    before = len(df_rf)
    df_rf = df_rf.dropna(how='all')
    after = len(df_rf)
    if before > after:
        print(f"Dropped {before - after} genes with all-NaN AF values.")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_csv = output_dir / 'rf_matrix_final.csv'
    df_rf.to_csv(output_csv)

    nan_frac = df_rf.isna().mean()
    high_nan = nan_frac[nan_frac > 0.3]
    if not high_nan.empty:
        print("\nWarning: Features with >30% NaN AF values (consider removing):")
        for feat, frac in high_nan.items():
            print(f"  {feat}: {frac:.1%} NaN")

    print(f"\nAF Matrix saved to: {output_csv}")
    print(f"Matrix shape: {df_rf.shape}  (genes × features)")

if __name__ == "__main__":
    main()
