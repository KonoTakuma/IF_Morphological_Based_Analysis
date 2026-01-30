from .config import ExperimentConfig_Operetta, ExperimentConfig_INCellAnalyzer
import os
import glob
from collections import defaultdict
from skimage import io, measure
import numpy as np
import re
import tqdm
import pandas as pd

config = ExperimentConfig_INCellAnalyzer()

def file_alignment(mask_dir, protein_dir, target_name, ext) -> list:
    protein_ch, protein_round = config.targets[target_name]

    mask_dict = {}
    protein_dict = {}
    used_mask_parents = set()
    used_protein_parents = set()

    for parent in os.listdir(mask_dir):
        parent_path = os.path.join(mask_dir, parent)
        if not os.path.isdir(parent_path):
            continue

        time_point = next((f"{t}h" for t in config.time_points if f"{t}h_" in parent), None)
        if not time_point or f"_{protein_round}_" not in parent:
            continue

        used_mask_parents.add(parent)

        for mask_path in glob.glob(os.path.join(parent_path, "*_mask.npy")):
            base_name = os.path.basename(mask_path).replace("_mask.npy", "").split("-ch")[0]
            unique_name = f"{time_point}_{base_name}"
            mask_dict[unique_name] = mask_path

    for parent in os.listdir(protein_dir):
        parent_path = os.path.join(protein_dir, parent)
        if not os.path.isdir(parent_path):
            continue

        time_point = next((f"{t}h" for t in config.time_points if f"{t}h_" in parent), None)
        if not time_point or f"_{protein_round}_" not in parent:
            continue

        used_protein_parents.add(parent)

        for protein_path in glob.glob(os.path.join(parent_path, f"*{protein_ch}*{ext}*")):
            base_name = os.path.basename(protein_path).split("-ch")[0]
            unique_name = f"{time_point}_{base_name}"
            protein_dict[unique_name] = protein_path

    aligned_files = []
    for unique_name, mask_path in mask_dict.items():
        protein_path = protein_dict.get(unique_name)
        if protein_path:
            aligned_files.append((unique_name, mask_path, protein_path))

    print(f"\n=== Alignment summary for target: {target_name} ===")
    print(f"Round : {protein_round} | Channel : {protein_ch}")
    print(f"Matched across time points (h): {config.time_points} ")
    print(f"Aligned pairs found: {len(aligned_files)} sets\n")
    print("Mask parent directories:")
    for p in sorted(used_mask_parents):
        print("  ", p)
    print("Protein parent directories:")
    for p in sorted(used_protein_parents):
        print("  ", p)
    print("====================================\n")

    return aligned_files


def nuclear_features(region, intensity_image_DAPI=None) -> dict:
    coords = region.coords
    centroid = np.array(region.centroid)

    area = region.area
    perimeter = region.perimeter
    bbox_area = region.bbox_area
    major_axis = region.major_axis_length
    minor_axis = region.minor_axis_length
    eccentricity = region.eccentricity
    orientation = region.orientation
    solidity = region.solidity
    extent = region.extent
    convex_area = region.convex_area

    form_factor = 4 * np.pi * area / (perimeter ** 2) if perimeter > 0 else np.nan
    elongation = major_axis / minor_axis if minor_axis > 0 else np.nan
    compactness = perimeter ** 2 / area if area > 0 else np.nan
    gyration = np.sqrt(np.mean(np.sum((coords - centroid)**2, axis=1)))
    chord_ratio = elongation
    convexity = perimeter / region.convex_image.sum() if region.convex_image.sum() > 0 else np.nan
    roundness = minor_axis / major_axis if major_axis > 0 else np.nan

    features = {
        "Area_Nucleus": area,
        "Perimeter_Nucleus": perimeter,
        "Bbox_Area_Nucleus": bbox_area,
        "Major_Axis_Length_Nucleus": major_axis,
        "Minor_Axis_Length_Nucleus": minor_axis,
        "Eccentricity_Nucleus": eccentricity,
        "Orientation_Nucleus": orientation,
        "Solidity_Nucleus": solidity,
        "Extent_Nucleus": extent,
        "Convex_Area_Nucleus": convex_area,
        "Form_Factor_Nucleus": form_factor,
        "Elongation_Nucleus": elongation,
        "Compactness_Nucleus": compactness,
        "Chord_Ratio_Nucleus": chord_ratio,
        "Gyration_Radius_Nucleus": gyration,
        "Convexity_Nucleus": convexity,
        "Roundness_Nucleus": roundness
    }

    return features


def extract_nuclear_features(mask_dir, DAPI_dir=None, csv_dir=None, ext=None, date=None):
    mask_files = glob.glob(os.path.join(mask_dir, '**', '*.npy'), recursive=True)
    mask_files = sorted(mask_files)
    all_rois = []

    for mask_file in tqdm.tqdm(mask_files, desc="Extracting features"):
        parent_dir = os.path.basename(os.path.dirname(mask_file))
        hours = config.get_time_label(parent_dir)

        mask_path = mask_file
        base_name = os.path.splitext(os.path.basename(mask_file))[0]

        dapi_img = None
        if DAPI_dir is not None:
            dapi_path = os.path.join(DAPI_dir, parent_dir, base_name.replace("_mask", "") + ext)
            if os.path.exists(dapi_path):
                dapi_img = io.imread(dapi_path)

        mask = np.load(mask_path)
        props = measure.regionprops(mask, intensity_image=dapi_img if dapi_img is not None else None)

        si, stimulation = config.parse_conditions(base_name)

        for r in props:
            feats = nuclear_features(r)
            if dapi_img is not None:
                intensities = dapi_img[r.coords[:,0], r.coords[:,1]]
                feats.update({
                    "Mean_DAPI_Intensity": np.mean(intensities),
                    "Total_DAPI_Intensity": np.sum(intensities),
                    "Max_DAPI_Intensity": np.max(intensities),
                    "Min_DAPI_Intensity": np.min(intensities),
                    "Std_DAPI_Intensity": np.std(intensities)
                })
            feats.update({
                "Image": dapi_path,
                "si": si,
                "stimulation": stimulation,
                "hours": hours
            })
            all_rois.append(feats)

    df = pd.DataFrame(all_rois)

    if csv_dir is not None:
        os.makedirs(csv_dir, exist_ok=True)
        csv_out = os.path.join(csv_dir, f"{date}_Nucleus_ROIs.csv")
        df.to_csv(csv_out, index=False)
        print(f"\nROI features saved to: {csv_out}")

    return df


def calculate_expression(aligned_files, target_name):
    n = config.n_ROI

    print(f'Processing start {n} ROIs per condition')
    all_results = []

    for key, mask_path, protein_path in aligned_files:
        mask = np.load(mask_path)
        protein = io.imread(protein_path)
        regions = measure.regionprops(mask, intensity_image=protein)
        m = re.match(r"(\d+)h_r(\d+)c(\d+)", key)

        if m:
            hours = int(m.group(1))
            row = f"r{m.group(2)}"
            col = f"c{m.group(3)}"
        else:
            hours = None
            row = None
            col = None
        
        stimulation = config.rows[row]
        siRNA = config.columns[col]
        
        results = []
        for r in regions:
            results.append({
                "Image": key,
                "MaskFile": mask_path,
                "ProteinFile": protein_path,
                "label": r.label,
                "target":target_name,
                "area": r.area,
                "mean_intensity": r.mean_intensity,
                "total_intensity": r.mean_intensity * r.area,
                "hours" : hours,
                "si" : stimulation,
                "stimulation" : siRNA
            })

        all_results.extend(results)
    
    df = pd.DataFrame(all_results)
    def sample_group(x):
        if len(x) < n:
            print(f"Caution: group hours={x['hours'].iloc[0]}, si={x['si'].iloc[0]}, stimulation={x['stimulation'].iloc[0]} has only {len(x)} ROIs (< n={n})")
            return x  
        else:
            return x.sample(n=n, replace=False)

    df = df.groupby(['hours', 'si', 'stimulation'], group_keys=False).apply(sample_group).reset_index(drop=True)

    return df


def cell_count(mask_dir, csv_dir, round="R1", date=None) -> None:
    summary_results = []

    if isinstance(config, ExperimentConfig_Operetta):
        parent_dirs = [
            d for d in os.listdir(mask_dir)
            if os.path.isdir(os.path.join(mask_dir, d)) and round in d
        ]
    elif isinstance(config, ExperimentConfig_INCellAnalyzer):
        parent_dirs = [
            d for d in os.listdir(mask_dir)
            if os.path.isdir(os.path.join(mask_dir, d))
        ]
    else:
        raise ValueError("Unsupported config type or config not defined")

    for parent in tqdm.tqdm(parent_dirs, desc="Summarizing cell counts"):
        hour = config.get_time_label(parent)
        parent_path = os.path.join(mask_dir, parent)

        npy_files = glob.glob(os.path.join(parent_path, "*.npy"))
        for npy_path in npy_files:
            img_name = os.path.basename(npy_path).replace("_mask.npy", "")
            masks = np.load(npy_path)
            roi_count = len(np.unique(masks)) - 1 

            siRNA, stimulation = config.parse_conditions(img_name)

            summary_results.append({
                "Parent": parent,
                "Image": img_name,
                "ROI_Count": roi_count,
                "si": siRNA,
                "stimulation": stimulation,
                "hours": hour
            })

    df_summary = pd.DataFrame(summary_results)
    csv_summary = os.path.join(csv_dir, f"{date}_cellcount_summary.csv")
    df_summary.to_csv(csv_summary, index=False)
    print(f"\nROI summary saved to: {csv_summary}")


def augment_0hr(df) -> pd.DataFrame:
    df_0hr = df[df['hours'] == 0]

    #stim_conditions = [v for v in config.stimulations.values() if v is not None]
    stim_conditions = [v for v in config.stimulations if v is not None]
    print(f'stimulations : {stim_conditions}')

    rep_dfs = []
    for stim in stim_conditions:
        rep = df_0hr.copy()
        rep['stimulation'] = stim
        rep_dfs.append(rep)
    
    rep_df = pd.concat(rep_dfs, ignore_index=True)
    print(f'0h replicates : {len(rep_df)} = {len(df_0hr)} * {len(stim_conditions)} stimulations')

    df_augmented = pd.concat([rep_df, df[df['hours'] != 0]], ignore_index=True)
    print('Process completed')
    print(f'{len(df)} columns --> {len(df_augmented)} columns')

    return df_augmented


def normalize(df, base_hours=0, base_siRNA='Ctrl', base_stimulation='Ctrl', target_name=None) -> pd.DataFrame:
    df = df.copy()
    base_df = df[
    (df['hours'] == base_hours) &
    (df['si'] == base_siRNA) &
    (df['stimulation'] == base_stimulation)
    ].copy()

    base_area = np.mean(base_df['Area_Nucleus'])
    df.loc[:, 'Normalized_Area_Nucleus'] = df['Area_Nucleus'] / base_area

    if target_name:
        base_mean_intensity = np.mean(base_df[f'Mean_{target_name}_Intensity_Nucleus'])
        base_total_intensity = np.mean(base_df[f'Total_{target_name}_Intensity_Nucleus'])
        df.loc[:, f'Normalized_{target_name}_Mean_Intensity_Nucleus'] = (
            df[f'Mean_{target_name}_Intensity_Nucleus'] / base_mean_intensity
        )
        df.loc[:, f'Normalized_{target_name}_Total_Intensity_Nucleus'] = (
            df[f'Total_{target_name}_Intensity_Nucleus'] / base_total_intensity
        )

    return df


def normalize_all_nuclear_features(df, base_hours=0, base_siRNA='Ctrl', base_stimulation='Ctrl') -> pd.DataFrame:
    df = df.copy()
    
    cols_to_normalize = [
        'Area_Nucleus','Perimeter_Nucleus','Bbox_Area_Nucleus','Major_Axis_Length_Nucleus',
        'Minor_Axis_Length_Nucleus','Eccentricity_Nucleus','Orientation_Nucleus','Solidity_Nucleus',
        'Extent_Nucleus','Convex_Area_Nucleus','Form_Factor_Nucleus','Elongation_Nucleus',
        'Compactness_Nucleus','Chord_Ratio_Nucleus','Gyration_Radius_Nucleus','Convexity_Nucleus',
        'Roundness_Nucleus','Mean_DAPI_Intensity','Total_DAPI_Intensity','Max_DAPI_Intensity',
        'Min_DAPI_Intensity','Std_DAPI_Intensity'
    ]
    
    base_df = df[
        (df['hours'] == base_hours) &
        (df['si'] == base_siRNA) &
        (df['stimulation'] == base_stimulation)
    ].copy()
    
    for col in cols_to_normalize:
        base_val = np.mean(base_df[col])
        df[f'Normalized_{col}'] = df[col] / base_val
    
    return df


def normalize_cell_count(df, base_hours=0, base_siRNA='Ctrl', base_stimulation='Ctrl') -> pd.DataFrame:
    df = df.copy()
    base_df = df[(df['hours'] == base_hours) &
                 (df['si'] == base_siRNA) &
                 (df['stimulation'] == base_stimulation)].copy()

    base_count = np.mean(base_df['ROI_Count'])
    
    df.loc[:, 'Normalized_ROI_Count'] = df['ROI_Count'] / base_count

    return df

