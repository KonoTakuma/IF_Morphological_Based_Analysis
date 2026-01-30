from Python_files.config import PathConfig, ExperimentConfig_Operetta, ExperimentConfig_INCellAnalyzer
from Python_files.quantification import *
from Python_files.plot import *
from Python_files.test import t_test
import pandas as pd
import os
import argparse



RUN_SUBSET = False
RUN_MASK = False
RUN_QUANT = False
RUN_NORMALIZE = False
RUN_PLOT = True
RUN_TEST = False

MULTIPLE = False

raw_images = "/Volumes/HD-PCFSU3-A/251103_INCellAnalyzer/raw"
#raw_images = "/Volumes/KINGSTON/250929_CyclicIF/raw"
input_date = '251110'
output_date = '251110'
config = ExperimentConfig_INCellAnalyzer()


if isinstance(config, ExperimentConfig_Operetta):
    fields = ['f06','f07','f08']
    ext = '.tiff'
    nuc_key = '-ch1'
    
    target_name = 'Cyclin A2'
    targets = ['EdU', 'p21', 'p53', 'Cyclin A2', 'Cyclin D1', 'γH2AX']
    ttest_target_type = 'area'
    nuc_diameter = 20

elif isinstance(config, ExperimentConfig_INCellAnalyzer):
    fields = ["fld 1","fld 2","fld 3", 
              "fld 4","fld 5","fld 6",
              "fld 7","fld 8","fld 9"]
    target_name = None
    ext = '.tif'
    nuc_key = 'Blue'
    nuc_diameter = 20


paths = PathConfig()
slice_dir = paths.get_subset_path()
csv_dir = paths.get_csv_path()
test_dir = paths.get_test_path()

def run_subset() -> None:
    import Python_files.make_subset as ms
    input_dir = raw_images
    slice_dir = paths.get_subset_path()
    ms.make_subset(input_dir, slice_dir, target=fields, config=config)

def run_mask() -> None:
    import Python_files.make_mask as mm
    slice_dir = paths.get_subset_path()
    masks_dir = paths.get_nuc_mask_path()
    mm.make_mask(slice_dir, masks_dir, ext, key=nuc_key, config=config, model='nuclei',diameter=nuc_diameter)

def run_cell_count() -> None:
    nuc_masks_dir = paths.get_nuc_mask_path()
    cell_count(nuc_masks_dir, csv_dir, date=output_date)
    return None

def run_nuclear_feature_extraction() -> None:
    nuc_masks_dir = paths.get_nuc_mask_path()
    df = extract_nuclear_features(mask_dir=nuc_masks_dir, DAPI_dir=slice_dir, csv_dir=csv_dir, ext=ext, date=input_date)

def run_quantification() -> pd.DataFrame:
    nuc_masks_dir = paths.get_nuc_mask_path()
    csv_path = os.path.join(csv_dir, f'{output_date}_{target_name}.csv')
    df = calculate_expression(nuc_masks_dir, protein_dir= None, DAPI_dir=slice_dir, with_protein_ch=False, ext=ext)
    df.to_csv(csv_path, index=False, encoding='utf-8')
    #return df

def run_argument_0hr(df):
    argumented_csv_path = os.path.join(csv_dir, f'{output_date}_{target_name}_argumented.csv')
    df = augment_0hr(df)
    df.to_csv(argumented_csv_path, index=False, encoding='utf-8')
    return df

def run_plot(df):
    #barplot_nuc_area(df, output_date)
    #barplot_protein_intensity(df,target_name,output_date)
    #barplot_protein_intensity(df,target_name,output_date, intensity_type='mean')
    lineplot_nuc_area(df, output_date)
    #lineplot_protein_intensity(df, target_name, output_date, stim='Palbociclib', stim_label='Palbociclib')
    #lineplot_protein_intensity(df, target_name, output_date, intensity_type='mean')
    #scatter_plot(df, target_name, output_date, stim='Ctrl', stim_label='Ctrl', axhline= False, compare = False)
    #scatter_plot(df, target_name, output_date, stim='TNFα 10 ng/ml', stim_label='TNFα', axhline= False, compare = False)

    #cell_count(df, date=output_date, ylim=(0,8000))

if __name__ == "__main__":
    df = None

    if RUN_SUBSET:
        run_subset()

    if RUN_MASK:
        run_mask()

    if RUN_QUANT:
        #run_cell_count()
        #run_nuclear_feature_extraction
        df = run_quantification()
        

    if RUN_PLOT:
        if MULTIPLE:
            for target_name in targets:
                csv_path = os.path.join(csv_dir, f'{input_date}_{target_name}_argumented.csv')
                df = pd.read_csv(csv_path) 
                run_plot(df)

        else:
            #csv_path = os.path.join(csv_dir, f'{input_date}_{target_name}_argumented.csv')
            csv_path = os.path.join(csv_dir, '251110_Nucleus_ROIs.csv')
            df = pd.read_csv(csv_path)
            run_plot(df)

    if RUN_TEST:
        if MULTIPLE:
            for target_name in targets:
                csv_path = os.path.join(csv_dir, f'{input_date}_{target_name}_argumented.csv')
                df = pd.read_csv(csv_path)
                ttest_file = os.path.join(test_dir, f'{output_date}_{target_name}_{ttest_target_type}_.txt')
                t_test(df, target_name, ttest_target_type, output_file=ttest_file)

        else: