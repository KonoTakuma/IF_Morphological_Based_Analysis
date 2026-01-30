import os
import glob
import shutil
from collections import defaultdict
from .config import ExperimentConfig_Operetta, ExperimentConfig_INCellAnalyzer



def make_subset(input_dir, output_dir, target, config = None, key=None):
    os.makedirs(output_dir, exist_ok=True)
    counter = defaultdict(int)

    tiff_paths = []
    for ext in ("*.tif", "*.tiff"):
        tiff_paths.extend(glob.glob(os.path.join(input_dir, "**", ext), recursive=True))

    selected_files = []
    for p in tiff_paths:
        name = os.path.basename(p)
        if any(t in name for t in target) and (key is None or key in name):
            selected_files.append(p)
    
    for src in selected_files:
        if isinstance(config, ExperimentConfig_INCellAnalyzer):  
            parent_dir = os.path.basename(os.path.dirname(src))
        elif isinstance(config, ExperimentConfig_Operetta):
            parent_dir = os.path.basename(os.path.dirname(os.path.dirname(src)))
        else:
            raise ValueError(f"Unsupported config: {config}")

        dst_folder = os.path.join(output_dir, parent_dir)
        os.makedirs(dst_folder, exist_ok=True)

        dst_path = os.path.join(dst_folder, os.path.basename(src))
        shutil.copy2(src, dst_path)

        counter[parent_dir] += 1

    for folder, n in counter.items():
        print(f"{folder}: {n} files copied")