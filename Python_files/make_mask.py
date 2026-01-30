from joblib import Parallel, delayed
import os, glob, tqdm, numpy as np
from skimage import io
from cellpose import models
from .config import ExperimentConfig_Operetta, ExperimentConfig_INCellAnalyzer


def process_image(img_path, mask_dir, model, diameter) -> None:
    base_name = os.path.splitext(os.path.basename(img_path))[0]
    mask_path = os.path.join(mask_dir, base_name + "_mask.npy")

    if os.path.exists(mask_path):
        return
    
    img = io.imread(img_path)
    masks, _, _ = model.eval(img, diameter=diameter, channels=[0, 0])
    np.save(mask_path, masks)


def make_mask(input_dir, output_dir, ext, key, config=None, model=None, diameter=20, n_jobs=4) -> None:
    """
    This is a function for making masks by cellpose (ver 3.1.1.1)
    mode: 'Operetta' or 'INCellAnalyzer'
    target: 'nuclei' or 'cyto3'
    """
    config = config

    if model == "nuclei" :
        model_type = "nuclei"
    elif model == "cyto3":
        model_type = "cyto3"
    else:
        raise ValueError("target must be either 'nuclei' or 'cyto3'")

    model = models.CellposeModel(model_type=model_type)

    parent_dirs = [
        d for d in os.listdir(input_dir)
        if os.path.isdir(os.path.join(input_dir, d))
    ]

    for parent in parent_dirs:
        parent_path = os.path.join(input_dir, parent)
        mask_dir = os.path.join(output_dir, parent)
        os.makedirs(mask_dir, exist_ok=True)

        img_paths = glob.glob(os.path.join(parent_path, f"*{key}*{ext}"))
        if not img_paths:
            print(f"⚠ No images found in {parent_path}")
            continue

        Parallel(n_jobs=n_jobs)(
            delayed(process_image)(img_path, mask_dir, model, diameter)
            for img_path in tqdm.tqdm(img_paths, desc=f"Processing {parent}")
        )

    print(f"\n✅ Mask generation finished ({model_type}) for Images of {config}")