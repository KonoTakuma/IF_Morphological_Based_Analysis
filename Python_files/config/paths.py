import os

base_dir = os.path.abspath(os.getcwd())

class PathConfig:
    def __init__(self, base_dir = base_dir):
        self.outdir_subsets = os.path.join(base_dir, "Subset_Images")
        #self.outdir_masks = os.path.join(base_dir, "cellpose_Masks")
        self.outdir_nuc_masks = os.path.join(base_dir, "cellpose_Masks_Nucleus")
        self.outdir_cell_masks = os.path.join(base_dir, "cellpose_Masks_Cell")
        self.outdir_csv = os.path.join(base_dir, "CSV_files")
        self.outdir_test = os.path.join(base_dir, "test")
        self.outdir_barplot = os.path.join(base_dir, "Plot/Barplot")
        self.outdir_lineplot = os.path.join(base_dir, "Plot/Lineplot")
        self.outdir_distribution = os.path.join(base_dir, "Plot/Distribution")
        self.outdir_scatterplot = os.path.join(base_dir, "Plot/Scatterplot")
        self.outdir_scatterplot_corr = os.path.join(base_dir, "Plot/Scatterplot_corr")
        self.outdir_violinplot = os.path.join(base_dir, "Plot/Violinplot")
        self.outdir_cellcount = os.path.join(base_dir, "Plot/Cell_Count")
        
        self._make_dirs()

    def _make_dirs(self):
        dirs = [
            self.outdir_subsets, self.outdir_cell_masks, self.outdir_nuc_masks,
            self.outdir_csv, self.outdir_test,
            self.outdir_barplot, self.outdir_lineplot, self.outdir_distribution,
            self.outdir_scatterplot, self.outdir_scatterplot_corr, self.outdir_violinplot,self.outdir_cellcount
        ]
        for d in dirs:
            os.makedirs(d, exist_ok=True)
    
    def get_subset_path(self):
        subset_dir = self.outdir_subsets
        return subset_dir

    def get_nuc_mask_path(self):
        mask_dir = self.outdir_nuc_masks
        return mask_dir
    
    def get_csv_path(self):
        csv_dir = self.outdir_csv
        return csv_dir

    def get_test_path(self):
        test_dir = self.outdir_test
        return test_dir