from .config import PlotConfig , ExperimentConfig_Operetta, PathConfig
from .quantification import normalize, normalize_cell_count, augment_0hr
from matplotlib import pyplot as plt
import seaborn as sns
import os
import numpy as np

pltconfig = PlotConfig()
paths = PathConfig()

def barplot_nuc_area(df, date, ylim=None, n=None, order=None, color=None):
    df = normalize(df, base_hours=0, target_name=None)

    if ylim == None:
        ylim = (0.6,1.6)
    if n == None:
        n = pltconfig.n_ROI
    if order == None:
        order = pltconfig.order
    if color == None:
        color = pltconfig.color_siRNAs

    grouped_stats = df.groupby(['hours', 'si', 'stimulation']).agg(
        mean_area=('Normalized_Area_Nucleus', 'mean'),
        se_area=('Normalized_Area_Nucleus', lambda x: x.std(ddof=1) / np.sqrt(len(x)))
        ).reset_index()
    
    for hour in pltconfig.plt_time_points :
        plt.figure(figsize=(8, 6))
        subset = grouped_stats[grouped_stats['hours'] == hour]
        
        ax = sns.barplot(
            data=subset,
            x='stimulation',
            y='mean_area',
            hue='si',
            palette=color,
            order=order,
            errorbar=None
        )

        for patch, err in zip(ax.patches, subset['se_area']):
            x = patch.get_x() + patch.get_width() / 2
            y = patch.get_height()
            if y == 0:
                continue
            ax.errorbar(x, y, yerr=err, fmt='none', ecolor=(0,0,0,0.9), capsize=3, lw=1)
        
        plt.ylim(ylim)
        plt.title(f"Nuclear Area ({hour}h after stimulations)", fontsize=18)
        plt.xlabel(None)
        plt.xticks(rotation=45, ha='right', fontsize = 14)
        plt.yticks(fontsize = 12)
        plt.ylabel("Relative Nuclear Area (a.u.)", fontsize=14)
        plt.legend(title=None, fontsize = 12, loc='upper right', frameon=False)
        plt.text(x=0.98, y=-0.25, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                 fontsize=10,color='black',alpha=1)
        plt.tight_layout()


        save_path = os.path.join(paths.outdir_barplot, f"{date}_nuclear_area_barplot ({hour}h).png")
        plt.savefig(save_path, dpi=300)
        plt.close()
    

def barplot_intensity(df, target_name, date, intensity_type='total', ylim=None, n=None, order=None, color=None):
    df = normalize(df, base_hours=0, target_name=target_name)
    

    if ylim == None:
        ylim = (0,1.6)
    if n == None:
        n = pltconfig.n_ROI
    if order == None:
        order = pltconfig.order
    if color == None:
        color = pltconfig.color_siRNAs

    if intensity_type == 'total':
        col_name = f'Normalized_{target_name}_Total_Intensity_Nucleus'
        ylabel = "Relative Total Signal Intensity (a.u.)"
    elif intensity_type == 'mean':
        col_name = f'Normalized_{target_name}_Mean_Intensity_Nucleus'
        ylabel = "Relative Signal Intensity per Nuclear Area(a.u.)"
    else:
        raise ValueError("intensity_type must be 'total' or 'mean'")

    grouped_stats = df.groupby(['hours', 'si', 'stimulation']).agg(
        mean_intensity=(col_name, 'mean'),
        se_intensity=(col_name, lambda x: x.std(ddof=1) / np.sqrt(len(x)))
    ).reset_index()
    
    for hour in pltconfig.plt_time_points :
        plt.figure(figsize=(8, 6))
        subset = grouped_stats[grouped_stats['hours'] == hour]

        if intensity_type == 'total':
            title = f"{target_name} ({hour}h after stimulations)"
        elif intensity_type == 'mean':
            title = f"{target_name} per Nuclear Area ({hour}h after stimulations)"
        else:
            pass
        
        ax = sns.barplot(
            data=subset,
            x='stimulation',
            y='mean_intensity',
            hue='si',
            palette=color,
            order=order,
            errorbar=None
        )

        for patch, err in zip(ax.patches, subset['se_intensity']):
            x = patch.get_x() + patch.get_width() / 2
            y = patch.get_height()
            if y == 0:
                continue
            ax.errorbar(x, y, yerr=err, fmt='none', ecolor=(0,0,0,0.9), capsize=3, lw=1)
        
        plt.ylim(ylim)
        plt.title(title, fontsize=18)
        plt.xlabel(None)
        plt.xticks(rotation=45, ha='right', fontsize = 14)
        plt.yticks(fontsize = 12)
        plt.ylabel(ylabel, fontsize=14)
        plt.legend(title=None, fontsize = 12, loc='upper right', frameon=False)
        plt.text(x=0.98, y=-0.25, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                 fontsize=10,color='black',alpha=1)
        plt.tight_layout()

        save_path = os.path.join(paths.outdir_barplot, f"{date}_{target_name}_{intensity_type}_protein_expression_barplot_TNF ({hour}h).png")
        plt.savefig(save_path, dpi=300)
        plt.close()


def lineplot_nuc_area(df,date,stim ='TNFα 10 ng/ml', stim_label='TNFα', ylim=None, n=None, color=None):
    df = normalize(df, base_hours=0)
    df = augment_0hr(df)
    df = df[(df['stimulation'] == 'Ctrl') | 
            (df['stimulation'] == stim)]
    
    if ylim == None:
        ylim = (0.85, 1.55)
    if n == None:
        n = pltconfig.n_ROI
    if color == None:
        color = pltconfig.color_dict

    grouped_stats = df.groupby(['hours', 'si', 'stimulation']).agg(
        mean_area=('Normalized_Area_Nucleus', 'mean'),
        se_area=('Normalized_Area_Nucleus', lambda x: x.std(ddof=1) / np.sqrt(len(x)))
        ).reset_index()
    
    plt.figure(figsize=(7,6))
    for (si, stim), subset in grouped_stats.groupby(['si','stimulation']):
        plt.errorbar(
            subset['hours'], 
            subset['mean_area'], 
            yerr=subset['se_area'],
            label=f"{si}, {stim}",
            color=color.get((si, stim), 'gray'),
            marker='o',
            linewidth=2,
            capsize=3
        )

    plt.xlabel(f"Time after {stim_label} (h)", fontsize=14)
    plt.ylabel("Normalized Nuclear Area (a.u.)", fontsize=14)
    plt.title(f"Nuclear Area ({stim})", fontsize=18)
    plt.ylim(ylim)
    plt.xticks(pltconfig.plt_time_series)
    plt.yticks(fontsize=12)
    plt.legend(title=None, fontsize=12, loc='upper left', frameon=False)
    plt.text(x=0.98, y=-0.1, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                 fontsize=10,color='black',alpha=1)
    plt.tight_layout()

    save_path = os.path.join(paths.outdir_lineplot, f"{date}_nuclear_area_lineplot ({stim_label}).png")
    plt.savefig(save_path, dpi=300)
    plt.close()


def lineplot_protein_intensity(df,target_name, date, intensity_type='total', stim ='TNFα 10 ng/ml',  stim_label='TNFα',
                               ylim = None, n=None, color=None):
    df = normalize(df, base_hours=0, target_name=target_name)
    df = augment_0hr(df)
    df = df.copy[(df['stimulation'] == 'Ctrl') | 
            (df['stimulation'] == stim)]
    
    if ylim == None:
        ylim = (0, 1.6)
    if n == None:
        n = pltconfig.n_ROI
    if color == None:
        color = pltconfig.color_dict
    
    if intensity_type == 'total':
        col_name = f'Normalized_{target_name}_Total_Intensity_Nucleus'
        ylabel = "Relative Signal Intensity (a.u.)"
    elif intensity_type == 'mean':
        col_name = f'Normalized_{target_name}_Mean_Intensity_Nucleus'
        ylabel = "Relative Signal Intensity per Nuclear Area(a.u.)"
    else:
        raise ValueError("intensity_type must be 'total' or 'mean'")
    
    grouped_stats = df.groupby(['hours', 'si', 'stimulation']).agg(
        mean_intensity=(col_name, 'mean'),
        se_intensity=(col_name, lambda x: x.std(ddof=1) / np.sqrt(len(x)))
        ).reset_index()
    
    plt.figure(figsize=(7,6))
    for (si, stim), subset in grouped_stats.groupby(['si','stimulation']):
        plt.errorbar(
            subset['hours'], 
            subset['mean_intensity'], 
            yerr=subset['se_intensity'],
            label=f"{si}, {stim}",
            color=color.get((si, stim), 'gray'),
            marker='o',
            linewidth=2,
            capsize=3
        )

    if intensity_type == 'total':
        title = f"{target_name}"
    else:
        title = f"{target_name} per Nuclear Area"

    plt.xlabel(f"Time after {stim_label} (h)", fontsize=14)
    plt.ylabel(ylabel, fontsize=14)
    plt.title(title, fontsize=18)
    plt.ylim(ylim)
    plt.xticks(pltconfig.plt_time_series)
    plt.yticks(fontsize=12)
    plt.legend(title=None, fontsize=12, loc='upper left', frameon=False)
    plt.text(x=0.98, y=-0.1, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                 fontsize=10,color='black',alpha=1)
    plt.tight_layout()

    save_path = os.path.join(paths.outdir_lineplot, f"{date}_{target_name}_{intensity_type}_lineplot ({stim_label}).png")
    plt.savefig(save_path, dpi=300)
    plt.close()


def scatter_plot(df, target_name, date, intensity_type = 'total',stim='TNFα 10 ng/ml', stim_label= 'TNFα', axhline=True, stim_compare=True,
                 xlim =None, ylim=None, n=None, color=None, marker=None):
    df = df = normalize(df, base_hours=0, target_name=target_name)

    siRNAs = pltconfig.siRNAs
    stim_list = ['Ctrl', stim]

    if intensity_type == 'total':
        col_name = f'Normalized_{target_name}_Total_Intensity_Nucleus'
        ylabel = f'Normalized Total {target_name} Intensity (a.u.)'
    elif intensity_type == 'mean':
        col_name = f'Normalized_{target_name}_Mean_Intensity_Nucleus'
        ylabel = f'Normalized {target_name} Intensity per Nuclear Area (a.u.)'
    else:
        raise ValueError("intensity_type must be 'total' or 'mean'")

    if xlim == None:
        xlim = (-0.1, 4)
    if ylim == None:
        ylim = (-0.1, 8)
    if n == None:
        n = pltconfig.n_ROI
    if color == None:
        color_dict = pltconfig.color_dict
    if marker == None:
        marker_dict = pltconfig.marker_dict
    

    if stim_compare == True:
        for hour in pltconfig.plt_time_points:
            df_hour = df[df['hours'] == hour]

            plt.figure(figsize=(8,6))
            filename = f"{paths.outdir_scatterplot}/{date}_scatter_Nuclear Area vs {target_name}_{hour}h(Ctrl_{stim_label}).png"

            for (si, stim) in color_dict.keys():
                df_sub = df_hour[(df_hour['si'] == si) & 
                                 (df_hour['stimulation'] == stim)]
                sns.scatterplot(
                    data=df_sub,
                    x='Normalized_Area_Nucleus',
                    y=col_name,
                    label=f"{si}, {stim}",
                    color=color_dict.get((si, stim), 'gray'),                        
                    marker=marker_dict.get(stim, 'o'),
                    s=25,
                    alpha=0.8
                )

            plt.xlabel('Normalized Nuclear Area (a.u.)', fontsize=14)
            plt.ylabel(ylabel, fontsize=14)
            plt.title(f'{target_name} Intensity - Nuclear Area ({hour} h)', fontsize=18)
            plt.legend(
                title='',                        
                frameon=False,
                loc='upper right',
                fontsize=12
            )
            plt.xlim(xlim)
            plt.ylim(ylim)
            plt.text(x=0.98, y=-0.1, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                    fontsize=10,color='black',alpha=1)                    
            plt.tight_layout()
            plt.savefig(filename, dpi=300)
            plt.close()

    else:
        for hour in pltconfig.plt_time_points:
            df_hour = df[df['hours'] == hour]
            df_hour_ctrl = df_hour[(df_hour['stimulation'] == 'Ctrl') &
                            (df_hour['si'] == 'Ctrl')]
            
            if axhline:
                y_threshold = np.percentile(df_hour_ctrl[col_name], pltconfig.percentile)

            for stim in stim_list:
                df_stim = df_hour[df_hour['stimulation'] == stim]
                if df_stim.empty:
                    print(f"No data for {stim}")
                    continue

                plt.figure(figsize=(8,6))
                if axhline:
                    plt.axhline(
                            y=y_threshold,
                            linestyle='--',
                            linewidth=1.5,
                            color='gray', 
                            alpha=0.8,
                            label=f'Threshold : {pltconfig.percentile} % (y = {y_threshold})'
                        )
                    filename = f"{paths.outdir_scatterplot}/{date}_scatter_Nuclear Area vs {target_name}_{hour}h({stim_label})_threshold.png"
                else:
                    filename = f"{paths.outdir_scatterplot}/{date}_scatter_Nuclear Area vs {target_name}_{hour}h({stim_label}).png"
                    
                for i, si in enumerate(siRNAs):
                    df_sub = df_stim[df_stim['si'] == si]
                    sns.scatterplot(
                        data=df_sub,
                        x='Normalized_Area_Nucleus',
                        y=col_name,
                        label=f"{si}, {stim}",
                        color=color_dict.get((si, stim), 'gray'),
                        marker=marker_dict.get(stim, 'o'),
                        s=25,
                        alpha=0.8
                    )

                    if axhline and len(df_sub) > 0:
                        n_total = len(df_sub)
                        n_above = (df_sub[col_name] > y_threshold).sum()
                        perc_above = n_above / n_total * 100
                        plt.text(
                            x=0.02,
                            y=0.98 - i * 0.05, 
                            s=f"{perc_above:.1f} %",
                            ha='left',
                            va='top',
                            transform=plt.gca().transAxes,
                            fontsize=18,
                            fontweight='bold',
                            color=color_dict.get((si, stim), 'gray')
                        )

                plt.xlabel('Normalized Nuclear Area (a.u.)', fontsize=14)
                plt.ylabel(ylabel, fontsize=14)
                plt.title(f'{target_name} Intensity - Nuclear Area ({hour} h)', fontsize=18)
                plt.legend(
                    title='',
                    frameon=False,
                    loc='upper right',
                    fontsize=12
                )
                plt.xlim(xlim)
                plt.ylim(ylim)
                plt.text(x=0.98, y=-0.1, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                        fontsize=10,color='black',alpha=1)
                plt.tight_layout()
                plt.savefig(filename, dpi=300)
                plt.close()


def violin_plot_nuc(df, plot_type:str, date, ylim=None, n=1000):
    df = normalize(df)
    augment_0hr(df)

    if plot_type == 'total':
        col_name = 'Normalized_Total_DAPI_Intensity'
        ylabel = "Relative DAPI Intensity (a.u.)"
        title = "Total Nuclear Intensity"
        if ylim is None:
            ylim = (-0.2, 5)

    elif plot_type == 'mean':
        col_name = 'Normalized_Mean_DAPI_Intensity'
        ylabel = "Relative DAPI Intensity per Nuclear Area(a.u.)"
        title = "Mean Nuclear Intensity"
        if ylim is None:
            ylim = (-0.2, 5)

    elif plot_type == 'area':
        col_name = 'Normalized_Area_Nucleus'
        ylabel = "Normalized Nuclear Area(a.u.)"
        title = "Nuclear Area"
        if ylim is None:
            ylim = (-0.2, 5)
    
    else:
        raise ValueError("intensity_type must be 'total' or 'mean' or 'area'")
 
    palette_condition = {f"{si}, {stim}": color for (si, stim), color in pltconfig.color_dict.items()}
    time_points = pltconfig.plt_time_points

    for hour in time_points:
        df_hour = df[df['hours'] == hour]
        print(f'{hour}h : ', len(df_hour))

        plt.figure(figsize=(8,6))
        filename = f"{paths.outdir_violinplot}/{date}_Nucleus_violin_{plot_type}_{hour}h.png"

        df_sampled = (
            df_hour.groupby(['si', 'stimulation'], group_keys=False)
            .apply(lambda x: x.sample(min(len(x), n)))
            .reset_index(drop=True)
        )

        df_sampled['condition'] = df_sampled['si'] + ", " + df_sampled['stimulation']

        sns.violinplot(
            data=df_sampled,
            x='condition',
            y=col_name,
            hue='condition',           
            palette=palette_condition,
            inner='box',
            legend=False               
        )
        plt.text(x=1, y=-0.28, s=f"(n = {n})", ha='right', va='bottom', transform=plt.gca().transAxes, 
                 fontsize=10,color='black',alpha=1)

        plt.title(f'{title} ({hour}h)', fontsize=16)
        plt.xlabel('')
        plt.ylabel(ylabel, fontsize=14)
        plt.ylim(ylim)
        plt.xticks(rotation=30, fontsize=12)  
        plt.tight_layout()
        plt.savefig(filename, dpi=300)
        plt.close()


def barplot_cell_count(df, date, normalize=True, ylim=None, n=None, order=None, color=None):
    df = normalize_cell_count(df, base_hours=0)
    augment_0hr(df)

    if ylim == None:
        ylim = (0,6)
    if n == None:
        n = pltconfig.n_ROI
    if order == None:
        order = pltconfig.order
    if color == None:
        color = pltconfig.color_siRNAs
    time_points = pltconfig.plt_time_series


    for hour in time_points:
        subset = df[df['hours'] == hour]

        if normalize:
            subset = normalize_cell_count(subset, base_hours=hour)

            subset = subset.groupby(['si', 'stimulation']).agg(
                mean_count=('Normalized_ROI_Count', 'mean'),
                se_count=('Normalized_ROI_Count', lambda x: x.std(ddof=1) / np.sqrt(len(x)))
                ).reset_index()
            filename = f"{date}_Normalized_CellCount_barplot ({hour}h).png"
            
        else:
            subset = subset.groupby(['si', 'stimulation']).agg(
                mean_count=('ROI_Count', 'mean'),
                se_count=('ROI_Count', lambda x: x.std(ddof=1) / np.sqrt(len(x)))
                ).reset_index()
            filename = f"{date}_CellCount_barplot ({hour}h).png"


        plt.figure(figsize=(8, 6))
        ax = sns.barplot(
            data=subset,
            x='stimulation',
            y='mean_count',
            hue='si',
            palette=color,
            order=order,
            errorbar=None
        )

        for patch, err in zip(ax.patches, subset['se_count']):
            x = patch.get_x() + patch.get_width() / 2
            y = patch.get_height()
            if np.isnan(y) or np.isnan(err):
                continue
            ax.errorbar(x, y, yerr=err, fmt='none', ecolor=(0, 0, 0, 0.9), capsize=3, lw=1)

        plt.ylim(ylim)
        plt.title(f"Cell Count ({hour}h after stimulations)", fontsize=18)
        plt.xlabel(None)
        plt.xticks(rotation=45, ha='right', fontsize=14)
        plt.yticks(fontsize=12)
        plt.ylabel("Relative Cell Count (a.u.)", fontsize=14)
        plt.legend(title=None, fontsize=12, loc='upper right', frameon=False)

        plt.tight_layout()

        save_path = os.path.join(paths.outdir_cellcount, filename)
        plt.savefig(save_path, dpi=300)
        plt.close()


