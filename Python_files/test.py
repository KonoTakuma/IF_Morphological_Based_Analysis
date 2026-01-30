from .config import ExperimentConfig_Operetta
from scipy.stats import ttest_ind
import sys

config = ExperimentConfig_Operetta()

def t_test(df, target_name, test_target, si='si IκBα',stimulation='Global', output_file=None):
    
    hours = config.time_points
    if output_file:
        f = open(output_file, 'w', encoding='utf-8')
        sys.stdout = f
    
    if stimulation == 'Global':
        stim_conditions = [v for v in config.columns.values() if v is not None]
    elif stimulation in config.columns.values():
        stim_conditions = [stimulation]
    else:
        raise ValueError("The stimulation is not found in stimulation dictionaries.")
    
    if test_target in ['area', 'Area']:
        row = 'area'
        print(f't-test : area')
    elif test_target in ['total', 'total_intensity']:
        row = 'total_intensity'
        print(f't-test : {target_name} total expression')
    elif test_target in ['mean', 'mean_intensity']:
        row = 'mean_intensity'
        print(f't-test : {target_name} expression per nuclear area')
    else:
        raise ValueError("target_type must be 'total(_intensity)' or 'mean(_intensity) or area.")

    print('')
    for hour in hours:
        print(f'▶︎ {hour} h')
        p_005, p_001, p_ns = [], [], []
        print(f'( Ctrl vs. {si} )')
        for stim in stim_conditions:
            df1 = df[(df['hours'] == hour) &
                     (df['si'] == 'Ctrl') &
                     (df['stimulation'] == stim)]
            df2 = df[(df['hours'] == hour) &
                     (df['si'] == si) &
                     (df['stimulation'] == stim)]
            t_stat, p_val = ttest_ind(df1[row], df2[row], equal_var=False)
            print(f"{stim}: p = {p_val:.4e}, t = {t_stat:.4e}")
            if p_val < 0.01:
                p_001.append(stim)
            elif 0.01 < p_val < 0.05:
                p_005.append(stim)
            else:
                p_ns.append(stim)
        print('')
        if p_001:
            print(f'p<0.01 : {p_001}')
        if p_005:
            print(f'p<0.05 : {p_005}')
        if p_ns:
            print(f'N.S. : {p_ns}')
        print('')
            

        p_005, p_001, p_ns = [], [], []

        for stim in stim_conditions:
            df_ctrl_ctrl = df[(df['hours'] == hour) &
                     (df['si'] == 'Ctrl') &
                     (df['stimulation'] == 'Ctrl')]
            df_si_ctrl = df[(df['hours'] == hour) &
                     (df['si'] == si) &
                     (df['stimulation'] == 'Ctrl')]
            df_ctrl_stim = df[(df['hours'] == hour) &
                     (df['si'] == 'Ctrl') &
                     (df['stimulation'] == stim)]
            df_si_stim = df[(df['hours'] == hour) &
                     (df['si'] == si) &
                     (df['stimulation'] == stim)]
            try:
                t_ctrl, p_ctrl = ttest_ind(df_ctrl_ctrl[row], df_ctrl_stim[row], equal_var=False)
                t_si, p_si = ttest_ind(df_si_ctrl[row], df_si_stim[row], equal_var=False)
            except ValueError:
                print(f"{stim}: The data was not enough.）")
                continue
            
            print(f"( Ctrl vs {stim} )")
            print(f"si Ctrl : p = {p_ctrl:.4e}, t = {t_ctrl:.4f}")
            print(f"{si}: p = {p_si:.4e}, t = {t_si:.4f}")

            if p_ctrl < 0.01 and p_si < 0.01:
                p_001.append(stim)
            elif p_ctrl < 0.05 and p_si < 0.05:
                p_005.append(stim)
            else:
                p_ns.append(stim)
        print('')
        if p_001:
            print(f'p<0.01 : {p_001}')
        if p_005:
            print(f'p<0.05 : {p_005}')
        if p_ns:
            print(f'N.S. : {p_ns}')
        print('')
    
    if output_file:
        f.close()
        sys.stdout = sys.__stdout__