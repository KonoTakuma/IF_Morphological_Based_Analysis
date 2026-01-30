class PlotConfig:
    def __init__(self):
        self.siRNAs = ['Ctrl', 'si IκBα']
        self.plt_time_points = [24, 48, 72]
        self.plt_time_series = [0,24, 48, 72]
        #self.ylim_bar_area = (0.6, 1.6)
        #self.ylim_bar_intensity = (0, 1.2)
        #self.ylim_line_area = (0.85, 1.55)
        #self.ylim_line_intensity = (0, 1.6)
        #self.xlim_scatter = (-0.1, 4)
        #self.ylim_scatter = (-0.1, 8)
        self.percentile = 60
        self.n_ROI = 1000
        
        self.order = [
            "Ctrl", "TNFα 1 ng/ml", "TNFα 10 ng/ml", "Olaparib", "Etoposide",
            "Hydroxyurea", "Palbociclib", "BSO", "2-DG"
        ]

        self.order_TNF = [
            "Ctrl", "TNFα 1 ng/ml", "TNFα 10 ng/ml"
        ]

        self.order_others = [
            "Ctrl", "Olaparib", "Etoposide",
            "Hydroxyurea", "Palbociclib", "BSO", "2-DG"
        ]
        
        self.marker_dict = {
            'Ctrl': 'o',
            'TNFα 10 ng/ml': 'o'
        }
        self.color_siRNAs = {
            "Ctrl": "salmon",
            "si IκBα": "royalblue",
        }
        self.color_TNF = {
            "Ctrl": "salmon",
            "TNFα 1 ng/ml": "darkred",
            "TNFα 10 ng/ml": "darkred"
        }
        self.color_dict1 = {
            ('Ctrl', 'Ctrl'): 'salmon',
            ('Ctrl', 'TNFα 10 ng/ml'): 'darkred',
            ('si IκBα', 'Ctrl'): 'royalblue',
            ('si IκBα', 'TNFα 10 ng/ml'): 'darkblue',
            ('Ctrl', 'Palbociclib'): 'darkred',
            ('si IκBα', 'Palbociclib'): 'darkblue',
            
        }

        self.color_dict = {
            ('Ctrl', 'Ctrl'): 'salmon',
            ('si IκBα', 'Ctrl'): 'royalblue',

            ('Ctrl', 'TNFα 1 ng/ml'): 'darkred',
            ('si IκBα', 'TNFα 1 ng/ml'): 'darkblue',
            ('Ctrl', 'TNFα 10 ng/ml'): 'darkred',
            ('si IκBα', 'TNFα 10 ng/ml'): 'darkblue',

            ('Ctrl', 'Olaparib'): 'darkred',
            ('si IκBα', 'Olaparib'): 'darkblue',
            ('Ctrl', 'Etoposide'): 'darkred',
            ('si IκBα', 'Etoposide'): 'darkblue',
            ('Ctrl', 'Hydroxyurea'): 'darkred',
            ('si IκBα', 'Hydroxyurea'): 'darkblue',
            ('Ctrl', 'Palbociclib'): 'darkred',
            ('si IκBα', 'Palbociclib'): 'darkblue',
            ('Ctrl', 'BSO'): 'darkred',
            ('si IκBα', 'BSO'): 'darkblue',
            ('Ctrl', '2-DG'): 'darkred',
            ('si IκBα', '2-DG'): 'darkblue'
        }
