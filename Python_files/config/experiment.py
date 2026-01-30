class ExperimentConfig_INCellAnalyzer:
    def __init__(self):
        self.siRNAs = ['Ctrl', 'si IκBα']
        self.stimulations = [
            "Ctrl", "TNFα 10 ng/ml",
        ]
        self.time_points = [0, 24, 48,72]
        self.hours_base = 0
        self.n_rep = 3
        self.n_fields = 3
        self.n_channels = 3
        self.n_wells = 54
        self.n_ROI = 1000

        self.targets = {
            'γH2AX' : 'Green1',
            'CellMask' : 'FarRed'
        }

        self.rows = {
                'A' : None,
                'B' : 'Ctrl',
                'C' : 'Ctrl',
                'D' : 'Ctrl',
                'E' : 'si IκBα',
                'F' : 'si IκBα',
                'G' : 'si IκBα',
                'H' : None
        }

        self.columns = {
            '- 01' : None,
            '- 02' : 'Ctrl',
            '- 03' : 'TNFα 10 ng/ml',
            '- 04' : None,
            '- 05' : 'Ctrl',
            '- 06' : 'TNFα 10 ng/ml',
            '- 07' : None,
            '- 08' : 'Ctrl',
            '- 09' : 'TNFα 10 ng/ml',
            '- 10' : None,
            '- 11' : None,
            '- 12' : None
        }

        self.options = {
            '- 01' : None,
            '- 02' : '15,000 cells',
            '- 03' : '15,000 cells',
            '- 04' : None,
            '- 05' : '10,000 cells',
            '- 06' : '10,000 cells',
            '- 07' : None,
            '- 08' : '5,000 cells',
            '- 09' : '5,000 cells',
            '- 10' : None,
            '- 11' : None,
            '- 12' : None
        }

    def get_time_label(self, parent_name):
        for t in self.time_points:
            if f"{t}h" in parent_name:
                return t
        return None
    
    def parse_conditions(self, name):
        import re
        match = re.search(r'([A-H])\s*-\s*(\d+)', name)
        if not match:
            return None, None, None, None

        row = match.group(1)
        col = f"- {match.group(2)}" 

        siRNA = self.rows.get(row)
        stimulation = self.columns.get(col)

        return  siRNA, stimulation
    
    def get_protein_channel(self, target_name):
        return self.targets.get(target_name, None)


class ExperimentConfig_Operetta:
    def __init__(self):
        self.siRNAs = ['Ctrl', 'si IκBα']
        self.stimulations = [
            "Ctrl", "TNFα 1 ng/ml", "TNFα 10 ng/ml", "Olaparib", "Etoposide",
            "Hydroxyurea", "Palbociclib", "BSO", "2-DG"
        ]
        self.time_points = [0, 24, 48, 72]
        self.rounds = ['R1', 'R2', 'R3', 'R4', 'R5']
        self.hours_base = 24
        self.n_rep = 3
        self.n_fields = 3
        self.n_channels = 3
        self.n_wells = 54
        self.n_ROI = 1000

        self.targets = {
            'NF-κB' : ['-ch2', 'R1'],
            'p21' : ['-ch2', 'R2'],
            'Cyclin A2' : ['-ch2', 'R3'],
            'γH2AX' : ['-ch2', 'R4'],
            'α-Tubulin' : ['-ch2', 'R5'],
            'IκBα' :['-ch3','R1'],
            'Cyclin D1' :['-ch3','R2'],
            'p53' : ['-ch3','R3'],
            'ATPAF1' : ['-ch3','R4'],
            'EdU' : ['-ch3','R5'],
        }

        self.rows = {
            'r01' : None,
            'r02' : 'Ctrl',
            'r03' : 'Ctrl',
            'r04' : 'Ctrl',
            'r05' : 'si IκBα',
            'r06' : 'si IκBα',
            'r07' : 'si IκBα',
            'r08' : None
        }

        self.columns = {
            'c01' : None,
            'c02' : 'Ctrl',
            'c03' : 'TNFα 1 ng/ml',
            'c04' : 'TNFα 10 ng/ml',
            'c05' : 'Olaparib',
            'c06' : 'Etoposide',
            'c07' : 'Hydroxyurea',
            'c08' : 'Palbociclib',
            'c09' : 'BSO',
            'c10' : '2-DG',
            'c11' : None,
            'c12' : None
        }

        self.options = {
            None
        }
    
    def get_time_label(self, parent_name):
        for t in self.time_points:
            if f"{t}h" in parent_name:
                return t
        return None
    
    def get_round_label(self, parent_name):
        for r in self.rounds:
            if f"R{r}" in parent_name:
                return r
        return None
    
    def parse_conditions(self, name):
        import re
        m = re.search(r"r(\d+)c(\d+)", name)
        if not m:
            return None, None

        row = f"r{int(m.group(1)):02d}"
        col = f"c{int(m.group(2)):02d}"

        siRNA = self.rows.get(row)
        stimulation = self.columns.get(col)

        return siRNA, stimulation
    
    def get_protein_channel(self, target_name):
        return self.targets.get(target_name, None)