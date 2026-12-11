import numpy as np 
from scipy.optimize import fsolve
import pandas as pd 


# DESIGN DIMENSIONS (ALL IN METERS) 
AB = 0.5 
BC = 0.75
AD = 0.75 
DE = 0.5
EF = 0.75 
DF = DE + EF 
CE = (AB ** 2 + DE ** 2) ** 0.5 
AC = (AB ** 2 + BC ** 2) ** 0.5 

class Position:

    def __init__(self, angle_DE):
        """Initialize a position solver to determine the displacements of the
        mechanism for a given orientation angle of segment DE.
        """

        # Dictionnary storing all the displacement vectors 
        self.vecs: dict[str, np.ndarray] = {}

        # Fixed vectors 
        self.vecs["R_C/A"] = np.array([AB,-BC, 0]) 
        self.vecs["R_B/A"] = np.array([AB, 0, 0]) 
        self.vecs["R_D/E"] = np.array([np.cos(angle_DE), np.sin(angle_DE), 0]) * DE 
        self.vecs["R_F/D"] = -np.array([np.cos(angle_DE), np.sin(angle_DE), 0]) * DF

        # Solving for R_EC and R_AD vectors using loop 1 
        angle_EC, angle_AD, _ = fsolve(self.loop1, [np.pi * 1.25, np.pi / 2, 0])
        self.vecs["R_E/C"] = np.array([np.cos(angle_EC), np.sin(angle_EC), 0]) * CE 
        self.vecs["R_A/D"] = np.array([np.cos(angle_AD), np.sin(angle_AD), 0]) * AD  

        # Solving for R_DB using loop 2 
        angle_DB, magnitude_DB, _ = fsolve(self.loop2, [np.pi * 1.25, AC, 0])
        self.vecs["R_D/B"] = np.array([np.cos(angle_DB), np.sin(angle_DB), 0]) * magnitude_DB

    def loop1(self, x):
        angle_EC, angle_AD, _ = x 
        r_EC = np.array([np.cos(angle_EC), np.sin(angle_EC), 0]) * CE 
        r_AD = np.array([np.cos(angle_AD), np.sin(angle_AD), 0]) * AD 
        return self.vecs["R_C/A"] + r_EC + self.vecs["R_D/E"] + r_AD

    def loop2(self, x): 
        angle_DB, magnitude_DB, _ = x 
        r_DB = np.array([np.cos(angle_DB), np.sin(angle_DB), 0]) * magnitude_DB
        return self.vecs["R_B/A"] + r_DB + self.vecs["R_A/D"]

    def tabulate(self): 
        
        data = []
        for k, v in self.vecs.items():
            m = np.linalg.norm(v)
            o = np.degrees(np.arctan2(v[1], v[0]))
            data.append({"Name":k, "Magnitude":m, "Orientation":o, "X":v[0], "Y":v[1], "Z":v[2]})
        
        return pd.DataFrame(data)

