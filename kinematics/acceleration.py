import numpy as np 
from scipy.optimize import fsolve
from .position import Position
from .velocity import Velocity


class Acceleration:

    def __init__(self, pos: Position, vel: Velocity):
        """Initialize an acceleration solver to determine the accelerations of the
        mechanism for a given position solution (p), velocity solution (v) and a pistion 
        retraction speed (vi).
        """

        self.pos = pos 
        self.vel = vel 

        # Dictionnary storing all the acceleration vectors 
        self.vecs: dict[str, np.ndarray] = {}

        # Solving for the fixed accelerations (normal and coriolis) of loop 2 
        r_DB = self.pos.vecs["R_D/B"]
        w2 = self.vel.vecs["AV_2"]
        v_DB_rel = self.vel.vecs["(V_D/B)rel"]
        self.vecs["AN_D/B"] = np.cross(w2, np.cross(w2, r_DB))
        self.vecs["AC_D/B"] = 2 * np.cross(w2, v_DB_rel)

        r_AD = self.pos.vecs["R_A/D"]
        w4 = self.vel.vecs["AV_4"]
        self.vecs["AN_A/D"] = np.cross(w4, np.cross(w4, r_AD))

        # Solving loop 2
        magnitude_aa2, magnitude_aa4, _ = fsolve(self.loop2, [0, 0, 0])
        self.vecs["AL_2"] = np.array([0, 0, magnitude_aa2])
        self.vecs["AL_4"] = np.array([0, 0, magnitude_aa4])
        r_DB = self.pos.vecs["R_D/B"]
        r_AD = self.pos.vecs["R_A/D"]
        self.vecs["AT_D/B"] = np.cross(self.vecs["AL_2"], r_DB)
        self.vecs["AT_A/D"] = np.cross(self.vecs["AL_4"], r_AD)

        # Solving for the fixed normal accelerations of loop 1 
        r_EC = self.pos.vecs["R_E/C"]
        w5 = self.vel.vecs["AV_5"]
        self.vecs["AN_E/C"] = np.cross(w5, np.cross(w5, r_EC))

        r_DE = self.pos.vecs["R_D/E"]
        w6 = self.vel.vecs["AV_6"]
        self.vecs["AN_D/E"] = np.cross(w6, np.cross(w6, r_DE))

        # Solving loop 1
        magnitude_aa5, magnitude_aa6, _ = fsolve(self.loop1, [0, 0, 0])
        self.vecs["AL_5"] = np.array([0, 0, magnitude_aa5])
        self.vecs["AL_6"] = np.array([0, 0, magnitude_aa6])
        r_EC = self.pos.vecs["R_E/C"]
        r_DE = self.pos.vecs["R_D/E"]
        self.vecs["AT_E/C"] = np.cross(self.vecs["AL_5"], r_EC)
        self.vecs["AT_D/E"] = np.cross(self.vecs["AL_6"], r_DE)

        # Solving for the absolute accelerations 
        self.vecs["A_A"] = np.zeros(3)
        self.vecs["A_B"] = np.zeros(3)
        self.vecs["A_C"] = np.zeros(3)
        self.vecs["A_D"] = -(self.vecs["AN_A/D"] + self.vecs["AT_A/D"])
        self.vecs["A_E"] = self.vecs["AN_E/C"] + self.vecs["AT_E/C"]

        r_FD = self.pos.vecs["R_F/D"] 
        self.vecs["A_F"] = self.vecs["A_D"] + np.cross(w6, np.cross(w6, r_FD)) + np.cross(self.vecs["AL_6"], r_FD)

        self.vecs["A_G4"] = self.vecs["A_D"] / 2 
        self.vecs["A_G5"] = self.vecs["A_E"] / 2
        self.vecs["A_G6"] = self.vecs["A_D"] + np.cross(w6, np.cross(w6, r_FD)) / 2 + np.cross(self.vecs["AL_6"], r_FD) / 2


    def loop2(self, x): 
        magnitude_aa2, magnitude_aa4, _ = x
        aa2 = np.array([0, 0, magnitude_aa2])
        aa4 = np.array([0, 0, magnitude_aa4])
        r_DB = self.pos.vecs["R_D/B"]
        r_AD = self.pos.vecs["R_A/D"]
        at_DB = np.cross(aa2, r_DB)
        at_AD = np.cross(aa4, r_AD)
        return self.vecs["AN_D/B"] + at_DB + self.vecs["AC_D/B"] + self.vecs["AN_A/D"] + at_AD 

    def loop1(self, x): 
        magnitude_aa5, magnitude_aa6, _ = x
        aa5 = np.array([0, 0, magnitude_aa5])
        aa6 = np.array([0, 0, magnitude_aa6])
        r_EC = self.pos.vecs["R_E/C"]
        r_DE = self.pos.vecs["R_D/E"]
        at_EC = np.cross(aa5, r_EC)
        at_DE = np.cross(aa6, r_DE)
        return self.vecs["AN_E/C"] + at_EC + self.vecs["AN_D/E"] + at_DE + self.vecs["AN_A/D"] + self.vecs["AT_A/D"] 

    def display(self):
        print("-"*40, "acceleration", "-"*40)
        for name, value in self.vecs.items(): 
            if name.startswith("AL"): 
                print(f"{name}: {value}")
            else: 
                norm = np.linalg.norm(value)
                ang = np.degrees(np.arctan2(value[1], value[0]))
                print(f"{name}: {value} \t {norm} at {ang}")

    def save(self, filename):
        with open(filename, "a") as f:
            f.write("-"*40 + "Accelerations" + "-"*40 + "\n")
            for name, value in self.vecs.items(): 
                if name.startswith("AL"): 
                    f.write(f"{name}: {value} \n")
                else: 
                    norm = np.linalg.norm(value)
                    ang = np.degrees(np.arctan2(value[1], value[0]))
                    f.write(f"{name}: {value} \t {norm} at {ang} \n")
