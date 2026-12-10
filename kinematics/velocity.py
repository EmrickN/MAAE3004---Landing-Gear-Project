import numpy as np 
from scipy.optimize import fsolve
from .position import Position


class Velocity: 

    def __init__(self, p: Position, vi: float):
        """Initialize a velocity solver to determine the velocities of the
        mechanism for a given position solution (p) and a pistion retraction speed (vi).
        """

        self.p = p

        # Dictionnary storing all the velocity vectors 
        self.vecs: dict[str, np.ndarray] = {}

        # Vectorizing the relative translational pistion velocity 
        r_DB = self.p.vecs["R_D/B"]
        u_DB = r_DB / np.linalg.norm(r_DB)
        self.vecs["(V_D/B)rel"] = u_DB * vi 

        # Solving for loop 2 
        magnitude_w2, magnitude_w4, _ = fsolve(self.loop2, [0, 0, 0])
        self.vecs["AV_2"] = np.array([0, 0, magnitude_w2])
        self.vecs["AV_4"] = np.array([0, 0, magnitude_w4])
        r_DB = self.p.vecs["R_D/B"]
        r_AD = self.p.vecs["R_A/D"]
        self.vecs["V_D/B"] = np.cross(self.vecs["AV_2"], r_DB) + self.vecs["(V_D/B)rel"] 
        self.vecs["V_A/D"] = np.cross(self.vecs["AV_4"], r_AD) 

        # Solving for loop 1 
        magnitude_w5, magnitude_w6, _ = fsolve(self.loop1, [0, 0, 0]) 
        self.vecs["AV_5"] = np.array([0, 0, magnitude_w5])
        self.vecs["AV_6"] = np.array([0, 0, magnitude_w6])
        r_EC = self.p.vecs["R_E/C"]
        r_DE = self.p.vecs["R_D/E"]
        self.vecs["V_E/C"] = np.cross(self.vecs["AV_5"], r_EC) 
        self.vecs["V_D/E"] = np.cross(self.vecs["AV_6"], r_DE) 

        # Solving for the absolute velocities 
        self.vecs["V_A"] = np.zeros(3)
        self.vecs["V_B"] = np.zeros(3)
        self.vecs["V_C"] = np.zeros(3)
        self.vecs["V_D"] = - self.vecs["V_A/D"]
        self.vecs["V_E"] = self.vecs["V_E/C"]
        self.vecs["V_F"] = self.vecs["V_D"] + np.cross(self.vecs["AV_6"], self.p.vecs["R_F/D"])


    def loop2(self, x):
        magnitude_w2, magnitude_w4, _ = x 
        w2 = np.array([0, 0, magnitude_w2])
        w4 = np.array([0, 0, magnitude_w4])
        r_DB = self.p.vecs["R_D/B"]
        r_AD = self.p.vecs["R_A/D"]
        v_DB = np.cross(w2, r_DB) + self.vecs["(V_D/B)rel"] 
        v_AD = np.cross(w4, r_AD) 
        return v_DB + v_AD

    def loop1(self, x): 
        magnitude_w5, magnitude_w6, _ = x 
        w5 = np.array([0, 0, magnitude_w5])
        w6 = np.array([0, 0, magnitude_w6])
        r_EC = self.p.vecs["R_E/C"]
        r_DE = self.p.vecs["R_D/E"]
        v_EC = np.cross(w5, r_EC) 
        v_DE = np.cross(w6, r_DE) 
        return v_EC + v_DE + self.vecs["V_A/D"]

    def display(self): 
        print("-"*40, "Velocities", "-"*40)
        for name, value in self.vecs.items(): 
            if name.startswith("AV"): 
                print(f"{name}: {value}")
            else: 
                norm = np.linalg.norm(value)
                ang = np.degrees(np.arctan2(value[1], value[0]))
                print(f"{name}: {value} \t {norm} at {ang}")

    def save(self, filename):
        with open(filename, "a") as f:
            f.write("-"*40 + "Velocities" + "-"*40 + "\n")
            for name, value in self.vecs.items(): 
                if name.startswith("AV"): 
                    f.write(f"{name}: {value} \n")
                else: 
                    norm = np.linalg.norm(value)
                    ang = np.degrees(np.arctan2(value[1], value[0]))
                    f.write(f"{name}: {value} \t {norm} at {ang} \n")
            

