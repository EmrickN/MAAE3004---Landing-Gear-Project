from math import sin, cos, pi
import numpy as np
from kinematics.position import Position
import pandas as pd 


class Link:
    def __init__(
        self,
        m: float,
        j: float,
        a: np.ndarray,
        al: np.ndarray,
    ):
        """
        Initialize a new link given the link mass (m), mass moment of inertia (J),
        center of mass acceleration (a), angular acceleration (al).
        """
        self.m = m
        self.j = j
        self.a = a
        self.al = al


class Wheel:
    def __init__(self, m: float, a: np.ndarray):
        """
        Initialize a new wheel as a point mass given the wheel mass (m),
        and the wheel acceleration (a).
        """
        self.m = m
        self.a = a


class Forces:

    def __init__(self, p: Position, links: list[Link], w: Wheel):
        """
        Initialize a new solution for the kinetic analysis of the mechanism
        given the position, links, acute angle of link 3 from the horizontal
        axis (t3), the wheel.
        Works by solving the matrix given by the sum of forces and moments on each link.
        """

        l4, l5, l6 = links

        # X = [F:0, Ax:1, Ay:2, Cx:3, Cy:4, Dx:5, Dy:6, Ex:7, Ey:8]

        # Member 4
        fa = np.arctan2(-p.vecs["R_D/B"][1], -p.vecs["R_D/B"][0])
        fax, fay = cos(fa), sin(fa)
        r_AG4 = p.vecs["R_A/D"] / 2
        r_DG4 = -r_AG4

        max = np.cross(r_AG4, [1, 0, 0])[2]
        may = np.cross(r_AG4, [0, 1, 0])[2]
        mdx = np.cross(r_DG4, [1, 0, 0])[2]
        mdy = np.cross(r_DG4, [0, 1, 0])[2]
        mf = np.cross(r_DG4, [fax, fay, 0])[2]

        fx4 = np.array([fax, 1, 0, 0, 0, 1, 0, 0, 0])
        fy4 = np.array([fay, 0, 1, 0, 0, 0, 1, 0, 0])
        mg4 = np.array([mf, max, may, 0, 0, mdx, mdy, 0, 0])
        a4 = np.array([fx4, fy4, mg4])
        b4 = np.array([l4.m * l4.a[0], l4.m * l4.a[1], l4.j * l4.al[2]])

        # Member 5
        r_EG5 = p.vecs["R_E/C"] / 2
        r_CG5 = -r_EG5

        mcx = np.cross(r_CG5, [1, 0, 0])[2]
        mcy = np.cross(r_CG5, [0, 1, 0])[2]
        mex = np.cross(r_EG5, [1, 0, 0])[2]
        mey = np.cross(r_EG5, [0, 1, 0])[2]

        fx5 = np.array([0, 0, 0, 1, 0, 0, 0, 1, 0])
        fy5 = np.array([0, 0, 0, 0, 1, 0, 0, 0, 1])
        mg5 = np.array([0, 0, 0, mcx, mcy, 0, 0, mex, mey])
        a5 = np.array([fx5, fy5, mg5])
        b5 = np.array([l5.m * l5.a[0], l5.m * l5.a[1], l5.j * l5.al[2]])

        # Member 6
        r_FG6 = p.vecs["R_F/D"] / 2
        r_DG6 = -r_FG6
        r_EG6 = r_DG6 - p.vecs["R_D/E"]

        mdx = np.cross(r_DG6, [-1, 0, 0])[2]
        mdy = np.cross(r_DG6, [0, -1, 0])[2]
        mex = np.cross(r_EG6, [-1, 0, 0])[2]
        mey = np.cross(r_EG6, [0, -1, 0])[2]
        miw = np.cross(r_FG6, w.m * w.a)[2]

        fx6 = np.array([0, 0, 0, 0, 0, -1, 0, -1, 0])
        fy6 = np.array([0, 0, 0, 0, 0, 0, -1, 0, -1])
        mg6 = np.array([0, 0, 0, 0, 0, mdx, mdy, mex, mey])

        a6 = [fx6, fy6, mg6]
        b6 = [
            l6.m * l6.a[0] + w.m * w.a[0],
            l6.m * l6.a[1] + w.m * w.a[1],
            l6.j * l6.al[2] + miw,
        ]

        # Matrix
        a = np.concatenate([a4, a5, a6])
        b = np.concatenate([b4, b5, b6])

        # Solve Matrix
        self.x = np.linalg.solve(a, b)

    def tabulate(self): 

        labels = ["F", "Ax", "Ay", "Cx", "Cy", "Dx", "Dy", "Ex", "Ey"]
        data = [{label:x for x, label in zip(self.x, labels)}]   
        return pd.DataFrame(data)
