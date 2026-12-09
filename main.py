from kinematics import Position, Velocity, Acceleration
from kinetics import Forces, Link, Wheel
from math import pi 
import numpy as np 
import os 

# ALL UNITS ARE STANDARD INTERNATIONAL UNITS (i.e., kg, N, m, s)

def rad(x):
    return x * pi / 180 

angles = [0, 30, 60, 90]
piston_retraction_speed = -22.795e-3


for angle in angles: 
    p = Position(rad(angle))
    v = Velocity(p, piston_retraction_speed)
    a = Acceleration(p, v)

    l4 = Link(3.705, 0.193, a.vecs["A_G4"], a.vecs["AL_4"])
    l5 = Link(3.503, 0.163, a.vecs["A_G5"], a.vecs["AL_5"])
    l6 = Link(6.035, 0.839, a.vecs["A_G6"], a.vecs["AL_6"])
    w = Wheel(12.5, a.vecs["A_F"])

    f = Forces(p, [l4, l5, l6], w)
    print(f.x)

    if os.path.exists(f"output/{angle}.txt"):
        os.remove(f"output/{angle}.txt")

    p.save(f"output/{angle}.txt")
    v.save(f"output/{angle}.txt")
    a.save(f"output/{angle}.txt")
    