from kinematics import Position, Velocity, Acceleration
from kinetics import Forces, Link, Wheel
from math import pi, radians 
from pathlib import Path

# Selected Position 
angles = [0, 30, 60, 90]

piston_retraction_speed = -22.795e-3


for angle in angles: 
    p = Position(radians(angle))
    v = Velocity(p, piston_retraction_speed)
    a = Acceleration(p, v)

    l4 = Link(3.705, 0.193, a.vecs["A_G4"], a.vecs["AL_4"])
    l5 = Link(3.503, 0.163, a.vecs["A_G5"], a.vecs["AL_5"])
    l6 = Link(6.035, 0.839, a.vecs["A_G6"], a.vecs["AL_6"])
    w = Wheel(21.54, a.vecs["A_F"])

    f = Forces(p, [l4, l5, l6], w)

    print(p.tabulate().head())
    print(v.tabulate().head())
    print(a.tabulate().head())
    print(f.tabulate().head())

    folder = Path(f"output/{angle + 180}")
    folder.mkdir(exist_ok=True)

    p.tabulate().to_csv(f"output/{angle + 180}/position.csv")
    v.tabulate().to_csv(f"output/{angle + 180}/velocity.csv")
    a.tabulate().to_csv(f"output/{angle + 180}/acceleration.csv")
    f.tabulate().to_csv(f"output/{angle + 180}/force.csv")
        

    