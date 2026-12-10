import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.patheffects as patheffects
import numpy as np
from position import Position


# Obtain position from 0 to 90 degrees
positions = [Position(np.radians(i)) for i in range(0, 91)]

# Draw 35 degree position
pos = positions[36]
A = np.array([1000, 1000])
B = A + pos.vecs["R_B/A"][:2]
C = A + pos.vecs["R_C/A"][:2]
D = A - pos.vecs["R_A/D"][:2]
E = C + pos.vecs["R_E/C"][:2]
F = D + pos.vecs["R_F/D"][:2]

# Obtain the path coordinates
pathx, pathy = zip(*[A - x.vecs["R_A/D"][:2] + x.vecs["R_F/D"][:2] for x in positions])

# Drag the figure
fig, ax = plt.subplots()

ax.set_aspect("equal", adjustable="box")

ax.plot(
    [B[0], (B[0] + D[0]) / 2], [B[1], (B[1] + D[1]) / 2], color="black", linewidth=5
)
ax.plot([D[0], B[0]], [D[1], B[1]], marker="o", c="black")
ax.plot([A[0], D[0]], [A[1], D[1]], marker="o", c="black")
ax.plot([D[0], F[0]], [D[1], F[1]], marker="o", c="black")
ax.plot([C[0], E[0]], [C[1], E[1]], marker="o", c="black")
ax.plot(pathx, pathy, ls="--", c="black")

ax.plot(
    [A[0], B[0]],
    [A[1], B[1]],
    c="black",
    path_effects=[patheffects.withTickedStroke(angle=135, spacing=7, length=0.8)],
)
ax.plot(
    [B[0], C[0]],
    [B[1], C[1]],
    c="black",
    path_effects=[patheffects.withTickedStroke(angle=45, spacing=7, length=0.8)],
)

wheel = patches.Circle(F, 0.381, fill=False, linewidth=4, edgecolor="black")
ax.add_patch(wheel)
ax.set_xticks([])
ax.set_yticks([])
ax.set_xlabel("Position, X", fontsize=12)
ax.set_ylabel("Position, Y", fontsize=12)


plt.savefig("./output/path.png", dpi=600, bbox_inches="tight")
