"""Regge's equation for the regular meshes of the 3-sphere, as a check that the background is a solution.

In three dimensions the action is  sum over edges of (length x missing angle)  -  Lambda x volume. All edges of a
regular mesh are alike, so one equation remains:  (number of edges) x (missing angle) = Lambda x dV/dl.
The round sphere through the vertices has Lambda = 1 / R^2 (textbook, used as a guide only).

Run time: 1 s.   python3 regge.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
PHI = (1 + 5 ** 0.5) / 2
tet = math.acos(1 / 3)                  # angle between two faces of a regular tetrahedron
# name: (edges, cells round an edge, angle of a cell at the edge, cells, volume of a cell for edge 1, radius for edge 1)
MESH = {"5-cell": (10, 3, tet, 5, 1 / (6 * 2 ** 0.5), (2 / 5) ** 0.5),
        "16-cell": (24, 4, tet, 16, 1 / (6 * 2 ** 0.5), 1 / 2 ** 0.5),
        "8-cell": (32, 3, math.pi / 2, 8, 1.0, 1.0),
        "24-cell": (96, 3, math.acos(-1 / 3), 24, 2 ** 0.5 / 3, 1.0),
        "600-cell": (720, 5, tet, 600, 1 / (6 * 2 ** 0.5), PHI)}
res = {}
for name, (edges, n, angle, cells, vol, radius) in MESH.items():
    missing = 2 * math.pi - n * angle
    lam = edges * missing / (3 * cells * vol)            # Lambda x l^2
    res[name] = dict(missing_angle_at_an_edge=missing, Lambda_l2_mesh=lam, Lambda_l2_round_sphere=1 / radius ** 2,
                     ratio=lam * radius ** 2)
    print(f"{name}: missing angle {missing:.5f}, Lambda l^2 = {lam:.4f} on the mesh, {1 / radius ** 2:.4f} for the round sphere, ratio {lam * radius ** 2:.3f}")
json.dump(res, open(os.path.join(HERE, "regge.json"), "w"), indent=1)
