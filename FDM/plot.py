import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# -------------------------------------------------
# LOAD DATA
# -------------------------------------------------

filename = "output_1.dat"

data = np.loadtxt(filename, skiprows=2)

x = data[:, 0]
y = data[:, 1]
omega = data[:, 2]
psi = data[:, 3]
U = data[:, 4]
V = data[:, 5]

# Grid size
N = 128

# Reshape data into 2D arrays
X = x.reshape(N, N)
Y = y.reshape(N, N)

W = omega.reshape(N, N)
PSI = psi.reshape(N, N)
UU = U.reshape(N, N)
VV = V.reshape(N, N)

# -------------------------------------------------
# GRID RECONSTRUCTION
# -------------------------------------------------

N = 128

x_unique = np.linspace(np.min(x), np.max(x), N)
y_unique = np.linspace(np.min(y), np.max(y), N)

X, Y = np.meshgrid(x_unique, y_unique)

# Reconstruct fields using their actual coordinates
W = griddata((x, y), omega, (X, Y), method='linear')
PSI = griddata((x, y), psi, (X, Y), method='linear')
UU = griddata((x, y), U, (X, Y), method='linear')
VV = griddata((x, y), V, (X, Y), method='linear')

# -------------------------------------------------
# 1. STREAMLINES
# -------------------------------------------------

plt.figure(figsize=(7, 6))

plt.contour(X, Y, PSI, levels=40, cmap='jet')

plt.xlabel("x")
plt.ylabel("y")
plt.title("Streamlines - Lid Driven Cavity")
plt.axis("equal")
plt.colorbar(label="Stream function")

plt.tight_layout()
plt.show()

# -------------------------------------------------
# 1. STREAMLINES WITH ARROWS
# -------------------------------------------------

plt.figure(figsize=(7, 6))

plt.streamplot(
    x_unique, y_unique,
    UU, VV,
    density=2.0,
    color=PSI,
    cmap='jet',
    linewidth=1.0,
    arrowsize=1.5
)

plt.xlabel("x")
plt.ylabel("y")
plt.title("Streamlines - Lid Driven Cavity")
plt.axis("equal")
plt.colorbar(label="Stream Function")

plt.tight_layout()
plt.show()

# -------------------------------------------------
# 2. VELOCITY VECTORS
# -------------------------------------------------

plt.figure(figsize=(7, 6))

plt.quiver(X, Y, UU, VV, scale=20, cmap='jet')

plt.xlabel("x")
plt.ylabel("y")
plt.title("Velocity Vectors - Lid Driven Cavity")
plt.axis("equal")

plt.tight_layout()
plt.show()

# -------------------------------------------------
# 2. VELOCITY MAGNITUDE CONTOURS
# -------------------------------------------------

Velocity = np.sqrt(UU**2 + VV**2)

plt.figure(figsize=(7, 6))

contour = plt.contourf(
    X, Y, Velocity,
    levels=50,
    cmap='jet'
)

plt.colorbar(contour, label="Velocity Magnitude")

plt.xlabel("x")
plt.ylabel("y")
plt.title("Velocity Magnitude Contours - Lid Driven Cavity")
plt.axis("equal")

plt.tight_layout()
plt.show()

# -------------------------------------------------
# VORTICITY LINE CONTOURS
# -------------------------------------------------

plt.figure(figsize=(7, 6))

levels = np.linspace(-70, 30, 41)

contour = plt.contour(
    X, Y, W,
    levels=levels,
    cmap='seismic',
    linewidths=1.0
)

plt.clabel(contour, inline=True, fontsize=8)
plt.colorbar(contour, label="Vorticity")

plt.xlabel("x")
plt.ylabel("y")
plt.title("Vorticity Line Contours - Lid Driven Cavity")
plt.axis("equal")

plt.tight_layout()
plt.show()
# -------------------------------------------------
# 4. CENTERLINE VELOCITY PROFILES
# -------------------------------------------------

# Ghia et al. Re = 100
ghia_y_100 = np.array([
    0.0000, 0.0547, 0.0625, 0.0703,
    0.1016, 0.1719, 0.2813, 0.4531,
    0.5000, 0.6172, 0.7344, 0.8516,
    0.9531, 0.9609, 0.9688, 0.9766, 1.0000
])

ghia_u_100 = np.array([
    0.00000, -0.03717, -0.04192, -0.04775,
    -0.06434, -0.10150, -0.15662, -0.21090,
    -0.20581, -0.13641, 0.00332, 0.23151,
    0.68717, 0.73722, 0.78871, 0.84123, 1.00000
])

# Ghia et al. Re = 400
ghia_y_400 = np.array([
    0.0000, 0.0547, 0.0625, 0.0703,
    0.1016, 0.1719, 0.2813, 0.4531,
    0.5000, 0.6172, 0.7344, 0.8516,
    0.9531, 0.9609, 0.9688, 0.9766, 1.0000
])

ghia_u_400 = np.array([
    0.00000, -0.08186, -0.09266, -0.10338,
    -0.14612, -0.24299, -0.32726, -0.17119,
    -0.11477, 0.02135, 0.16256, 0.29093,
    0.55892, 0.61756, 0.68439, 0.75837, 1.00000
])

# Ghia et al. v velocity Re = 100
ghia_x_100 = np.array([
    0.0000, 0.0625, 0.0703, 0.0781,
    0.0938, 0.1563, 0.2266, 0.2344,
    0.5000, 0.8047, 0.8594, 0.9063,
    0.9453, 0.9531, 0.9609, 0.9688, 1.0000
])

ghia_v_100 = np.array([
    0.00000, 0.09233, 0.10091, 0.10890,
    0.12317, 0.16077, 0.17507, 0.17527,
    0.05454, -0.24533, -0.22445, -0.16914,
    -0.10313, -0.08864, -0.07391, -0.05906, 0.00000
])

# Ghia et al. v velocity Re = 400
ghia_x_400 = np.array([
    0.0000, 0.0625, 0.0703, 0.0781,
    0.0938, 0.1563, 0.2266, 0.2344,
    0.5000, 0.8047, 0.8594, 0.9063,
    0.9453, 0.9531, 0.9609, 0.9688, 1.0000
])

ghia_v_400 = np.array([
    0.00000, 0.18360, 0.19713, 0.20920,
    0.22965, 0.28124, 0.30203, 0.30174,
    0.05186, -0.38598, -0.44993, -0.23827,
    -0.22847, -0.19254, -0.15663, -0.12146, 0.00000
])

# -------------------------------------------------
# INTERPOLATE CENTERLINE DATA
# -------------------------------------------------

# Vertical centerline x = 0.5
y_line = np.linspace(0, 1, 128)

u_center = griddata(
    (x, y), U,
    (np.full_like(y_line, 0.5), y_line),
    method='linear'
)

# Horizontal centerline y = 0.5
x_line = np.linspace(0, 1, 128)

v_center = griddata(
    (x, y), V,
    (x_line, np.full_like(x_line, 0.5)),
    method='linear'
)

# -------------------------------------------------
# 4a. U VELOCITY VERTICAL CENTERLINE
# -------------------------------------------------

plt.figure(figsize=(7, 6))

plt.plot(u_center, y_line, 'b-', label="CFD")
"""
plt.plot(ghia_u_100, ghia_y_100, 'ro',
         label="Ghia Re=100")         """

plt.plot(ghia_u_400, ghia_y_400, 'ks',
         label="Ghia Re=400")

plt.xlabel("u velocity")
plt.ylabel("y")
plt.title("Vertical Centerline Velocity")
plt.legend()
plt.grid(True)

plt.tight_layout()
plt.show()

# -------------------------------------------------
# 4b. V VELOCITY HORIZONTAL CENTERLINE
# -------------------------------------------------

plt.figure(figsize=(7, 6))

plt.plot(x_line, v_center, 'b-', label="CFD")
"""
plt.plot(ghia_x_100, ghia_v_100, 'ro',
         label="Ghia Re=100")"""

plt.plot(ghia_x_400, ghia_v_400, 'ks',
         label="Ghia Re=400")

plt.xlabel("x")
plt.ylabel("v velocity")
plt.title("Horizontal Centerline Velocity")
plt.legend()
plt.grid(True)

plt.tight_layout()
plt.show()
