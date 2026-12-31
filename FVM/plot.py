
import numpy as np
import matplotlib.pyplot as plt

# Read output file, skipping the header
data = np.loadtxt("output_SIMPLE.dat", skiprows=1)

# Extract columns
x = data[:, 0]
y = data[:, 1]
U = data[:, 2]
V = data[:, 3]
P = data[:, 4]

# Determine grid size
N = len(np.unique(x))

# Reshape into 2D arrays
X = x.reshape(N, N)
Y = y.reshape(N, N)
U = U.reshape(N, N)
V = V.reshape(N, N)
P = P.reshape(N, N)

# U velocity contour
plt.figure(figsize=(7, 6))
plt.contourf(X, Y, U, levels=40, cmap='jet')
plt.colorbar(label='U velocity')
plt.xlabel('x')
plt.ylabel('y')
plt.title('U-Velocity Contour')
plt.axis('equal')
plt.tight_layout()
plt.show()

# V velocity contour
plt.figure(figsize=(7, 6))
plt.contourf(X, Y, V, levels=40, cmap='jet')
plt.colorbar(label='V velocity')
plt.xlabel('x')
plt.ylabel('y')
plt.title('V-Velocity Contour')
plt.axis('equal')
plt.tight_layout()
plt.show()

# Pressure line contour
plt.figure(figsize=(7, 6))
contours = plt.contour(X, Y, P, levels=40, cmap='jet')
plt.clabel(contours, inline=True, fontsize=8)
plt.colorbar(contours, label='Pressure')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Pressure Contours')
plt.axis('equal')
plt.tight_layout()
plt.show()
