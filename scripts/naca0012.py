import numpy as np
import matplotlib
matplotlib.use("Agg")          # save the plot to a file instead of opening a window
import matplotlib.pyplot as plt

# 1. NASA TMR modified NACA 0012 (sharp trailing edge at x = 1)
def naca0012_tmr(x):
    return 0.594689181 * (0.298222773*np.sqrt(x) - 0.127125232*x
                          - 0.357907906*x**2 + 0.291984971*x**3
                          - 0.105174606*x**4)

# 2. Cosine spacing: more points near the leading and trailing edges
n = 200
beta = np.linspace(0, np.pi, n)
x = 0.5 * (1 - np.cos(beta))
y = naca0012_tmr(x)

# 3. One continuous loop: TE -> upper surface -> LE -> lower surface -> TE
x_all = np.concatenate([x[::-1], x[1:]])
y_all = np.concatenate([y[::-1], -y[1:]])

# 4. Save the coordinates for the mesher
np.savetxt("naca0012_tmr.dat", np.column_stack([x_all, y_all]),
           fmt="%.10f", header="NACA 0012 (NASA TMR version), columns: x y")

# 5. Plot to check the shape
plt.figure(figsize=(10, 3))
plt.plot(x_all, y_all, ".-", markersize=2)
plt.axis("equal")
plt.grid(True)
plt.title("NACA 0012 (NASA TMR version)")
plt.savefig("naca0012_tmr.png", dpi=150)

# 6. Sanity check
i = np.argmax(y)
print(f"{len(x_all)} points, max thickness = {2*y[i]:.4f} at x = {x[i]:.3f}")
