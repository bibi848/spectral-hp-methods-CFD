import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def u_exact(x):
    return np.sin(np.pi * x)

# Read results
df = pd.read_csv("results.csv").sort_values("x")
x = df["x"].to_numpy()
u = df["u"].to_numpy()

# Pointwise error
error = np.abs(u - u_exact(x))
print(f"Max nodal error: {error.max():.3e}")

x_fine = np.linspace(x.min(), x.max(), 500)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 7), sharex=True)

ax1.plot(x_fine, u_exact(x_fine), label=r"exact")
ax1.plot(x, u, "o", label=r"numerical")
ax1.set_ylabel("u")
ax1.grid(True)
ax1.legend()

ax2.semilogy(x, np.maximum(error, 1e-17), "o-")
ax2.set_xlabel("x")
ax2.set_ylabel(r"$|U_G - \sin(\pi x)|$")
ax2.grid(True, which="both")

fig.suptitle(rf"max nodal error = {error.max():.2e}")
fig.tight_layout()
plt.show()
