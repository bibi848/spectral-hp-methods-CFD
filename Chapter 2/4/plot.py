import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

df = pd.read_csv("results.csv")

x_exact = np.linspace(df["x"].min(), df["x"].max(), 500)

plt.plot(x_exact, np.sin(x_exact), label="sin(x) (exact)")
plt.plot(df["x"], df["u"], "o", label="UG (spectral/hp)")
plt.grid(True)
plt.xlabel("x")
plt.ylabel("u")
plt.legend()
plt.show()
