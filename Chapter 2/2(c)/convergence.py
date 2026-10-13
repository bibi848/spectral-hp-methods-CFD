import matplotlib.pyplot as plt
import pandas as pd

df = pd.read_csv("convergence.csv")
print(df)

plt.semilogy(df["Q"], df["E"].abs(), marker="o")
plt.grid(True)
plt.xlabel("Q")
plt.ylabel("Error Mag")
plt.show()