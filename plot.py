import numpy as np
import matplotlib.pyplot as plt

v = np.loadtxt('vpoints.txt', unpack=True).flatten()
p = np.loadtxt('tpoints.txt', unpack=True).flatten()

print(len(v), len(p))
plt.figure(0)
plt.plot(v, p)
plt.xlim(0, 600)
plt.ylim(0, 15)
plt.show()