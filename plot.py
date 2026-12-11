import glob
import numpy as np
import matplotlib.pyplot as plt

files = sorted(glob.glob("result*.txt"))

plt.figure(0)
for filename in files:
  P,V,T,v1,v2,pp = np.loadtxt(filename, unpack=True, skiprows=1)
  plt.plot(V, P, label=T[1])
  plt.plot([v1[0], v2[0]], [pp[0], pp[0]])

plt.xlim(0, 600)
plt.ylim(-10, 15)
plt.title("PV-diagrammi")
plt.legend()
#plt.figure(1)
#plt.plot(P, T)
#plt.title("PT-diagrammi")
plt.show()