import glob
import numpy as np
import matplotlib.pyplot as plt

files = sorted(glob.glob("result*.txt"))

plt.figure(0)
for filename in files:
  T = np.loadtxt(filename, usecols=2, max_rows=1)
  V1,V2,Psat = np.loadtxt(filename, unpack=True, max_rows=1, skiprows=1)
  V,P, = np.loadtxt(filename, unpack=True, skiprows=3)
  (line,) = plt.plot(V, P, label=f'T = {T} K')
  plt.plot([V1, V2], [Psat, Psat],
           color =line.get_color(),
           linestyle="dashed")

plt.grid = True
plt.xlim(0, 600)
plt.ylim(-10, 15)
plt.xlabel("Moolitivavuus, cm^3/mol")
plt.ylabel("Paine, Mpa")
plt.title("Hiilidioksidin PV-diagrammi")
plt.legend()
#plt.figure(1)
#plt.plot(P, T)
#plt.title("PT-diagrammi")
plt.show()