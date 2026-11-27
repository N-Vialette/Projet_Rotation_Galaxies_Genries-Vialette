import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("vitesse_MOND.csv")

r = data[:, 0]
v_MOND = data[:, 1]

plt.figure()

plt.plot(r, v_MOND)

plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbe de rotation (MOND)")
plt.grid()
plt.legend()
plt.xlim(0, 24)

plt.savefig("courbe_MOND.png")
plt.show()