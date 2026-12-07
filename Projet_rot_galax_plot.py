import numpy as np
import matplotlib.pyplot as plt
from scipy.special import i0, i1, k0, k1 # Fonctions de Bessel modifiées pour le calcul de la solution analytique du modèle exponentiel

data = np.loadtxt("Projet_Rot_Galax.csv")

"""
nom de variable , numéro de colonne

r                 , 0
v_approx_exp(r)   , 1
v_approx_gauss(r) , 2
v_approx_kt(r)    , 3
v_approx_t(r, 2)  , 4
v_kt(r)           , 5
v_kt_exact(r)     , 6
v_exp(r)          , 7
v_exp_reg(r)      , 8
v_MOND_exp(r)     , 9
"""

r = data[:, 0]
v_approx_exp = data[:, 1]
v_approx_gauss = data[:, 2]
v_approx_kt = data[:, 3]
v_approx_toomre = data[:, 4]
v_kt = data[:, 5]
v_kt_exact = data[:, 6]
v_exp = data[:, 7]
v_exp_reg = data[:, 8]
v_MOND_exp = data[:, 9]

plt.figure()

plt.plot(r, v_approx_exp, label="Exponentiel",)
plt.plot(r, v_approx_gauss, label="Gaussien",)
plt.plot(r, v_approx_kt, label="Kuzmin-Toomre (n=1)")
plt.plot(r, v_approx_toomre, label="Toomre (n=2)")

plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de rotation (Approximation de Gauss)")
plt.grid()
plt.legend()
plt.xlim(0, 24)

plt.savefig("courbes_approximation_gauss.png")
plt.show()

#%%

data_noyau = np.loadtxt("noyau.csv")

x = data_noyau[:, 0]
k = data_noyau[:, 1]


plt.figure()

plt.plot(x, k)

plt.xlabel("x")
plt.ylabel("K(x)")
plt.title("Noyau")
plt.grid()
plt.xlim(0, 3)
plt.ylim(-5,10)

plt.savefig("courbe_noyau.png")
plt.show()

#%%

plt.figure()

plt.plot(r, v_kt, color="blue", linestyle="--", linewidth=3, label="Numérique")
plt.plot(r,v_kt_exact, color="orange", linewidth=1, label="Analytique")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse (modèle Kuzmin-Toore)")
plt.grid()
plt.legend()
plt.xlim(0, 24)

plt.savefig("courbes_vitesse_kt.png")
plt.show()


# Calcul de la solution analytique pour le modèle exponentiel

rc=1
sigma=1e10
G = 4.3e-6
Mtot=2*np.pi*sigma*rc*rc

y=r/2*rc

v_exp_exact=np.sqrt((G*Mtot/rc)*2*(y**2)*(i0(y)*k0(y)-i1(y)*k1(y)))


plt.figure()

plt.plot(r, v_exp, color="blue", linestyle="--", linewidth=3, label="Numérique",)
plt.plot(r,v_exp_exact, color="orange", linewidth=1, label="Analytique")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse (modèle exponentiel)")
plt.grid()
plt.legend()
plt.xlim(0, 24)

plt.savefig("courbes_vitesse_exp.png")
plt.show()


plt.figure()

plt.plot(r, v_approx_exp, label="Sphérique",)
plt.plot(r,v_exp, label="Disque")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse sphérique / disque (modèle exponentiel)")
plt.grid()
plt.legend()
plt.xlim(0, 24)

plt.savefig("courbes_vitesse_sphérique_vs_disque_exp.png")
plt.show()

plt.figure()

plt.plot(r, v_approx_kt, label="Sphérique",)
plt.plot(r,v_kt, label="Disque")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse sphérique / disque (modèle Kuzmin-Toore)")
plt.grid()
plt.legend()
plt.xlim(0, 24)

plt.savefig("courbes_vitesse_sphérique_vs_disque_kt.png")
plt.show()





r_NGC6503 = np.array([0.660,1.389,2.118,2.847,3.542,4.271,5.000,5.729,6.458,7.153,7.882,8.611,9.271,10.04,10.73,11.42,12.15,12.85,13.58,14.31,15.00,15.73,16.46,17.15,17.92,18.58,19.27,20.03,20.69,21.39,22.15])
v_NGC6503 = np.array([0.772,1.002,1.103,1.183,1.212,1.212,1.170,1.164,1.164,1.164,1.155,1.155,1.164,1.172,1.172,1.181,1.174,1.162,1.151,1.172,1.161,1.155,1.155,1.155,1.143,1.153,1.143,1.162,1.153,1.183,1.153])*100


plt.figure()
plt.plot(r_NGC6503, v_NGC6503, label="NGC 6503", marker='+')
plt.plot(r, v_exp_reg, label = "Profil exponentiel numérique")
plt.plot(r, v_MOND_exp, label = "MOND")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $v$ (km/s)")
plt.title("Courbe de vitesse de rotation de NGC6503")
plt.legend()
plt.grid()
plt.xlim(0, 24)
plt.savefig("Courbe_de_vitesse_de_rotation_de_NGC6503.png")

#%% 

plt.figure()

plt.plot(r, v_MOND_exp)

plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbe de rotation (MOND, modèle exponentiel)")
plt.grid()
plt.xlim(0, 24)

plt.savefig("courbe_MOND_exp.png")
plt.show()