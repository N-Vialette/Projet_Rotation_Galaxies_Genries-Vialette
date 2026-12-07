import numpy as np
import matplotlib.pyplot as plt
from scipy.special import i0, i1, k0, k1 
print("Le script démarre")
rc=1
sigma=1e10
G = 4.3e-6
Mtot=2*np.pi*sigma*rc*rc


data_kt = np.loadtxt("vitesse_kt.csv")
data_exp = np.loadtxt("vitesse_exp.csv")
data_gauss = np.loadtxt("Approx_gauss.csv")
data_reg=np.loadtxt("vitesse_exp_regressionNGC6503.csv")
data_MOND=np.loadtxt("vitesse_MOND_reg.csv")
data_ngc=np.loadtxt("ngc6503_donnees.txt")


r_kt = data_kt[:, 0]
v_kt = data_kt[:, 1]
v_exact_kt = data_kt[:, 2]

r_exp = data_exp[:, 0]
v_exp = data_exp[:, 1]

r = data_gauss[:, 0]
v_gauss = data_gauss[:, 2]

r_reg=data_reg[:, 0]
v_reg=data_reg[:, 1]

r_MOND=data_MOND[:, 0]
v_MOND=data_MOND[:, 1]

y=r_exp/2*rc

v_exact_exp=np.sqrt((G*Mtot/rc)*2*(y**2)*(i0(y)*k0(y)-i1(y)*k1(y)))
sigma_NGC=1e9
rc_NGC=2
MtotNGC6503=2*np.pi*sigma_NGC*rc_NGC*rc_NGC
print(MtotNGC6503)
plt.figure()

plt.plot(r_kt, v_kt, color="blue", linestyle="--", linewidth=3, label="Numérique")
plt.plot(r_kt,v_exact_kt, color="orange", linewidth=1, label="Analytique")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse")
plt.grid()
plt.legend()

plt.savefig("courbes_vitesse_kt.png")
plt.show()

plt.figure()

plt.plot(r_exp, v_exp, color="blue", linestyle="--", linewidth=3, label="Numérique",)
plt.plot(r_exp,v_exact_exp, color="orange", linewidth=1, label="Analytique")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse")
plt.grid()
plt.legend()

plt.savefig("courbes_vitesse_exp.png")
plt.show()


plt.figure()

plt.plot(r, v_gauss, label="Sphérique",)
plt.plot(r_exp,v_exp, label="Disque")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $V_c$ (km/s)")
plt.title("Courbes de vitesse sphérique / disque")
plt.grid()
plt.legend()

plt.savefig("courbes_vitesse_sphériquevsdisque_exp.png")
plt.show()

r_NGC6503 = np.array([0.660,1.389,2.118,2.847,3.542,4.271,5.000,5.729,6.458,7.153,7.882,8.611,9.271,10.04,10.73,11.42,12.15,12.85,13.58,14.31,15.00,15.73,16.46,17.15,17.92,18.58,19.27,20.03,20.69,21.39,22.15])
v_NGC6503 = np.array([0.772,1.002,1.103,1.183,1.212,1.212,1.170,1.164,1.164,1.164,1.155,1.155,1.164,1.172,1.172,1.181,1.174,1.162,1.151,1.172,1.161,1.155,1.155,1.155,1.143,1.153,1.143,1.162,1.153,1.183,1.153])*100
plt.figure()
plt.plot(r_NGC6503, v_NGC6503, label="NGC 6503", marker='+')
plt.plot(r_reg, v_reg, label = "Profil exponentiel numérique")
plt.plot(r_MOND, v_MOND, label = "MOND")
plt.xlabel("Rayon $r$ (kpc)")
plt.ylabel("Vitesse $v$ (km/s)")
plt.title("Courbe de vitesse de rotation de NGC6503")
plt.legend()
plt.grid()
plt.savefig("Courbe_de_vitesse_de_rotation_de_NGC6503.png")


r_obs = data_ngc[:, 0]
v_obs = data_ngc[:, 1]*100
v_moins = data_ngc[: ,2]*100
v_plus = data_ngc[: ,3]*100
sigma = (v_plus-v_moins)/2

v_MOND_interp=np.interp(r_obs,r_MOND,v_MOND) #juste donner 31 valeurs de MOND...

def chi2(v_obs, v_MOND, sigma):
    return np.sum(((v_MOND-v_obs)/sigma)**2)

print("chi2= ", chi2(v_obs, v_MOND_interp, sigma))