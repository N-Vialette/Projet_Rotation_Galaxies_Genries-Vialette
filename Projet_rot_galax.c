#include <stdio.h>
#include<math.h>

/*
1 - Calcul des courbes de rotation

1.1 : Approximation de Gauss


Fonctions de vitesse dans le cadre de l'approximation de Gauss :
    - Vapprox_exp : approximation de la vitesse de rotation pour une densité de surface exponentielle ;
    - Vapprox_gauss : approximation de la vitesse de rotation pour une densité de surface gaussienne ;
    - Vapprox_kt : approximation de la vitesse de rotation pour une densité de surface de Kuzmin-Toomre ;
    - Vapprox_t : approximation de la vitesse de rotation pour une densité de surface suivant le modèle de Toomre.


*/

float v_approx_exp(float r){
    float G = 4.3e-6, sigma = 1e10, rc = 1, pi = 3.141592653589793;
    return sqrt(2*pi*G*sigma*rc*rc*(1-exp(-r/rc)*(1+r/rc))/r);
}

float v_approx_gauss(float r){
    float G = 4.3e-6, sigma = 1e10, rc = 1, pi = 3.141592653589793;
    return sqrt(2*pi*G*sigma*rc*rc*(1-exp(-r*r/(2*rc*rc)))/r);
}

float v_approx_kt(float r){
    float G = 4.3e-6, sigma = 1e10,  rc = 1, pi = 3.141592653589793;
    return sqrt(2*pi*G*sigma*rc*rc*(1-1/sqrt(1+r*r/rc*rc))/r);
}

float v_approx_t(float r, int n){
    float G = 4.3e-6, sigma = 1e10, rc = 1, pi = 3.141592653589793;
    return sqrt(2*pi*G*sigma*rc*rc*(1-pow(1+(r*r)/(2*n-1)*rc*rc, -n+0.5))/r);
}

//___________________________________________________________________________________________________________________

/*
1.2 : Calcul Exact

f : fonction à intégrer dans le calcul du noyau K(x)
*/

float f(float x, float teta){
    float func,pi = 3.141592653589793;
    func = (1 - x * cos(teta))/pow((1-2*x*cos(teta)+x*x),1.5);
    return func;

}

float K(float x){
    float teta, pi = 3.141592653589793;
    float a=1e-5, b=pi,alpha=0,beta=0,Isim;
    int k,n=1000;
    float h=(b-a)/n;

	for(k=1; k<=n/2; k=k+1){
		alpha=alpha+f(x,a+(2*k-1)*h);
	}

	for(k=1; k<=(n/2-1); k=k+1){
			beta=beta+f(x,a+2*k*h);
	}
	
	Isim=h/3*(f(x,a)+4*alpha +2*beta + f(x,b));

	return 1/pi*Isim;
}






/*
g_kt : fonction à intégrer dans le calcul de Meff(r) en prenant ici le modèle de Kuzmin-Toore pour la densité de surface
*/

float g_kt(float r_prime, float r){
    float gunc,pi = 3.141592653589793, sigma0=1e10, rc=1, x= r_prime/r;
    gunc = sigma0/pow(1+(r_prime/rc)*(r_prime/rc),1.5)*r_prime*K(x);
    return gunc;
}

/*float Meff_kt(float r){
    float teta, pi = 3.141592653589793, rc=1;
    float a=0.001, b=30,alpha=0,beta=0,Isim;
    int k,n=1000;
    float h=(b-a)/n;

	for(k=1; k<=n/2; k=k+1){
		alpha=alpha+g_kt(a+(2*k-1)*h, r);
	}

	for(k=1; k<=(n/2-1); k=k+1){
			beta=beta+g_kt(a+2*k*h, r);
	}
	
	Isim=h/3*(g_kt(a, r)+4*alpha +2*beta + g_kt(b, r));

	return 2*pi*Isim;
}
*/

float Meff_kt(float r){
    float teta, pi = 3.141592653589793, rc=1, M=100;   // MODIF : M nombre de mailles par unité de x = r'/r
    float a=0.001, b=30,s=0;
    int n = b * M / r;         // MODIF : n dépend de r pour que le pas soit h = r/M
    float h=r/M;                   // MODIF : x = r'/r avance de 1/M à chaque maille
	int i;
	// MODIF : méthode du point milieu à la place de Simpson
	// r' = (i+0.5)*h donc x = (i+0.5)/M : x=1 tombe entre deux mailles, jamais sur le pôle
	for(i=0; i<n; i=i+1){
		s=s+g_kt((i+0.5)*h, r);
	}

	return 2*pi*s*h;               // MODIF
}

float v_kt(float r){
    float G = 4.3e-6 ;
    return sqrt(G*Meff_kt(r)/r);
}

/*
Solution analytique - disque de Kuzmin-Toomre
*/

float v_kt_exact(float r){
    float G = 4.3e-6, rc=1, pi=3.141592653589793, sigma=1e10;
    float Mtot=2*pi*sigma*rc*rc;
    return sqrt(G*Mtot/rc*((r/rc)*(r/rc))/pow(1+(r/rc)*(r/rc),1.5));

}








/*
g_exp : fonction à intégrer dans le calcul de Meff(r) en prenant ici le modèle exponentiel pour la densité de surface
*/

float g_exp(float r_prime, float r){
    float gunc,pi = 3.141592653589793, sigma0=1e10, rc=1, x= r_prime/r;
    gunc = sigma0*exp(-r_prime/rc)*r_prime*K(x);
    return gunc;
}

/*float Meff_exp(float r){
    float teta, pi = 3.141592653589793, rc=1;
    float a=0.001, b=30,alpha=0,beta=0,Isim;
    int k,n=1000;
    float h=(b-a)/n;

	for(k=1; k<=n/2; k=k+1){
		alpha=alpha+g_exp(a+(2*k-1)*h, r);
	}

	for(k=1; k<=(n/2-1); k=k+1){
			beta=beta+g_exp(a+2*k*h, r);
	}
	
	Isim=h/3*(g_exp(a, r)+4*alpha +2*beta + g_exp(b, r));

	return 2*pi*Isim;
}
*/

float Meff_exp(float r){
    float teta, pi = 3.141592653589793, rc=1, M=100;   // MODIF : M nombre de mailles par unité de x = r'/r
    float a=0.001, b=30,s=0;
    int n = b * M / r;         // MODIF : n dépend de r pour que le pas soit h = r/M
    float h=r/M;                   // MODIF : x = r'/r avance de 1/M à chaque maille
	int i;
	// MODIF : méthode du point milieu à la place de Simpson
	// r' = (i+0.5)*h donc x = (i+0.5)/M : x=1 tombe entre deux mailles, jamais sur le pôle
	for(i=0; i<n; i=i+1){
		s=s+g_exp((i+0.5)*h, r);
	}

	return 2*pi*s*h;               // MODIF
}

float v_exp(float r){
    float G = 4.3e-6 ;
    return sqrt(G*Meff_exp(r)/r);
}



/*
La solution analytique pour le disque exponentiel est connue, mais elle fait intervenir des fonctions de Bessel modifiées, disponibles sur python. Voir Projet_rot_galax.py .


Reprise de la fonction g_exp en modifiant les valeurs de sigma0 et rc pour comparer avec la courbe de rotation de NGC 6503
*/


float g_exp_reg(float r_prime, float r){
    float gunc,pi = 3.141592653589793, sigma0=9e8, rc=1.6, x= r_prime/r;
    gunc = sigma0*exp(-r_prime/rc)*r_prime*K(x);
    return gunc;
}


float Meff_exp_reg(float r){
    float teta, pi = 3.141592653589793, rc=1.6, M=100;
    float a=0.001, b=30,s=0;
    int n = b * M / r;
    float h=r/M;
	int i;
	for(i=0; i<n; i=i+1){
		s=s+g_exp_reg((i+0.5)*h, r);
	}

	return 2*pi*s*h;
}

float v_exp_reg(float r){
    float G = 4.3e-6 ;
    return sqrt(G*Meff_exp_reg(r)/r);
}
//___________________________________________________________________________________________________________________

/*
2 - Théorie MOND

On reprend les modèles de densité de surface précédents pour calculer les courbes de rotation dans le cadre de la théorie MOND.
Les changements sont apportés dans les fonctions de vitesse.
*/

/*

mu(x) = x/sqrt(1+x²)
a = v²/r
f = -MG/r²
	= a * mu(a/ao)
	= a²/(ao*sqrt(1+(a/ao)²))
	<=> -MG/r² * ao*sqrt(1+(a/ao)²) = a²
	<=> (MGao/r²)²(ao²+a²)=a⁴
	<=>  a⁴ - (MG/r²)² * a² - (MG/r²)² * ao² = 0

soit u = a² :
u² - (MG/r²)² * u - (MG/r²)² *ao²= 0
delta = (MG/r²)⁴ + 4(MG/r²)² *ao²

u = ((MG/r²)² +- sqrt((MG/r²)⁴ + 4(MG/r²)²*ao²))/2
	= ((MG/r²)² +- sqrt((MG/r²)²*((MG/r²)² + 4*ao²))/2
	= ((MG/r²)² +- (MG/r²)*sqrt((MG/r²)² + 4*ao²))/2
	= (MG/r²)*((MG/r²) +- sqrt((MG/r²)² + 4*ao²))/2

u = a² donc u > 0 ;
u = a² = v⁴/r² 
donc v = (u/r²)^1/4
			= ((MG/r²)*((MG/r²) + sqrt((MG/r²)² + 4*ao²))/2)/r²)^1/4

*/

/*float v(float r){
    float G = 4.3e-6,ao = 1e-7;
    return pow(  (  (Meff(r)*G/pow(r,2))  * ((Meff(r)*G/pow(r,2)) + sqrt(    pow(Meff(r)*G/pow(r,2) ,2) + 4*pow(ao,2) ) )  /2)  /pow(r,2) ,0.25);
}
*/
float v_MOND_exp(float r){
	float G = 4.3e-6, a0 = 3100;
	float f_newt=(G*Meff_exp(r)/(r*r));
	float terme_racine=sqrt(f_newt*f_newt+4*a0*a0);
	float a_mond=sqrt(.5*f_newt*(f_newt+terme_racine));
	return sqrt(a_mond*r);
}






int main(){
    FILE *fich;
	fich = fopen("Projet_Rot_Galax.csv","w");
	float r;
    int n;
    for ( r = 0.1; r < 24; r += 0.1){
        fprintf(fich, "%f %f %f %f %f %f %f %f %f %f\n", r, v_approx_exp(r), v_approx_gauss(r), v_approx_kt(r), v_approx_t(r, 2),v_kt(r),v_kt_exact(r), v_exp(r), v_exp_reg(r),v_MOND_exp(r));
    }
    fclose(fich);

    FILE *fich2;
	fich2 = fopen("noyau.csv","w");
	float x;
    for ( x = 0.05; x < 3; x += 0.1){
        fprintf(fich2, "%f %f\n", x,K(x));
    }
    fclose(fich2);


}