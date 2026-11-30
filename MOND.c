#include <stdio.h>
#include <math.h>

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
g : fonction à intégrer dans le calcul de Meff(r) en prenant ici le modèle exponentiel pour la densité de surface
*/

float g(float r_prime, float r){
    float gunc,pi = 3.141592653589793, sigma0=1e10, rc=1, x= r_prime/r;
    gunc = sigma0*exp(-r_prime/rc)*r_prime*K(x);
    return gunc;
}

float Meff(float r){
    float teta, pi = 3.141592653589793, rc=1, M=100;   // MODIF : M nombre de mailles par unité de x = r'/r
    float a=0.001, b=30,s=0;
    int n = b * M / r;         // MODIF : n dépend de r pour que le pas soit h = r/M
    float h=r/M;                   // MODIF : x = r'/r avance de 1/M à chaque maille
	int i;
	// MODIF : méthode du point milieu à la place de Simpson
	// r' = (i+0.5)*h donc x = (i+0.5)/M : x=1 tombe entre deux mailles, jamais sur le pôle
	for(i=0; i<n; i=i+1){
		s=s+g((i+0.5)*h, r);
	}

	return 2*pi*s*h;               // MODIF
}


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
float v(float r){
	float G = 4.3e-6, a0 = 3100;
	float f_newt=(G*Meff(r)/(r*r));
	float terme_racine=sqrt(f_newt*f_newt+4*a0*a0);
	float a_mond=sqrt(.5*f_newt*(f_newt+terme_racine));
	return sqrt(a_mond*r);
}

int main(){

    FILE *fich2;
	fich2 = fopen("vitesse_MOND.csv","w");
	float r;
    for ( r = 0.1; r < 20; r += 0.1){
        fprintf(fich2, "%f %f \n", r,v(r));
    }
    fclose(fich2);
}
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



double v(double r){                                    // MODIF : float -> double
	double G = 4.3e-6, a0 = 3100;
	double f_newt=(G*Meff(r)/(r*r));
	double terme_racine=sqrt(f_newt*f_newt+4*a0*a0);
	double a_mond=sqrt(.5*f_newt*(f_newt+terme_racine));
	return sqrt(a_mond*r);
}

int main(){

    FILE *fich2;
	fich2 = fopen("vitesse_MOND.csv","w");
	double r;                                          // MODIF : double
	int i;
	for(i=0; i<NX; i++) Ktab[i]=K((i+0.5)/M);          // MODIF : remplissage de K une seule fois
    for ( i = 1; i < 200; i++){                        // MODIF : boucle entière
        r = 0.1*i;                                     // (pas d'accumulation d'erreur)
        fprintf(fich2, "%f %f \n", r,v(r));
    }
    fclose(fich2);
}

/*
#include <stdio.h>
#include <math.h>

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
g : fonction à intégrer dans le calcul de Meff(r) en prenant ici le modèle exponentiel pour la densité de surface


float g(float r_prime, float r){
    float gunc,pi = 3.141592653589793, sigma0=1e10, rc=1, x= r_prime/r;
    gunc = sigma0*exp(-r_prime/rc)*r_prime*K(x);
    return gunc;
}

float Meff(float r){
    float teta, pi = 3.141592653589793, rc=1;
    float a=0.001, b=30,alpha=0,beta=0,Isim;
    int k,n=1000;
    float h=(b-a)/n;

    for(k=1; k<=n/2; k=k+1){
        alpha=alpha+g(a+(2*k-1)*h, r);
    }

    for(k=1; k<=(n/2-1); k=k+1){
            beta=beta+g(a+2*k*h, r);
    }
    
    Isim=h/3*(g(a, r)+4*alpha +2*beta + g(b, r));

    return 2*pi*Isim;
}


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

float v(float r){
    float G = 4.3e-6, a0 = 3100;
    float f_newt=(G*Meff(r)/(r*r));
    float terme_racine=sqrt(f_newt*f_newt+4*a0*a0);
    float a_mond=sqrt(.5*f_newt*(f_newt+terme_racine));
    return sqrt(a_mond*r);
}

int main(){

    FILE *fich2;
    fich2 = fopen("vitesse_MOND.csv","w");
    float r;
    for ( r = 0.1; r < 20; r += 0.1){
        fprintf(fich2, "%f %f \n", r,v(r));
    }
    fclose(fich2);
}

*/