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
    float gunc,pi = 3.141592653589793, sigma0=1.5e9, rc=2, x= r_prime/r;
    gunc = sigma0*exp(-r_prime/rc)*r_prime*K(x);
    return gunc;
}

float Meff(float r){
    float teta, pi = 3.141592653589793, rc=2;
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
<=> (-MGao/r²)²=a⁴/(1+(a/ao)²)
<=> (MGao/r²)² + (MGao/r²)² * (a/ao)² = a⁴
<=>  a⁴ - (MGao/r²)² * a²/ao² - (MGao/r²)² = 0

soit u = a² :
u² - (MGao/r²)² * u/ao² - (MGao/r²)² = 0

delta = (MGao/r²)⁴/ao⁴ + 4(MGao/r²)²

u = ((MGao/r²)²/ao² +- sqrt((MGao/r²)⁴/ao⁴ + 4(MGao/r²)²))/2

	= ((MGao/r²)²/ao² +- sqrt((MGao/r²)²*((MGao/r²)²/ao⁴ + 4))/2
	= ((MGao/r²)²/ao² +- (MGao/r²)*sqrt((MGao/r²)²/ao⁴ + 4))/2
	= (MGao/r²)*((MGao/r²)/ao² +- sqrt((MGao/r²)²/ao⁴ + 4))/2

u = a² donc u > 0 ; ao très petit --> u ~ (MGao/r²)*((MGao/r²)/ao² +-((MGao/r²)/ao²+epsilon très petit)/2

on prend donc u = ((MGao/r²)²/ao² + sqrt((MGao/r²)⁴/ao⁴ + 4(MGao/r²)²))/2

et a = u^(1/2) d'où v = (u^(1/2)/r)^1/2
			= ((((MGao/r²)²/ao² + sqrt((MGao/r²)⁴/ao⁴ + 4(MGao/r²)²))/2)^(1/2)/r)^1/2
*/

float v(float r){
    float G = 4.3e-6,ao = 3.7e-6;
    return pow( pow( (   pow(Meff(r)*G*ao/pow(r,2),2) / pow(ao,2)   +   sqrt( pow((Meff(r)*G*ao/pow(r,2))/ao,4) + 4*pow((Meff(r)*G*ao/pow(r,2)),2) )  ) /2    ,0.5) /r   ,0.5);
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