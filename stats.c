#include "stats.h"
#include "prob.h"
#include <math.h>


/* 
dans les statistiques on prends pas en compte la porte no la fenêtre pas simplicité, c'est donc un approciamtion 
On peut cependant calculer l'importance de ces points,pour k mx=505, (2k + 1) × h² / 24 = 0,1% de perte.  
Donc la condition pour que cette approximation soit vraie est que mx soit grand. 
Dans le cas échéant, les valeurs statistiques seraient une mauvaise approximation et P* ne serait pas optimale 
*/
double moyenne(double* x, double* w, int n){
    double sum = 0.0; 
    double weight_sum = 0.0;
    for(int i = 0; i<n;i++){
        sum += x[i]*w[i];
        weight_sum += w[i];

    }
    return sum / weight_sum;
}
double variance(double* x, double* w, int n){
    double T = moyenne(x,w,n);
    double sum = 0.0; 
    double somme_poids = 0.0; 
    for (int i = 0; i<n; i++) {
        sum += w[i]*(x[i]-T)*(x[i]-T);
        somme_poids+=w[i];
    }
    return sum/somme_poids;
}
double ecart_type(double* x, double*w, int n){
    double var = variance(x,w,n);
    return sqrt(var);
}
double covariance(double*x, double*y, double*w, int n){
    double T = moyenne(x,w,n);
    double S = moyenne(y,w,n);
    double somme = 0.0; 
    double somme_w = 0.0; 
    for(int i = 0; i<n; i++){
        somme+=w[i]*(x[i]-T)*(y[i]-S);
        somme_w+=w[i];
    }
    return somme/somme_w;
}

/*
on fait la moyenne d T sur la surface de la pièce, donc chaque point compté n'a pas la même importance, les 
points qui sont sur un mur participent deux fois moins aux variations de températures que les points au centre de la pièce
donc il faut voir 'de combien de carrés mon point est- il un coin ? 
*/


double calculer_poids(int mx, double* w, int n){
    int k = (mx-1)/6; 
    int my = k*5+1;
    int num = 0.0;
    for(int iy = 0; iy < my; iy++ ){    
        for(int ix = 0; ix < mx; ix++){
            if (type(mx, ix, iy) == PIECE){ // on teste les points dans la pièce
                int compte = 0.0; 
                // si chacun des 4 carrés dont (mx,my) est coin compte pour 1/4 
                if (type(mx, ix+1, iy) != OUT && type(mx, ix, iy+1) != OUT && type(mx, ix+1, iy+1) != OUT) compte++;
                if (type(mx, ix+1, iy) != OUT && type(mx, ix, iy-1) != OUT && type(mx, ix+1, iy-1) != OUT) compte++;
                if (type(mx, ix-1, iy) != OUT && type(mx, ix, iy+1) != OUT && type(mx, ix-1, iy+1) != OUT) compte++;
                if (type(mx, ix-1, iy) != OUT && type(mx, ix, iy-1) != OUT && type(mx, ix-1, iy-1) != OUT) compte++;
                w[num] = compte/4.0; 
                num++;
            }

        }
    }
}