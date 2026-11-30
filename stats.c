#include "stats.h"

double moyenne(double* x, double* w, int n){
    double sum = 0.0; 
    double weight_sum = 0.0;
    for(int i = 0; i<=n;i++){
        sum += x[i]*w[i];
        weight_sum += w[i];

    }
    return sum / weight_sum;
}
double variance(double* x, double* w, int n){
    double T = moyenne(x,w,n);
    double sum = 0.0; 
    double somme_poids = 0.0; 
    for (int i = 0; i<=n; i++) {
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
    for(int i = 0; i<=n; i++){
        somme+=w[i]*(x[i]-T)*(y[i]-S);
        somme_w+=w[i];
    }
    return somme/somme_w;
}