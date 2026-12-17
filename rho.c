#include "rho.h"
#include <math.h>

#define E_RAD 0.2 // épaisseur du radiateur
#define TOL 1e-9 // tolérance pour l'épaisseur (voir plus pas)


double rho_fenetre(double x, double y){
  double A = 0.407; //m^2
  if(x>=1.0 - TOL && x<=3 + TOL && fabs(y-4.0)<= (E_RAD/2 + TOL)){
    return 1/A; 
  }
  else{
    return 0.0;
  }

  }
double rho_porte(double x, double y){
  double A = 0.407; //m^2
  if(fabs(x-3.0) <= E_RAD/2 + TOL && y>=1.0 - TOL && y<=3.0 + TOL){
    return 1/A; 
  }
  else{
    return 0.0;
  }

}

double rho_nul(double x, double y){
  return 0.0;
}
