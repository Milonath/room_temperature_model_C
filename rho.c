#include "rho.h"
double rho_fenetre(double x, double y){
  double A = 0.407; //m^2
  if(x>=1.0 && x<=3 && y>=3.8988 && y<=4.10119){
    return 1/A; 
  }
  else{
    return 0.0;
  }

  }
double rho_porte(double x, double y){
  double A = 0.407; //m^2
  if(x>=2.8988 && x<=3.10119 && y>=1.0 && y<=3.0){
    return 1/A; 
  }
  else{
    return 0.0;
  }

}

double rho_nul(double x, double y){
  return 0.0;
}
