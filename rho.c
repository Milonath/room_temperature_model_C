#include "rho.h"
double rho(double x, double y){
      if(x>=1.0 && x<=3 && y>=3.8988 && y<=4.10119){
        return 15.0; 
      }
      else{
        return 0.0;
      }

  }