#include <stdio.h>
#include <stdlib.h>
#include "prob.h"
#include "umfpk.h"
#include "time.h"
#include "plot.h"
#include "rho.h"  

#include "residu.h"
/* Fonction main */


int main(int argc, char *argv[])
{

  /* déclarer les variables */

  int mx = 505;
  int n, *ia, *ja; 
  double *a, *b, *x;
  double tc1, tc2, tw1, tw2;

  // déclare la fonction rho
 
  /* générér le problème */

  if (prob(mx, &n, &ia, &ja, &a, &b, rho_fenetre))
     return 1;
  printf("\nPROBLEM: ");
  printf("mx = %5d   n = %8d  nnz = %9d\n", mx, n, ia[n] );

  /* allouer la mémoire pour le vecteur de solution */

  x = malloc(n * sizeof(double));
  if ( x == NULL ) {
  	printf("\n ERREUR : pas de mémoire pour vecteur des solutions\n\n");
        return 1;
  }

  /* résoudre et mesurer le temps de solution */

  tc1 = mytimer_cpu(); tw1 = mytimer_wall();
  if( solve_umfpack(n, ia, ja, a, b, x) )
     return 1;
  tc2 = mytimer_cpu(); tw2 = mytimer_wall();
  printf("\nTemps de solution (CPU): %5.1f sec",tc2-tc1);
  printf("\nTemps de solution (horloge): %5.1f sec \n",tw2-tw1);

  //évalutaion de la norme du résidu
  double norm_res = residu( ia,  ja,  a,  b,  x,  n); 
  printf("\nRésidu : %e \n", norm_res);

  plot(mx, x);
  /* libérér la mémoire */

  free(ia); free(ja); free(a); free(b); free(x);
  return 0;

//optimiser la puissance (raisonnement) : 
/*
1. la temp en chaque point de la pièce peu être vue comme une addition entre une température T0 et TR (radiateur)
2. dans (EDP), on voit que l'échauffement apporté par le radiateur et directement proportionnel à la températur
=> Tr(2*rho) = 2Tr(rho)
3. On peut alors voir la T° en chaque point comme suit : T = T0 + alpha*Puissance, où la puissance se calcule par unité de hauteur
et alpha est la solution du même problème mais pour une puissance de 1J/m qu'on peut résoudre dès qu'on connaît T0. 
4. On calcule la variance dans la pièce en fonction de la puissance : 
  Var(T) = Var(T0 + alpha*P)= Var(T0) + P^2*Var(alpha) + 2PCov(T0,alp ha)
5. On minimise ce polynôme : P'(puissance optimale) = Cov(T0,alpha)/Var(alpha);
*/



}

