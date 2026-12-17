#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "prob.h"
#include "umfpk.h"
#include "time.h"
#include "plot.h"
#include "rho.h"  
#include "stats.h"
#include "residu.h"
#include "superlu.h"

#define MX 505
#define LAMBDA 0.025// (conductivité thermique de l'air, W/(m·K)) ;
#define H_PIECE 2.0

// structure du main : d'abord une fonction qui permet de résoudre le système, ensuite l'analyse, plot, réisude...


int solve(int mx, int*n, double (*rho)(double x, double y), double** x, int (*solveur)(int, int*, int*, double*, double*, double*))

  {
  
  int *ia, *ja; 
  double *a, *b;
  double tc1, tc2, tw1, tw2;


  /* générér le problème */ 
  if (prob(mx, n, &ia, &ja, &a, &b, rho))
    return 1;
  printf("\nPROBLEM: ");
  printf("mx = %5d   n = %8d  nnz = %9d\n", mx, *n, ia[*n] );

  //allouer la mémoire pour la solution 
  *x = malloc(*n*sizeof(double));


    

  // Tester x
    if ( *x == NULL ) {
  	printf("\n ERREUR : pas de mémoire pour vecteur des solutions\n\n");
        return 1;
  }

  /* résoudre et mesurer le temps de solution */

  tc1 = mytimer_cpu(); tw1 = mytimer_wall();
  if( solveur(*n, ia, ja, a, b, *x) )
     return 1;
  tc2 = mytimer_cpu(); tw2 = mytimer_wall();
  printf("\nTemps de solution (CPU): %e sec",tc2-tc1);
  printf("\nTemps de solution (horloge): %e sec \n",tw2-tw1);


    
  //évalutaion de la norme du résidu
  double norm_res = residu( ia,  ja,  a,  b,  *x,  *n); 
  printf("\nRésidu : %e \n", norm_res);
  



  free(ia); free(ja); free(a); free(b);


  return 0; 
}
/* Fonction main */


int main(int argc, char *argv[])
{

/* déclarer les variables */

  int mx = MX;
  int n; 
  double *x0, *x1;


  
  /* Tâche 1 et 2 : résoudre et résidu */
  /* ---------------------------------------------------------------------------------------------*/

  if(solve(mx, &n, rho_nul,&x0, solve_umfpack)) return 1;
  if(solve(mx, &n, rho_fenetre,&x1, solve_umfpack)) return 1;



  /* --------------------------------- Tâche 3 : plot ---------------------------------------------*/
  plot(mx, x0);

  /* ---------------------------------Tâche 4 : puissance -----------------------------------------*/

  /*
  Le choix de l'emplacement a été fait en amont en choisissant celui avec la plus petite variance. 
  Il suffit de remplacer la fonction rho_fenetre par rho_porte pour voir les différentes valeurs statistiques 
  (moyenne, variance...) et la puissance optimale .
  On trouve : fenêtre : 
  P* ≈ 51.5, σ ≈ 3.32 °C ;
  porte : P* ≈ −9.2 < 0, ce qui veut dire que le rafiateur devrait refroidir la pièce 
  pour homogenéiser la température (pas possible avec un radiateur). L'écart type est σ ≈ 4.88 °C. 
  Donc la position optimale est bien sous la fenêtre. 
  */

  //optimiser la puissance (raisonnement) : 
  /*
  1. la temp en chaque point de la pièce peu être vue comme une addition entre une température T0 et TR (radiateur)
  2. dans (EDP), on voit que l'échauffement apporté par le radiateur et directement proportionnel à la puissance (ou densité de puissance)
  => Tr(2*rho) = 2Tr(rho)
  3. On peut alors voir la T° en chaque point comme suit : T = T0 + alpha*Puissance, où la puissance se calcule par unité de hauteur
  et alpha est la solution du même problème mais pour une puissance de 1W/m qu'on peut résoudre dès qu'on connaît T0. 
  4. On calcule la variance dans la pièce en fonction de la puissance : 
  Var(T) = Var(T0 + alpha*P)= Var(T0) + P^2*Var(alpha) + 2PCov(T0,alp ha)
  5. On minimise ce polynôme : P'(puissance optimale) = - Cov(T0,alpha)/Var(alpha);
  */
 for (int i = 0; i < n; i++) x1[i] -= x0[i];   // x1 devient alpha = T(1) - T0  

  
  double* w;
  w = malloc(n*sizeof(double));
  if(w == NULL){
    printf("\n ERREUR : pas de mémoire pour vecteur des solutions\n\n");
    return 1;
  }


  calculer_poids(mx, w, n);
  double cov = covariance(x0,x1,w,n);
  double var_x1 = variance(x1,w,n);
  double P_opt = -cov/var_x1;

  double* T_opt; 
  T_opt = malloc(n*sizeof(double));
  if(T_opt == NULL){
    printf("\n ERREUR : pas de mémoire pour vecteur des solutions\n\n");
    return 1;
  }
 
  for(int i = 0; i<n;i++){
    T_opt[i] = x0[i] + P_opt*x1[i];
  }
  double sigma_min = ecart_type(T_opt,w,n);
  //afficher la valeur de l'écart -type
  printf("Sans radiateur : sigma0 = %g °C\n", ecart_type(x0, w, n));   /* IA */
  printf("Puissance optimale pour le radiateur le mieux placé en unité de puissance intégrée: P*[w/m/lambda] = %g W/m/lamda, sigma = %g °C\n", P_opt, sigma_min);   /* IA */
  printf("pour une pièce de hauteur 2m : P[W] =%g W\n",P_opt*H_PIECE*LAMBDA);
  // comparer sigma_min et le calcul √(Var(x0) − cov²/var_x1)
  printf("Écart-type du calcul direct %g, sigma_min = %g °C\n", sqrt(variance(x0,w,n)-cov*cov/var_x1), sigma_min);







      //partie flux
  


  /*
  raisonnement : 
  1. fourier q = -λ∂T/∂y.
  2. pour avoir le flux total phi, on intègre le long de la fenêtre. Cela revient à sommer : 
  Φ/λ = ∫ (−∂T/∂y) dx ≈ h × Σ wᵢ (T(xᵢ, 5 − h) − Tf) / h = Σ wᵢ (T(xᵢ, 5 − h) − Tf)
  */

  double k = (mx-1)/6;
  int my = 5*k+1;
  int num = 0;
  double flux = 0.0;
      for(int iy = 0; iy < my; iy++ ){    
        for(int ix = 0; ix < mx; ix++){
            if (type(mx, ix, iy) == PIECE){ 
              if(iy == 5*k-1&& k<=ix&&ix<=3*k){
              double weight = 0.0; //initialisation inutile mais pour éteindre un signal d'erreur
              if(ix == k||ix ==3*k){
                weight = 0.5;
              }
              else{
                weight = 1.0;
              }
              flux += weight*(T_opt[num]);
            }
               num++;


        }
    }
  }
  printf("Le flux sortant de la fenetre en unité de puissance intégrée phi [W/m/lambda] = %g \n", flux);
  printf("Le flux sortant de la fenetre pour une pièce d'air immobile et de 2m de hauteur = %g \n", flux*LAMBDA*H_PIECE);
  //globalement on voit que le flux sortant est plus ou moins égal à celui fourni par le radiateur, donc on oit que pour uniformiser la 
  // pièce, le radiateur a chauffé la pièce à la T° imposé par la porte.  
  


/* --------------------------------- Tâche 5 : résolution par SuperLU ----------------------------*/
  
  double *x_slu; 
  if(solve(mx, &n, rho_nul, &x_slu, solve_superlu)) return 1; 
  double ecart = 0.0; 
  for(int i = 0; i < n ; i++){
    double delta = fabs(x0[i] - x_slu[i]);
    if( delta > ecart) ecart = delta; 
  }
  printf("\n L'écart max entre les solutions des deux solveurs est e = %e\n",ecart );
  /* observation:  "L'écart max entre les solutions des deux solveurs est L'écart max entre les solutions des deux solveurs est e = 2.155964e-11"
  
  les deux solveurs donnent une solution très très proche. 
  La différence des solutions est 4-5 ordres de grandeurs plus grand que le résidu, 
  ceci est dû au conditionnement du laplacien car l'erreur de la résolution peut être = cond(A)*résidu
  donc si un des deux vecteurs est le bon, l'erreur peut quand même aller jusqu'a cond*résidu. 
  Or, le conditionnement d'un laplacien varie en 1/h^2 donc en mx^2 (avec cond vare comme ≈ mx² ≈ 2.5·10⁵)
  Donc il est logique que l'erreur soit 3-4-5 ordres de grandeurs plus haut que le résidu 
  (on doit diviser par 20°C pour comparaer deux grandeurs relatives). 


  mx  |    n    | UMFPACK CPU | UMFPACK wall | SuperLU CPU | SuperLU wall | résidu UMF | résidu SLU | écart max     IA
  ----+---------+-------------+--------------+-------------+--------------+------------+------------+-----------    IA
  103 |    7054 |  6.76e-03 s |   6.76e-03 s |  6.38e-03 s |   6.38e-03 s |  2.47e-15  |  4.56e-15  |  4.73e-13     IA
  205 |   27981 |  3.60e-02 s |   3.60e-02 s |  3.34e-02 s |   3.34e-02 s |  3.53e-15  |  6.61e-15  |  1.94e-12     IA
  301 |   60349 |  9.95e-02 s |   9.95e-02 s |  9.41e-02 s |   9.41e-02 s |  4.25e-15  |  8.91e-15  |  1.23e-11     IA
  505 |  169931 |  4.51e-01 s |   4.51e-01 s |  4.41e-01 s |   4.41e-01 s |  5.36e-15  |  1.02e-14  |  2.73e-11     IA
 1003 |  670504 |  3.58e+00 s |   3.58e+00 s |  3.46e+00 s |   3.46e+00 s |  7.59e-15  |  1.40e-14  |  1.11e-10     IA

 ! ce sont les valeurs de l'IA dans une VM pas les mêmes sur mon mac; 


  1.  QUESTION 1 : quel solveur est le meilleur ? 
  - les deux solveurs ont presque le même degré de précision 
  - les deux solveurs ont presque les mêmes valeurs pur la durée d'exeution 
  -> les deux solveurs sont équivalents en efficacité

  2. QUESTION 2 : Pouruqoi ? 
  
  Globalement, les deux solveurs font la factorisation LU de A (matrice crause) 
  de la même manière, avec une factorisation LU d'une matrice creuse. 
  La mémoire pourrait cependant les départager car factoriser veut dire augmenter le nombre de non-nuls 
  dans LU donc celui qui utilise le moins de nnz pourrait être le meilleur. 



  */


  //libérer la mémoire
  free(x0); free(x1); free(T_opt);free(w); free(x_slu);
  return 0;

}

