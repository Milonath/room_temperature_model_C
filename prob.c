#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "prob.h"
#include "rho.h"
int type (int mx, int ix, int iy) {
    int k = (mx-1)/6; 
    int my = k*5+1;
    if (ix<0 || iy<0 || ix>=mx || iy>=my ||(ix<2*k && iy <3*k)) return OUT;
    else if (ix == 6*k && iy<=3*k && iy >=1*k) return PORTE;
    else if(iy==5*k && ix>=1*k &&ix<=3*k)return FENETRE;
    else return PIECE;

}

int prob(int mx, int *n, int **ia, int **ja, double **a, double **b, double (*rho)(double x, double y)){ 
if((mx<7) || (mx-1)%6!=0){
    printf("\nERReur : la valeur de mx ne permet pas une bonne découpe de la pièce\n");
    return 1;
}

/*
   But
   ===
   Générer le systèmxxe linéaire n x n 
                          
                             Au = b                                   

   qui correspond à la discrétisation sur une grille cartésienne 
   régulière m x m de l'équation de Poisson à deux dimensions
              
            d    d        d    d
         - == ( == u ) - == ( == u )  = 0     sur [0,1] x [0,1]
           dx   dx       dy   dy

  avec les conditions aux limites de Dirichlet
         
         u = 20     sur (0,y)                 , avec 0 <=  y  <= 1
         du/dn = 0  sur (1,y), (x,0) et (x,1) , avec 0 <= x,y <= 1 .

  La numérotation des inconnues est lexicographique, la direction x étant 
  parcourue avant celle de y. La matrice A est retournée dans le format 
  CRS qui est défini via trois tableaux : 'ia', 'ja' et 'a'.

  Arguments
  =========
  m  (input)  - nombre de points par direction dans la grille
                (les valeurs m inférieures à 2 ne sont pas valides) 
  n  (output) - pointeur vers le nombre d'inconnus dans le système
  ia (output) - pointeur vers le tableau 'ia' de la matrice A
  ja (output) - pointeur vers le tableau 'ja' de la matrice A
  a  (output) - pointeur vers le tableau 'a' de la matrice A
  b  (output) - pointeur vers le tableau 'b'

*/

    int  nnz, ix, iy, my, k,compteur, *indx, ind; 

    double invh2, Tp = 20.0, h, Tf = 0.0;
    k = (mx-1)/6; 
    my = k*5+1;
    h = 6.0/(mx-1);
    invh2 = 1.0/(h*h);

    indx = malloc((mx*my) * sizeof(int)); /* tableau qui donne l'indice à mettre dans ja en fonction de ix et iy */

    if (indx == NULL ) {
            printf("\n ERREUR : pas assez de mémoire pour générer indx\n\n");
            return 1;
        }

  
  
    compteur =0; 
    for(int j = 0; j<my;j++){
        for (int i = 0; i<mx; i++){
            if(type(mx,i,j) == PIECE){
                indx[i+j*mx] = compteur;
                
                compteur++;
                
            }
            else{
                indx[i+j*mx] = -1;
               
            }
        }
    }
    *n = compteur;
    nnz = 5*(*n); // on donne cette valeur parce qu'on sait que c'est maximum ça et on peut alloure de la mémoire
    /* allocation des tableaux */
    *ia  = malloc((*n + 1) * sizeof(int));
    *ja  = malloc(nnz * sizeof(int));
    *a   = malloc(nnz * sizeof(double));
    *b   = malloc(*n * sizeof(double));


    /* allocation réussite? */
     if (*ia == NULL || *ja == NULL || *a == NULL || *b == NULL) {
        printf("\n ERREUR : pas assez de mémoire pour générer le système\n\n");
        free(indx);
        return 1;
    }


    /* partie principale : remplissage de la matrice */

   
    nnz = 0;    // varibale qui donne le nomrbe de non nuls dans la matrice (utile pour remplir a et ja) 
    //chaque fois qu'on a un coeff non nul, on écris la valeur dans a et l'indice (qui vient du tableau indx) dans ja



    /* 
    ce que fait la boucle en deux parties : 

    partie de la boucle qui construit la diagonale (les coefficients de la temp. au point (ix,iy))
             l'équation de la T ici est 4T - T_S - T_N - T_E - T_W = 0 (ou rho si radiateur)

    partie de la boucle qui construit les coeff de  s points voisins de (ix,iy) 
             => on aura construit l'équation à 4 termes qui décrit la temp en chaque point (ix,iy)
            - si le voisin nord est OUT et les autres sont PIECE :
                4T - 2*T_S - T_E - T_O = h^2*rho
            - si les voisins sud et ouest sont OUT et les autres sont PIECE :
                4T - 2*T_N - 2*T_E = h^2*rho
            - si le voisin nord est la FENETRE et les autres sont PIECE :
                4T - T_S - T_E - T_O = h^2*rho + Tf
            etc.

            Règle générale : un voisin dont l'opposé est OUT compte double            IA
            (dans A s'il est PIECE, dans b s'il est PORTE ou FENETRE).                IA
            
    
            */
    for(iy= 0; iy<my; iy++){
        for(ix = 0; ix<mx;ix++){
            if(type(mx,ix,iy)!=PIECE){
                continue; // on prend pas en compte quand c'est pas une pièce car on esssaie de répertorier les inconnues
            }
            
                ind = indx[ix+mx * iy];
                //calcul des types des voisins pour la partie des voisins
                int nord = type(mx,ix,iy+1);
                int sud = type(mx, ix, iy-1);
                int est = type(mx,ix+1,iy);
                int ouest = type(mx,ix-1,iy);


                (*ia)[ind] = nnz; //pour l'instant ia n'a pas bougé depuis que le type n'a pas été PIECE (donc toujours le début d'une ligne)
                (*b)[ind] = rho(ix*h,iy*h); 
                
                //traitement du voisin sud
                if(sud == PIECE && nord == OUT){
                    (*a)[nnz] = -2.0 * invh2; 
                    (*ja)[nnz] = indx[ix+mx*(iy-1)];
                    nnz++;

                }
                else if(sud == PIECE){
                    (*a)[nnz] = -1.0 * invh2; 
                    (*ja)[nnz] = indx[ix+mx*(iy-1)];
                    nnz++;
                }
                else if(sud == PORTE && nord == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tp; 
                }
                else if(sud == FENETRE && nord == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tf;

                }
                else if(sud == FENETRE){
                    (*b)[ind]+=1.0 * invh2 *Tf;
                }
                else if(sud == PORTE){
                    (*b)[ind]+=1.0 * invh2 *Tp;
                }

                 //traitement du voisin ouest
                 if(ouest == PIECE && est == OUT){
                    (*a)[nnz] = -2.0 * invh2; 
                    (*ja)[nnz] = indx[ix-1+mx*iy];
                    nnz++;

                }
                else if(ouest == PIECE){
                    (*a)[nnz] = -1.0 * invh2; 
                    (*ja)[nnz] = indx[ix-1+mx*iy];
                    nnz++;
                }
                else if(ouest == PORTE && est == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tp; 
                }
                else if(ouest == FENETRE && est == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tf;

                }
                else if(ouest == FENETRE){
                    (*b)[ind]+=1.0 * invh2 *Tf;
                }
                else if(ouest == PORTE){
                    (*b)[ind]+=1.0 * invh2 *Tp;
                }

                (*a)[nnz] = 4.0 * invh2;
                (*ja)[nnz] = ind;
                nnz++;


                //traitemet du voisin est
                if(est == PIECE && ouest == OUT){
                    (*a)[nnz] = -2.0 * invh2; 
                    (*ja)[nnz] = indx[ix+1+mx*iy];
                    nnz++;

                }
                else if(est == PIECE){
                    (*a)[nnz] = -1.0 * invh2; 
                    (*ja)[nnz] = indx[ix+1+mx*iy];
                    nnz++;
                }
                else if(est == PORTE && ouest == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tp; 
                }
                else if(est == FENETRE && ouest == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tf;

                }
                else if(est == FENETRE){
                    (*b)[ind]+=1.0 * invh2 *Tf;
                }
                else if(est == PORTE){
                    (*b)[ind]+=1.0 * invh2 *Tp;
                }


                //traitement du voisin nord
                if(nord == PIECE && sud == OUT){
                    (*a)[nnz] = -2.0 * invh2; 
                    (*ja)[nnz] = indx[ix+mx*(iy+1)];
                    nnz++;

                }
                else if(nord == PIECE){
                    (*a)[nnz] = -1.0 * invh2; 
                    (*ja)[nnz] = indx[ix+mx*(iy+1)];
                    nnz++;
                }
                else if(nord == PORTE && sud == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tp; 
                }
                else if(nord == FENETRE && sud == OUT){
                    (*b)[ind]+= 2.0 * invh2 *Tf;

                }
                else if(nord == FENETRE){
                    (*b)[ind]+=1.0 * invh2 *Tf;
                }
                else if(nord == PORTE){
                    (*b)[ind]+=1.0 * invh2 *Tp;
                }    
            
        }
    }
  

    /* dernier élément du tableau 'ia' */
    (*ia)[*n] = nnz;
        free(indx);
    /* retour habituel de fonction */
    return 0;
}
