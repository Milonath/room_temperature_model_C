#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#define PIECE 0
#define PORTE 1
#define FENETRE 2
#define OUT -1

int type (int mx, int ix, int iy) {
    int k = (mx-1)/6; 
    int my = k*5+1;
    if (ix<0 || iy<0 || ix>=mx || iy>=my) return OUT;
    else if (ix == 6*k && iy<=3*k && iy >=1*k) return PORTE;
    else if(iy==5*k && ix>=1*k &&ix<=3*k)return FENETRE;
    else return PIECE;

}

int prob(int mx, int *n, int **ia, int **ja, double **a, double **b) /* atteniotnici m est le nombre de points sur x (m = mx)*/
{
if((mx<7) || (mx-1)%6==0){
    printf("\nERReur : la valeur de mx ne permet pas une bonne découpe de la pièce\n");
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

    int  nnz, ix, iy, my, k,compteur, *indx; 

    double invh2, Tp = 20.0;

    if(mx <= 1) {
        printf("\n ERREUR : mx = %d n'est pas une valeur valide\n\n",mx);
        return 1;
    }
    invh2 = (mx-1)*(mx-1); /* h^-2 pour L=1 */
    *n  = (mx-1) * mx; /* nombre d'inconnues */
    nnz = 5 * (mx-1) * mx - 4 * mx+2; /* nombre d'éléments non nuls */

    /* allocation des tableaux */
 indx = malloc((mx*my) * sizeof(int)); /* tableau qui donne l'indice à mettre dans ja en fonction de ix et iy */

    *ia  = malloc((*n + 1) * sizeof(int));
    *ja  = malloc(nnz * sizeof(int));
    *a   = malloc(nnz * sizeof(double));
    *b   = malloc(*n * sizeof(double));
   
    /* allocation réussite? */

    if (*ia == NULL || *ja == NULL || *a == NULL || *b == NULL||*indx == NULL ) {
        printf("\n ERREUR : pas assez de mémoire pour générer le système\n\n");
        return 1;
    }

    /* partie principale : remplissage de la matrice */

    //ind = 0; /* au cas où mx<=1 */
    nnz = 0;
    for (iy = 0; iy < mx; iy++) {
        for (ix = 0; ix < mx-1; ix++) {
            /* numéro de l'équation */
            compteur = ix + (mx-1) * iy;
            /* marquer le début de la ligne suivante dans le tableau 'ia' */
            (*ia)[compteur] = nnz;

            /* calculer le membre de droite */
            (*b)[compteur] = 0.0; /* rho = 0 */
   
            /* remplissage de la ligne : voisin sud */
            if (iy == mx-1) { /* condition de Neumann, bord nord */              
                (*a)[nnz] = -2*invh2;
                (*ja)[nnz] = compteur - mx+1;
                nnz++;
            } else if (iy > 0) { /* milieu du domaine */
                (*a)[nnz] = -invh2; 
                (*ja)[nnz] = compteur - mx+1;
                nnz++;
            } 

            /* remplissage de la ligne : voisin ouest */
            if (ix == mx-2) { /* condition de Neumann, bord est */   
                (*a)[nnz] = -2*invh2; 
                (*ja)[nnz] = compteur - 1;
                nnz++;
            } else if (ix > 0) { /* milieu du domaine */
                (*a)[nnz] = -invh2; 
                (*ja)[nnz] = compteur - 1;
                nnz++;
            } else if (ix == 0) { /* condition de Dirichlet, bord est */
                (*b)[compteur] += Tp*invh2; 
            }

            /* remplissage de la ligne : élément diagonal */
            (*a)[nnz] = 4.0*invh2;
            (*ja)[nnz] = compteur;
            nnz++;

            /* remplissage de la ligne : voisin est */
            if (ix < mx-2) { /* milieu du domaine */
                (*a)[nnz] = -invh2;
                (*ja)[nnz] = compteur + 1;
                nnz++;
            } 

            /* remplissage de la ligne : voisin nord */
            if (iy == 0) { /* condition de Neumann, bord sud */         
                (*a)[nnz] = -2*invh2; 
                (*ja)[nnz] = compteur + mx-1;
                nnz++;
            } else if (iy < mx-1) { /* milieu du domaine */
                (*a)[nnz] = -invh2;
                (*ja)[nnz] = compteur + mx-1;
                nnz++;
            }
        }
    }

    /* dernier élément du tableau 'ia' */
    (*ia)[compteur + 1] = nnz;

    /* retour habituel de fonction */
    return 0;
}
