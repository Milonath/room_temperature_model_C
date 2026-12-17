#include <math.h>
/* but : calculer deux normes : celle de Au-b et celle de b. 
*/

double residu(int *ia, int *ja, double *a, double *b, double *x, int n){
    // produit matrice vecteur Ax



    double norm_res = 0.0; 
    double norm_b = 0.0;

    for(int i = 0; i<n; i++){
        double sum=0.0; 
        for(int j = ia[i]; j <ia[i+1]; j++){
            sum+= a[j]*(x[ja[j]]);
            
        }
        double res = sum - b[i];
        norm_res += res * res;
        norm_b += b[i] * (b[i]);
    }
    return sqrt(norm_res/norm_b);
}

/* 

note théorique (voir slide 5 de lecon3.add)

utilisation optimale de la mémoire cache : "Manipuler des données «proches» en mémoire à des
moments «proches» dans le temps; c’est-à-dire avoir une localité temporelle et
«spatiale» des données et instructions dans votre code."
donc ici, 
- dans la boucle j, les valeurs de a et ja sont parcourues de manière consécutives (1,2,3...)
- toujours dans le boucle j, les valeurs dex qu'on utilise sont pas consécutives. Malgré cela, 
    le cache L1 d'un mac M4 fait environs une centaine de Ko (pour un cache de 100 Ko, on peut stocker 12500 doubles)
    donc on peut stocker dans le cache les variables consécutives x[ja[j]], x[ja[j]+1], x[ja[j]+2]... car on les utiliser de toute manère dans les opérations suivantes
    ex : pour la ligne 6 : Ligne 6 : on lit x[1], x[5], x[6], x[7], x[10].
            et pour la ligne 7 : on lit Ligne 7 : on a besoin de x[2], x[6], x[7], x[8], x[11].
            donc les valeurs qu'on a stockées sans utiliser pour i = 6 on les utilise dans i = 7
            donc aucun souci de rapidité de lecture
- les valeurs de a, ia, ja ne sont lues qu'une seule fois !!    
*/