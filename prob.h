/* prototype */
int prob(int m, int *n, int **ia, int **ja, double **a, double **b, double (*rho)(double x, double y));
#define PIECE 0
#define PORTE 1
#define FENETRE 2
#define OUT -1
#define TP 20.0 
#define TF 0.0

int type (int mx, int ix, int iy);