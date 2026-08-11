#include "mpi.h"
//#include "io_array.h"
typedef struct {double x; int i;} pair;
void counterRes(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com, double* for_normas, double* r1, double* r2);
double pseudonorma(double* a, double* b, double* c, int n, int m, double* for_normas);
double mpi_pseudonorma(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com, double* for_normas);
double norma(double* a, int n);
double mpi_norma(double* c, int n, int m, int k, int p, MPI_Comm com, double* for_normas);
void matrix_mult_vector(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com);
void matrix_mult_matrix(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com);
int solve_Gauss_block(double* a, double* inverse, int* swap, int n);
void set(double* inverse, double* help, int* swap, int n);
void changeCols(double* a, int n, int i, int j);
void changeCols_block(double* a, int N, int i, int j, int m);
void mpi_changeCols(double* a, int n, int m, int j, int jj, int n_thread, int p);
void mpi_changeCols_block(double* a, int N, int i, int j, int m, int n_thread, int p);
void set_big(double* inverse, double* help, int* swap, int k, int N, int m);
void mpi_set_big(double* inverse, double* help, int* swap, int* inv_swap, int N, int m, int n_thread, int pp, MPI_Comm com);
void mpi_set_big_ost(double* inverse, double* help, int* swap, int* inv_swap, int N, int m, int n_thread, int pp, MPI_Comm com);
void create_trivial(double* a, int i, int j, int n, int m);
void block_multiply(double* inverse, int i, int j, int n, int m, double mnsgn);
void multiplication(double* a, double* b, double* result, int n, int m, int t);
void minus(double* a, double* block, int i, int j, int n, int m);
void row_minus(double* a, double* buf, int kk, int lim_1, int n, int m, int flag, int ost);
void set_zero(double* a, int k, int i, int j, int n, int m, int flag);
int solve_Gauss(double* a, double* inverse, int* swap, int N, double* block, double* block_help, double* block_inverse, int* block_swap, int block_n, int n_thread, int p, double* copy_block, int read, MPI_Comm com, int* inv_swap, double norm, double* buf, double* buf2);
void changeCols_pthread(double* a, int n, int m, int j, int jj, int n_thread, int p);
