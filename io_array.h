#include "mpi.h"
#include "io_status.h"

int lrg(int n, int m, int p, int k, int i_loc);
int grl(int n, int m, int p, int k, int i_glob);
int get_max_rows(int n, int m, int p);
int get_rows(int n, int m, int p, int k);
int get_k(int n, int m, int p, int i_glob);
int read_matrix(double* a, int n, int m, int p, int k, const char* name, double* buf, MPI_Comm com);
int read_array(FILE *fp, double* a, int len);
void print_matrix(double* a, int n, int m, int p, int k, double* buf, int max_print, MPI_Comm com);
int print_array(double* a, int n, int rows, int printed_rows, int max_print);
void print_mass(double* a, int n, int m, int mm, int p, int k, double* buf, int max_print, MPI_Comm com);
io_status read_matrix_old(double* a, int n, int m, const char* name);
void print_matrix_old(double* a, int n, int m, int p);
void create_matrix(double* a, int n);
double f1(int n, int m, int i, int j);
double f2(int n, int m, int i, int j);
double f3(int n, int m, int i, int j);
double f4(int n, int m, int i, int j);
void init_matrix(double* a, int n, int m, int p, int k, int s);
void init_b(double* a, double* b, int n);
void set_block(double* a, double* block, int k, int i, int j, int n, int m, int flag);
void get_block(double* a, double* block, int k, int i, int j, int n, int m, int flag);
void get_row(double* a, double* buf, int kk, int k, int lim_1, int lim_2, int n, int m, int flag, int ost, int g);
void get_block_old(double* a, double* block, int i, int j, int n, int m);
void set_block_old(double* a, double* block, int i, int j, int n, int m);
int print_array_int(int* a, int n, int rows, int printed_rows, int max_print);
io_status read_matrix_old_second(double* a, int n, int m, const char* name);
io_status init_matrix_old(double* a, int n, int m, int k) ;
