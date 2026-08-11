#include "mpi.h"
//#include "io_status.h"
#include "io_array.h"
#include "solve.h"
#include <stdio.h>
#include <sys/resource.h>
#include <sys/time.h>
#include <stdlib.h>
#include <time.h>

int error(int error_flag, int n_thread, int p, MPI_Comm com) {
    int error_fl = 0;
    if (n_thread!=0) MPI_Send(&error_flag, 1, MPI_INT, 0, 0, com);
    else {
       for (int h=1; h<p; h++) {
           MPI_Status st;
           MPI_Recv(&error_fl, 1, MPI_INT, h, 0, com, &st);
           if (error_fl>0) error_flag=error_fl;
       }
    }
    MPI_Bcast(&error_flag, 1, MPI_DOUBLE, 0, com);
    if (error_flag>0) {
        return 2;
    }
    return 0;
}
int submain(int argc, char* argv[], int n, int pp, int read, int m, int *swap, int *inv_swap, int p, int ret, int max_rows, int rows, int i_glob, int j, int ii, int i, int task, char* name, int my_rank, int* block_swap, double* a, double *block, double *x, double *for_normas, double *copy_block, double *buf, double* buf2, double *block_inverse, double *block_help, double *test_ans, double t1=0, double t2=0, double r1=-1, double r2=-1) {
    int error_flag = 0, flag = 0;
    if (!(((argc==6) || (argc==5)) && (sscanf(argv[1], "%d", &n)==1) && (sscanf(argv[2], "%d", &m)==1) && n>0 && m>0 && m<=n && (sscanf(argv[3], "%d", &pp)==1) && pp>=0 && (sscanf(argv[4], "%d", &read)==1) && read>=0 && read<=4)){
		fprintf(stderr, "Usage: %s n m pp k [filename]\n", argv[0]);
		//MPI_Abort(MPI_COMM_WORLD, 1);
		//MPI_Finalize();
		error_flag=2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) return flag;
	if (read==0) {
		name=argv[5];
	} 
	max_rows = get_max_rows(n, m, p);
	if (!(a=(double*)malloc((n*max_rows*m)*sizeof(double)))) {
		fprintf(stderr, "Not enough memory!\n");
		error_flag=2;
		//MPI_Abort(MPI_COMM_WORLD, 1);
		//MPI_Finalize();
		
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
	    }
	    return flag;
	}
	if (!(swap=(int*)malloc((n*1)*sizeof(int)))) {
		fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 2);
		free(a);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
	        free(swap);
	    }
	    return flag;
	}
	
	if (!(inv_swap=(int*)malloc((n*1)*sizeof(int)))) {
		fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 2);
		free(a);
		free(swap);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
	    }
	    return flag;
	}
	
	if (!(x=(double*)malloc((n*max_rows*m)*sizeof(double)))) {
		fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 3);
		free(a);
		free(swap);
		free(inv_swap);
		//MPI_Finalize();
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
	    }
	    return flag;
	}
	
	if (!(for_normas=(double*)malloc((max_rows*m)*sizeof(double)))) {
		fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 4);
		free(a);
		free(swap);
		free(inv_swap);
		free(x);
		//MPI_Finalize();
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
	    }
	    return flag;
	}
	if (!(block=(double*)malloc((m*m)*sizeof(double)))) {
		fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 7);
		free(a);
		free(swap);
		free(inv_swap);
		free(x);
		free(for_normas);
		//MPI_Finalize();
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
	    }
	    return flag;
	}
	if (!(copy_block=(double*)malloc((m*m)*sizeof(double)))) {
	    fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 8);
		free(a);
		free(swap);
		free(inv_swap);
		free(x);
		free(for_normas);
		free(block);
		//MPI_Finalize();
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
	    }
	    return flag;
	}
	if (!(buf=(double*)malloc((n*m + 1)*sizeof(double)))) {
	    fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 9);
		free(a);
		free(swap);
		free(inv_swap);
		free(x);
		free(for_normas);
		free(block);
		free(copy_block);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
	    }
	    return flag;
	}

    flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
    if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
	    }
	    return flag;
	}
    flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
    if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
	    }
	    return flag;
	}
	if (!(test_ans=(double*)malloc((n*max_rows*m)*sizeof(double)))) {
	    fprintf(stderr, "Not enough memory!\n");
		free(a);
		free(swap);
		free(inv_swap);
		free(x);
		free(for_normas);
		free(block);
		free(copy_block);
        free(buf);
        error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
		    free(test_ans);
	    }
	    return flag;
	}
	
    if (my_rank==0) {
        for (int i=0; i<n; i++) swap[i]=i;
    }

	
    
    if (read==0) {
		ret=read_matrix(a, n, m, p, my_rank, name, buf, MPI_COMM_WORLD);
		if (ret!=0) {
			switch(ret) {
				case ERROR_OPEN:
					fprintf(stderr, "Cannot open %s\n", name);
					break;
				case ERROR_READ:
					fprintf(stderr, "Cannot read %s\n", name);
					break;
				default:
					fprintf(stderr, "Unknown error %d %s\n", ret, name);
			}
			//MPI_Abort(MPI_COMM_WORLD, 10);
			free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
            free(buf);
            free(test_ans);
			error_flag = 2;
		} 
	} else {
	    init_matrix(a, n, m, p, my_rank, read);
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
		    free(test_ans);
	    }
	    return flag;
	}
	
	rows = get_rows(n, m, p, my_rank);
    rows*=m;
    i_glob = lrg(n, m, p, my_rank, rows-1);
    j=0;
    if (i_glob >= n) rows -= (m - n%m);
	for (i=0; i<rows; i++) {
	    ii = lrg(n, m, p, my_rank, i); 
        for (j=0; j<ii; j++) x[i*n+j] = 0;
        x[i*n+j] = 1;
        for (j=ii+1; j<n; j++) x[i*n+j] = 0;
    }
	
	print_matrix(a, n, m, p, my_rank, buf, pp, MPI_COMM_WORLD);
	
	
	if (!(block_swap=(int*)malloc((1*m)*sizeof(int)))) {
        fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 11);
		free(a);
	    free(swap);
	    free(inv_swap);
	    free(x);
	    free(for_normas);
	    free(block);
	    free(copy_block);
        free(buf);
        free(test_ans);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
		    free(test_ans);
		    free(block_swap);
	    }
	    return flag;
	}
	if (!(block_inverse=(double*)malloc((m*m)*sizeof(double)))) {
	    fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 13);
		free(a);
	    free(swap);
	    free(inv_swap);
	    free(x);
	    free(for_normas);
	    free(block);
	    free(copy_block);
        free(buf);
        free(test_ans);
        free(block_swap);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
		    free(test_ans);
		    free(block_swap);
		    free(block_inverse);
	    }
	    return flag;
	}
	if (!(block_help=(double*)malloc((m*m)*sizeof(double)))) { //BLOCK m*m
	    fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 14);
		free(a);
	    free(swap);
	    free(inv_swap);
	    free(x);
	    free(for_normas);
	    free(block);
	    free(copy_block);
        free(buf);
        free(test_ans);
        free(block_swap);
        free(block_inverse);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
		    free(test_ans);
		    free(block_swap);
		    free(block_inverse);
		    free(block_help);
	    }
	    return flag;
	}
	
	if (!(buf2=(double*)malloc((n*m + 1)*sizeof(double)))) { //BLOCK m*m
	    fprintf(stderr, "Not enough memory!\n");
		//MPI_Abort(MPI_COMM_WORLD, 14);
		free(a);
	    free(swap);
	    free(inv_swap);
	    free(x);
	    free(for_normas);
	    free(block);
	    free(copy_block);
        free(buf);
        free(test_ans);
        free(block_swap);
        free(block_inverse);
        free(block_help);
		error_flag = 2;
	}
	flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	if (flag>0) {
	    if (error_flag==0) {
	        free(a);
		    free(swap);
		    free(inv_swap);
		    free(x);
		    free(for_normas);
		    free(block);
		    free(copy_block);
		    free(buf);
		    free(test_ans);
		    free(block_swap);
		    free(block_inverse);
		    free(block_help);
		    free(buf2);
	    }
	    return flag;
	}

	
	//SOLVE
	double norm=mpi_norma(a, n, m, my_rank, p, MPI_COMM_WORLD, for_normas);
	t1=clock();
	//solve_Gauss(double* a, double* inverse, int* swap, int N, double* block, double* block_help, double* block_inverse, int* block_swap, int block_n, int n_thread, int p, double* copy_block, double* error_flag, int read, MPI_Comm com, double* for_normas)
	//printf("CCCCCCCCCCCCc\n");
	ret = solve_Gauss(a, x, swap, n, block, block_help, block_inverse, block_swap, m, my_rank, p, copy_block, read, MPI_COMM_WORLD, inv_swap, norm, buf, buf2);
	
	/*
	for (int i=0; i<m; i++) {
	    for (int j=0; j<2; j++) {
	        buf[i*n+j] = i*n + j;
	    }
	    for (int j=0; j<3; j++) {
	        buf2[i*n+j] = n*m - i*n + j;
	    }
	    for (int j=0; j<m; j++) {
	        block[i*m+j] = 7;
	    }
	    printf("MULT\n");
	    print_array(block, m, m, 0, n);
	    print_array(buf, m, m, 0, n);
	    multiplication(block, buf, buf_ans_2, m, m, 1);
	    printf("END MULT\n");
	    print_array(buf_ans_2, n, m, 0, n);
	    printf("MULT2\n");
	    print_array(block, m, m, 0, n);
	    print_array(buf2, 2, m, 0, n);
	    multiplication(block, buf2, buf_ans_2, m, m, 2);
	    printf("END MULT\n");
	    print_array(buf_ans_2, 2, m, 0, n);
	}
	*/
	
	//print_matrix(a, n, m, p, my_rank, buf, pp, MPI_COMM_WORLD);
	t1=(clock()-t1)/CLOCKS_PER_SEC;
	if (ret==-2) {
	    r1 = -1;
	    r2 = -1;
	    if (my_rank==0) printf("Degenerate matrix!\n");
	} else {
	    //printf("RESULT %e\n", mpi_pseudonorma(a, test, test_ans, n, m, my_rank, p, MPI_COMM_WORLD, for_normas));
        //print_mass(for_normas, n, m, 1, p, my_rank, buf, pp, MPI_COMM_WORLD);
	    //if (my_rank==0) printf("ANSWER\n");
	    //print_matrix(test_ans, n, m, p, my_rank, buf, pp, MPI_COMM_WORLD);
	    //if (my_rank==0) printf("ANSWER\n");
	    //print_mass(test_ans, n, m, 1, p, my_rank, buf, pp, MPI_COMM_WORLD);
	    
	    //printf("%d NTHREAD\n", my_rank);
	    if (read==0) {
		    //ret=read_matrix_old(x, n, n, name);
		    ret=read_matrix(x, n, m, p, my_rank, name, buf, MPI_COMM_WORLD);
		    if (ret!=0) {
			    switch(ret) {
				    case ERROR_OPEN:
					    fprintf(stderr, "Cannot open %s\n", name);
					    break;
				    case ERROR_READ:
					    fprintf(stderr, "Cannot read %s\n", name);
					    break;
				    default:
					    fprintf(stderr, "Unknown error %d %s\n", ret, name);
			    }
			    //MPI_Abort(MPI_COMM_WORLD, 15);
			    free(a);
	            free(swap);
	            free(inv_swap);
	            free(x);
	            free(for_normas);
	            free(block);
	            free(copy_block);
                free(buf);
                free(test_ans);
                free(block_swap);
                free(block_inverse);
                free(block_help);
                free(buf2);
                error_flag = 2;
		    } 
	    } else {
		    //ret=init_matrix_old(x, n, n, read);
		    init_matrix(x, n, m, p, my_rank, read);
	    }
	    //printf("%d 2 NTHREAD\n", my_rank);
	    flag = error(error_flag, my_rank, p, MPI_COMM_WORLD);
	    if (flag>0) {
	        if (error_flag==0) {
	            free(a);
		        free(swap);
		        free(inv_swap);
		        free(x);
		        free(for_normas);
		        free(block);
		        free(copy_block);
		        free(buf);
		        free(test_ans);
		        free(block_swap);
		        free(block_inverse);
		        free(block_help);
		        free(buf2);
	        }
	        return flag;
	    }
	    
	    if (my_rank==0) printf("Inverse matrix:\n");
	    print_matrix(a, n, m, p, my_rank, buf, pp, MPI_COMM_WORLD);
	    
    /*
	    
	    if (ar[0].error_flag<1) {
		    t2=get_full_time ();
		    counterRes(x, a, block, &r1, &r2, n, m, for_normas);
		    t2=(get_full_time()-t2)/CLOCKS_PER_SEC;
		    printf("Inverse matrix X: \n");
		    print_matrix_old(a, n, n, pp);
	    } else {
		    r1=-1;
		    r2=-1;
		    printf("Degenerate matrix!\n");
	    }
    */
        t2=clock();
        counterRes(x, a, test_ans, n, m, my_rank, p, MPI_COMM_WORLD, for_normas, &r1, &r2);
        t2=(clock()-t2)/CLOCKS_PER_SEC;
        //printf("%d 3 NTHREAD\n", my_rank);
    }
    
    if (my_rank==0) printf ("%s : Task = %d Res1 = %e Res2 = %e T1 = %.2f T2 = %.2f S = %d N = %d M = %d\n", argv[0], task, r1, r2, t1, t2, read, n, m);

    //print_matrix(test_ans, n, m, p, my_rank, buf, pp, MPI_COMM_WORLD);
    
    
	free(a);
    free(swap);
    
    free(inv_swap);
    free(x);
    free(for_normas);
    
    free(block);
    
    free(copy_block);
    
    free(buf);
    //free(buf2);
    
    //free(buf_ans);
    //free(buf_ans_2);
    
    free(test_ans);
    free(block_swap);
    free(block_inverse);
    free(block_help);
    free(buf2);
    //printf("%d 4 NTHREAD\n", my_rank);
    return 0;
}



int main(int argc, char* argv[]){ 
    MPI_Init (&argc, &argv);
	int n=-1, pp=-1, read=-1, m=-1, *swap=nullptr, *inv_swap=nullptr, p=0;
	int ret=0, max_rows=0, rows=0, i_glob=0, j=0, ii=0, i=0;
	int task=13;
	char* name=0;
	int my_rank=0, *block_swap=nullptr;
	
	double* a=nullptr, *block=nullptr, *x=nullptr, *for_normas=nullptr, *copy_block=nullptr, *buf=nullptr, *buf2 = nullptr, *block_inverse=nullptr, *block_help=nullptr, *test_ans=nullptr, t1=0; //erase block *buf_ans_2=nullptr, 
	double t2=0, r1=-1, r2=-1; //norm=0;
	//io_status rett;
	
	MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
	MPI_Comm_size(MPI_COMM_WORLD, &p);
	
	submain(argc, argv, n, pp, read, m, swap, inv_swap, p, ret, max_rows, rows, i_glob, j, ii, i, task, name, my_rank, block_swap, a, block, x, for_normas, copy_block, buf, buf2, block_inverse, block_help, test_ans, t1, t2, r1, r2);
	MPI_Finalize ();
	return 0;
}
