#include "io_array.h"
#include <cstring>
#include <stdio.h>
#include <stdlib.h>
double f1(int n, int i, int j) {
	return n - (i>j ? i : j);
}
double f2(int n, int i, int j) {
	(void) n;
	return (i>j ? i : j) + 1;
}
double f3(int n, int i, int j) {
	(void) n;
	return (i>j ? i-j : j-i);
}
double f4(int n, int i, int j) {
	(void) n;
	return 1/(double)(i+j+1);
}

double f (int s, int n, int i2, int j) {
    if (s == 1) return f1(n, i2, j);
    if (s == 2) return f2(n, i2, j);
    if (s == 3) return f3(n, i2, j);
    return f4(n, i2, j);
}  

io_status read_matrix_old(double* a, int n, int m, const char* name) {
	FILE *fp;
	int i=0, j=0;
	//printf(" ");
	if (!(fp=fopen(name, "r"))) {
		return ERROR_OPEN;
	}
	//printf(" ");
	for (i=0; i<n; i++) {
		for (j=0; j<m; j++) {
			if (fscanf(fp, "%lf", a+i*m+j)!=1) {
				fclose(fp);
				return ERROR_READ;
			}
		}
	}
	fclose(fp);
	return SUCCESS;
}

void print_matrix_old(double* a, int n, int m, int p) {
	int np=(n>p ? p : n);
	int mp=(m>p ? p : m);
	int i, j;
	for (i=0; i<np; i++){
		for (j=0; j<mp; j++){
			printf(" %10.3e", a[i*m+j]);
		}
		printf("\n");
	}
}
int lrg(int n, int m, int p, int k, int i_loc) {
    (void) n;
    (void) k;
    int i_loc_m = i_loc/m;
    int i_glob_m = i_loc_m*p + k;
    return i_glob_m*m + i_loc%m;
}

int grl(int n, int m, int p, int k, int i_glob) {
    (void) n;
    (void) k;
    int i_glob_m = i_glob/m;
    int i_loc_m = i_glob_m/p;
    return i_loc_m*m + i_glob%m;
}

int get_max_rows(int n, int m, int p) {
    int b=(n+m-1)/m;
    return (b+p-1)/p;
}
int get_rows(int n, int m, int p, int k) {
    int b=(n+m-1)/m;
    //std::min(m, n-b*m)
    //printf("RRRR %d %d \n", m, n);
    if (p>1) return (b%p <= k ? b/p : b/p + 1);
    else return b;
}
int get_k(int n, int m, int p, int i_glob) {
    (void) n;
    int i_glob_m = i_glob/m;
    return i_glob_m%p;
}
/*
void init_matrix(double* a, int n, int m, int p, int k, int s) {
    int i, j, i2;
	for (i=k*m; i<n; i+=p*m) {
	    int h=(i+m <n ? m : n - i);
	    for (i2=i; i2<i+h; i2++) {
		    for (j=0; j<n; j++) {
			    a[i2*n+j]=f(s, n, i2, j);
			    //printf("%e %d i2 %d j\n", a[i2*n+j], i2, j);
		    }
		}
	}
}
*/
void init_matrix(double* a, int n, int m, int p, int k, int s) {
    int i_loc, j_loc, i_glob, j_glob, rows;
    rows = get_rows(n, m, p, k);
    rows*=m;
    i_glob = lrg(n, m, p, k, rows-1);
    if (i_glob >= n) rows -= (m - n%m);
    //printf("rows %d\n", rows);
	for (i_loc=0; i_loc<rows; i_loc++) {
	    i_glob = lrg(n, m, p, k, i_loc);
	    //printf("i_glob %d j_glob %d %d\n", i_glob, i_loc, k);
	    //int mrows = (m <= n-i_glob*m ? m : n-i_glob*m);
	    //for (int i=0; i<m; i++) {
	        for (j_loc=0; j_loc<n; j_loc++) {
		        j_glob = j_loc;
		        a[i_loc*n + j_loc] = f(s, n, i_glob, j_glob);
		    }
		//}
	}
}


void get_block(double* a, double* block, int k, int i, int j, int n, int m, int flag) {
	int ost=n%m;
	double *t, *p;
	//memset(block, 0, m*m*sizeof(double));
	k--;
	int g = n/m;
	//if (ost!=0) g++;
	if ((i<k && j<g) || ost==0 || (flag == 0 && j<g)) {
		t=a+i*m*n+j*m;
		//printf("FFF0 i %d k %d j %d ost %d flad %d\n", i, k, j, ost, flag);
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				block[l*m+r]=p[r];
			}
		}
	} else if (j==g && (i<k || flag==0)) { //(lim_2==g && kk<k)
		t=a+i*m*n+j*m;
		//printf("FFF1\n");
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				block[l*m+r]=p[r];
			}
			memset(block+l*m + ost, 0, (m-ost)*sizeof(double));
		}
	} else if (j<g && i==k) {
		t=a+i*m*n+j*m;
		//printf("FFF2\n");
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				block[l*m+r]=p[r];
			}
		}
		memset(block+ost*m, 0, m*(m-ost)*sizeof(double));
	} else {
		t=a+i*m*n+j*m;
		//printf("FFF3 i %d j %d k %d g %d\n", i, j, k, g);
		for (int l=0; l<ost; l++) {
			
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				//printf("%d\n", i*m*n+j*m+l*n+r);
				block[l*m+r]=p[r];
			}
			memset(block+l*m + ost, 0, (m-ost)*sizeof(double));
		}
		memset(block+ost*m, 0, m*(m-ost)*sizeof(double));

	}
}
void get_row(double* a, double* buf, int kk, int k, int lim_1, int lim_2, int n, int m, int flag, int ost, int g) { //flag shows is n last string
    //int ost=n%m;
	double *t = a+ kk*m*n + lim_1*m, *p;
    int size = (lim_2 - lim_1 + 1)*m;
    
    //print_array(buf, n, m, 0, n);
    //printf("\n");
    int add = size - m + ost;
    k--;
    //int g = n/m;
    size = (size <= n ? size : add);
    //memset(buf, 0, size*m*sizeof(double));
	if (ost==0 || (kk<k && lim_2<g) || (flag == 0 && lim_2<g)) {
	    //if (ost!=0 && lim_2 == g) size = add;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<size; r++) {
				buf[l*size+r]=p[r];
				//printf("%d get1\n", l*size+r);
			}
		}
	} else if (lim_2==g && (kk<k || flag==0))  {
	    //printf("GET_ROW2 lim_2 %d kk %d k %d flag %d\n", lim_2, kk, k, flag);
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<add; r++) {
				buf[l*size+r]=p[r];
				//printf("%d get2\n", l*size+r);
			}
			if (add>=0) memset(buf+l*size+add, 0, (size - add)*sizeof(double));
			/*
			for (int r=add; r<size; r++) {
			    buf[l*size+r]=0;
			}
			*/
			
		}
	} else if (kk==k && lim_2<g) {
	    //printf("GET_ROW1\n");
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<size; r++) {
				buf[l*size+r]=p[r];
				//printf("%d get3\n", l*size+r);
			}
		}
		
		/*
		for (int l=ost; l<m; l++) {
		    p=t+l*n;
			for (int r=0; r<size; r++) {
				buf[l*size+r]=0;
				printf("%d get3\n", l*size+r);
			}
		}
		*/
		memset(buf+ost*size, 0, size*(m-ost)*sizeof(double));
	} else {
	    //printf("GET_ROW4 lim_2 %d kk %d k %d flag %d N %d m %d ost %d add %d size %d\n", lim_2, kk, k, flag, n, m, ost, add, size);
	    //print_array(buf, n, m, 0, n);
	    //print_array(buf, size, m, 0, n);
        //printf("\n");
        
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<add; r++) {
				buf[l*size+r]=p[r];
				//printf("%d get4\n", l*size+r);
			}
			if (add>=0) memset(buf+l*size+add, 0, (size - add)*sizeof(double));
			/*
			for (int r=add; r<size; r++) {
			    printf("%d get4\n", l*size+r);
			    buf[l*size+r]=0;
			    
			}
			*/
			

		}
		/*
		for (int l=ost; l<m; l++) {
		    p=t+l*n;
			for (int r=0; r<size; r++) {
				buf[l*size+r]=0;
				printf("%d get3\n", l*size+r);
			}
		}
		*/
		memset(buf+ost*size, 0, size*(m-ost)*sizeof(double));
	}
	//print_array(buf, size, m, 0, n);
    //printf("\n");
}

void set_block(double* a, double* block, int k, int i, int j, int n, int m, int flag) {
	int ost=n%m;
	double *t, *p;
	k--;
	int g = n/m;
	
	if ((i<k && j<g) || ost==0 || (flag == 0 && j<g)) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				p[r]=block[l*m+r];
			}
		}
	} else if (j==g && (i<k || flag==0)) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				p[r]=block[l*m+r];
			}
		}
	} else if (j<g && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				p[r]=block[l*m+r];
			}
		}
	} else {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				p[r]=block[l*m+r];
			}
		}
	}
}

void get_block_old(double* a, double* block, int i, int j, int n, int m) {
	int k=n/m, ost=n-k*m;
	double *t, *p;
	//printf("size1 %d ost %d\n", n, ost);
	if ((i<k && j<k) || ost==0) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				block[l*m+r]=p[r];
			}
		}
	} else if (i<k && j==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				block[l*m+r]=p[r];
			}
			
			memset(block+l*m + ost, 0, (m-ost)*sizeof(double));
		}
	} else if (j<k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				block[l*m+r]=p[r];
			}
		}
		memset(block+ost*m, 0, m*(m-ost)*sizeof(double));

		
	} else if (j==k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				//printf("%d\n", i*m*n+j*m+l*n+r);
				block[l*m+r]=p[r];
			}
			memset(block+l*m + ost, 0, (m-ost)*sizeof(double));
			
			
		}
		memset(block+ost*m, 0, m*(m-ost)*sizeof(double));
		
		
	}
}

void set_block_old(double* a, double* block, int i, int j, int n, int m) {
	int k=n/m, ost=n-k*m;
	double *t, *p;
	if (i<k && j<k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				p[r]=block[l*m+r];
			}
		}
	} else if (i<k && j==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				p[r]=block[l*m+r];
			}
		}
	} else if (j<k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				p[r]=block[l*m+r];
			}
		}
	} else if (j==k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				p[r]=block[l*m+r];
			}
		}
	}
}

int read_array(FILE *fp, double* a, int len) {
    for (int i=0; i<len; i++) {
        if (fscanf(fp, "%lf", a+i)!=1) return -2;
    }
    return 0;
}
int read_matrix(double* a, int n, int m, int p, int k, const char* name, double* buf, MPI_Comm com) {
    int main_k=0;
    FILE* fp;
    int err=0;
    if (k==main_k) {
        fp = fopen(name, "r");
        if (!fp) err=1;
    }
    //printf("err %d ", err);
    MPI_Bcast(&err, 1, MPI_INT, main_k, com);
    if (err) {
        if (k==main_k) {
            if (fp) fclose(fp);
            //fp=nullptr;
        }
        return err;
    }
    memset(buf, 0, n*m*sizeof(double));
    int b, max_b = (n + m - 1)/m;
    for (b=0; b<max_b; b++) {
        int owner = b%p;
        int rows = (m <= n-b*m ? m : n-b*m);
        int b_loc = b/p;
        if (k==main_k) {
            //err+=read_array(fp, buf, n*rows);
            //printf("n*rows %d \n", n*rows);
            //print_array(buf, n, rows, 0, n);
            if (owner == main_k) {
                //memcpy(a+b_loc*n*m, buf, n*rows);
                err+=read_array(fp, a+b_loc*n*m, n*rows);
            } else {
                err+=read_array(fp, buf, n*rows);
                MPI_Send(buf, n*rows, MPI_DOUBLE, owner, 0, com);
            }
            //print_array(a+b*n*m, n, rows, 0, n);
        } else {
            if (owner==k) {
                //printf("nnnn %d %d \n", n*rows, b*m*n);
                //print_array(buf, n, rows, 0, n);
                MPI_Status st;
                MPI_Recv(a+b_loc*m*n, n*rows, MPI_DOUBLE, main_k, 0, com, &st);
                //print_array(a+b*m*n, n, rows, 0, n);
            }
        }
    }
    if (k==main_k) {
        fclose(fp);
        //fp=nullptr;
    }
    MPI_Bcast(&err, 1, MPI_INT, main_k, com);
    if (err) return err;
    return 0;
}


int print_array(double* a, int n, int rows, int printed_rows, int max_print) {
    int p_n=(n>max_print ? max_print : n);
    if (printed_rows >= max_print) return 0;
    
    int p_r=(printed_rows+rows <= max_print ? rows : max_print - printed_rows);
    //printf("PRINT %d %d %d\n", printed_rows, rows, max_print, p_r);
    for (int i=0; i<p_r; i++) {
        for (int j=0; j<p_n; j++) 
            printf(" %10.3e", a[i*n+j]);
        printf("\n");
    }
    return p_r;
}
int print_array_int(int* a, int n, int rows, int printed_rows, int max_print) {
    int p_n=(n>max_print ? max_print : n);
    if (printed_rows >= max_print) return 0;
    int p_r=(printed_rows+rows <= max_print ? rows : max_print - printed_rows);
    for (int i=0; i<p_r; i++) {
        for (int j=0; j<p_n; j++) 
            printf(" %d", a[i*n+j]);
        printf("\n");
    }
    return p_r;
}

void print_matrix(double* a, int n, int m, int p, int k, double* buf, int max_print, MPI_Comm com) {
    int main_k=0;
    int b, max_b = (n+m-1)/m;
    int printed_rows=0;
    int max_pr = (max_print+m-1)/m;
    max_b = (max_b > max_pr ? max_pr : max_b);
    //printf("MAX_B %d\n", max_b);
    for (b=0; b<max_b; b++) {
        int owner = b%p;
        int b_loc = b/p;
        int rows = (m <= n-b*m ? m : n-b*m);
        // printf("bloc, %d %d %d \n", b_loc, rows, b_loc*n*m);
        if (k==main_k) {
            if (owner==main_k) {
                printed_rows += print_array(a+b_loc*n*m, n, rows, printed_rows, max_print);
            } else {
                MPI_Status st;
                MPI_Recv(buf, n*rows, MPI_DOUBLE, owner, 0, com, &st);
                printed_rows+=print_array(buf, n, rows, printed_rows, max_print);
            }
        } else {
            if (k==owner) {
                //printf("%d %e printed\n", b_loc*n*m, a[b_loc*n*m]);
                MPI_Send(a + b_loc*n*m, n*rows, MPI_DOUBLE, main_k, 0, com);
            }
        }
    }
}
void print_mass(double* a, int n, int m, int mm, int p, int k, double* buf, int max_print, MPI_Comm com) {
    int main_k=0;
    int b, max_b = (n+m-1)/m;
    int printed_rows=0;
    for (b=0; b<max_b; b++) {
        int owner = b%p;
        int b_loc = b/p;
        int rows = (m <= n-b*m ? m : n-b*m);
       // printf("bloc, %d %d %d \n", b_loc, rows, b_loc*n*m);
        if (k==main_k) {
            if (owner==main_k) {
                printed_rows += print_array(a+b_loc*mm*m, mm, rows, printed_rows, max_print);
            } else {
                MPI_Status st;
                MPI_Recv(buf, mm*rows, MPI_DOUBLE, owner, 0, com, &st);
                printed_rows+=print_array(buf, mm, rows, printed_rows, max_print);
            }
        } else {
            if (k==owner) {
                //printf("%d %e printed\n", b_loc*n*m, a[b_loc*n*m]);
                MPI_Send(a + b_loc*mm*m, mm*rows, MPI_DOUBLE, main_k, 0, com);
            }
        }
    }
}


io_status read_matrix_thread(double* a, int n, int m, int block, const char* name) {
	FILE *fp;
	int i, j;
	if (!(fp=fopen(name, "r"))) {
		return ERROR_OPEN;
	}
	int sqblock=block*block, mblock=m*block, K=0;
	for (i=0; i<n-n%block; i++) {
		for (j=0; j<m; j++) {
			if (j<m-m%block) {
				
				printf("%d %d\n", i*m+j, K-K%mblock+(i%block)*block+j%block+(j/block)*sqblock);
				if (fscanf(fp, "%lf", a+K-K%mblock+(i%block)*block+j%block+(j/block)*sqblock)!=1) {
					fclose(fp);
					return ERROR_READ;
				}
				
			} else {
				int bl=m%block;
				printf("%d %d\n", i*m+j, K-K%mblock+(i%block)*bl+j%block+(j/block)*sqblock);
				if (fscanf(fp, "%lf", a+K-K%mblock+(i%block)*bl+j%block+(j/block)*sqblock)!=1) {
					fclose(fp);
					return ERROR_READ;
				}
			}
			K++;
		}
	}
	int nl=n%block;
	int nlbl=nl*block;
	int init=n-nl;
	for (i=init; i<n; i++) {
		for (j=0; j<m; j++) {
			if (j<m-m%block) {
				
				printf("%d %d\n", i*m+j, K-K%mblock+(i%block)*block+j%block+(j/block)*nlbl);
				if (fscanf(fp, "%lf", a+K-K%mblock+(i%block)*block+j%block+(j/block)*nlbl)!=1) {
					fclose(fp);
					return ERROR_READ;
				}
				
			} else {
				int bl=m%block;
				printf("%d %d\n", i*m+j, K-K%mblock+(i%block)*bl+j%block+(j/block)*nlbl);
				if (fscanf(fp, "%lf", a+K-K%mblock+(i%block)*bl+j%block+(j/block)*nlbl)!=1) {
					fclose(fp);
					return ERROR_READ;
				}
			}
			K++;
		}
	}
	fclose(fp);
	return SUCCESS;
}
void print_matrix_thread(double* a, int n, int m, int block, int p) {
	int np=(n>p ? p : n);
	int mp=(m>p ? p : m);
	int i, j;
	for (i=0; i<block*(block-1); i+=block){
		for (j=0; j<block; j++){
			printf(" %10.3e", a[i+j*block*block+np+mp]);
		}
		printf("\n");
	}
}


/*
double f1(int n, int i, int j) {
	return n - (i>j ? i : j);
}
double f2(int i, int j) {
	return (i>j ? i : j) + 1;
}
double f3(int i, int j) {
	return (i>j ? i-j : j-i);
}
double f4(int i, int j) {
	return 1/(double)(i+j+1);
}
*/
/*
void create_matrix(double* a, int n, int m, int s, int k, int pthread) {
	int i, j, i2;
	(void) s;
	for (i=k*m; i<n; i+=pthread*m) {
	    int h=(i+m <n ? m : n - i);
	    for (i2=i; i2<i+h; i2++) {
		    for (j=0; j<n; j++) {
			    if (i2==j) a[i2*n+j]=1;
			    else a[i2*n+j]=0;
			    //printf("%e %d i2 %d j\n", a[i2*n+j], i2, j);
		    }
		}
	}
}
*/
void create_matrix(double* a, int n) {
	for (int i=0; i<n; i++) {
		for (int j=0; j<n; j++) {
			if (i!=j) a[i*n+j]=0;
			else a[i*n+j]=1;
		}
	}
}

io_status init_matrix_thread(double* a, int n, int m, int s, int k, int pthread) {
	int i, j, i2;
	for (i=k*m; i<n; i+=pthread*m) {
	    int h=(i+m <n ? m : n - i);
	    for (i2=i; i2<i+h; i2++) {
		    for (j=0; j<n; j++) {
			    a[i2*n+j]=f(i2, j, n, s);
			    //printf("%e %d i2 %d j\n", a[i2*n+j], i2, j);
		    }
		}
	}
	return SUCCESS;
}
void init_b(double* a, double* b, int n) {
	int i, k;
	double s=0, *p;
	for (i=0; i<n; i++) {
		p=a+i*n;
		for (k=0; k<n; k+=2) {
			s+=p[k];
		}
		b[i]=s;
		s=0;
	}
}

