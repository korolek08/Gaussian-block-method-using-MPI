#include "io_array.h"
//#include "io_status.h"
#include "solve.h"
#include <stdio.h>
#include <math.h>
#include <cstring>
#define eps 1e-16



double pseudonorma(double* a, double* b, double* c, int n, int m, double* for_normas){
	int k=n/m, l=n-k*m, i, j, t, v, h, r, s, ah, q;
	int bl=(l!=0 ? k+1: k);
	double sum=0, s00=0, s01=0, s02=0, s10=0, s20=0, s11=0, s12=0, s21=0, s22=0, SUM=0, mx=0, ss=0, *pc;
	//for (i=0; i<n; i++) for_normas[i]=0;
	for (i=0; i<bl; i++) {
		for (j=0; j<bl; j++) {
			v=(i<k ? m : l);
			h=(j<k ? m : l);
			for (r=0; r<v; r++) {
				for (t=0; t<h; t++) {
					c[r*v+t]=0;
				}
			}
			
			for (s=0; s<bl; s++) {
				ah=(s<k ? m : l);
				double *pa=a+i*n*m+s*m;
				double *pb=b+s*n*m+j*m;
				
				int v3=v%3;
				int h3=h%3;
				for (r=0; r<v3; r++) {
					for (t=0; t<h3; t++) {
						sum=0;
						for (q=0; q<ah; q++) sum+=pa[r*n+q]*pb[q*n+t];
						c[r*v+t]+=sum;
					}
					for (; t<h; t+=3) {
						s00=0; s01=0; s02=0;
						for (q=0; q<ah; q++) {
							s00+=pa[r*n+q]*pb[q*n+t];
							s01+=pa[r*n+q]*pb[q*n+t+1];
							s02+=pa[r*n+q]*pb[q*n+t+2];
						}
						c[r*v+t]+=s00;
						c[r*v+t+1]+=s01;
						c[r*v+t+2]+=s02;
					}
				}
				
				for (; r<v; r+=3) {
					for (t=0; t<h3; t++) {
						s00=0; s10=0; s20=0;
						for (q=0; q<ah; q++) {
							s00+=pa[r*n+q]*pb[q*n+t];
							s10+=pa[(r+1)*n+q]*pb[q*n+t];
							s20+=pa[(r+2)*n+q]*pb[q*n+t];
						}
						c[r*v+t]+=s00;
						c[(r+1)*v+t]+=s10;
						c[(r+2)*v+t]+=s20;
					}
					for (; t<h; t+=3) {
						s00=0; s01=0; s02=0;
						s10=0; s11=0; s12=0;
						s20=0; s21=0; s22=0;
						for (q=0; q<ah; q++) {
							s00+=pa[r*n+q]*pb[q*n+t];
							s01+=pa[r*n+q]*pb[q*n+t+1];
							s02+=pa[r*n+q]*pb[q*n+t+2];
							s10+=pa[(r+1)*n+q]*pb[q*n+t];
							s11+=pa[(r+1)*n+q]*pb[q*n+t+1];
							s12+=pa[(r+1)*n+q]*pb[q*n+t+2];
							s20+=pa[(r+2)*n+q]*pb[q*n+t];
							s21+=pa[(r+2)*n+q]*pb[q*n+t+1];
							s22+=pa[(r+2)*n+q]*pb[q*n+t+2];
						}
						c[r*v+t]+=s00;
						c[r*v+t+1]+=s01;
						c[r*v+t+2]+=s02;
						c[(r+1)*v+t]+=s10;
						c[(r+1)*v+t+1]+=s11;
						c[(r+1)*v+t+2]+=s12;
						c[(r+2)*v+t]+=s20;
						c[(r+2)*v+t+1]+=s21;
						c[(r+2)*v+t+2]+=s22;
					}
				}
			}
			
			for (t=0; t<h; t++) {
				pc=c+t;
				for (r=0; r<v; r++) {
					//s+=((t=p[j*n])>0 ? t : -t);
					ss=pc[r*v];
					ss=(r==t && i==j ? ss-1: ss);
					SUM+=(ss>0 ? ss: -ss);
				}
				/*printf ("S %.3e \n", s);*/
				for_normas[m*j+t]+=SUM;
				SUM=0;
			}
			/*
			printf("C\n");
			print_matrix_old(c, v, h, m);
			printf("\n");
			print_matrix_old(for_normas, 1, n, n);
			printf("\n");
			*/
		}
	}
	
	for (i=0; i<n; i++) {
		if (for_normas[i]>mx) mx=for_normas[i];
	}
	
	return mx;
}


double mpi_pseudonorma(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com, double* for_normas) {
    int rows = get_rows(n, m, p, k);
    int max_rows = get_max_rows(n, m, p);
    //typedef struct {double x; int i;} pair;
    //int max_b = (m+n-1)/m;
    int src = (k + p + 1) % p;
    int dst = (k + p - 1) % p;
    int nnn=0;
    int lk_m = 0;
    int i_m=0;
    double* pc;
    //int max_b = (m + n - 1)/m;
    //printf("ROWS %d\n", rows);
    //printf("MAX_ROWS %d\n", max_rows);
    memset(c, 0, max_rows*n*m*sizeof(double));
    memset(for_normas, 0, max_rows*m*sizeof(double));
    for (int l=0; l<p; l++) {
        int lk = (k + l)%p;
        int lk_rows = get_rows(n, m, p, lk);
        //printf("LK_ROWS %d\n", lk_rows);
        for (int lk_i=0; lk_i<lk_rows; lk_i++) {
            for (int i=0; i<rows; i++) {
                int ttt = lrg(n, m, p, lk, lk_i*m + m-1);
                lk_m = (ttt < n ? m : n - 1 - ttt + m);
                ttt = lrg(n, m, p, k, i*m + m-1);
                i_m = (ttt < n ? m : n - 1 - ttt + m);
                //printf("I_M %d %d %d %d %d\n", i, lk_m, lk, lk*m + lk_i*m + m , ttt);
                for (int zz=0; zz<n; zz++) {
                    for (int ii=0; ii<i_m; ii++) {
                        double s=0;
                        for (int jj=0; jj<lk_m; jj++) { //lk_m 
                            nnn = lrg(n, m, p, lk, lk_i*m + jj);
                            //printf("mult %d %d %e %e\n", lk_i*m + jj, nnn, a[i*m*n + ii*n + nnn], b[lk_i*m + jj]);
                            
                                //printf("mult %d %d %e %e\n", lk_i*m + jj, nnn, a[i*m*n + ii*n + nnn], b[lk_i*m*n + zz + jj]);
                                s+=a[i*m*n + ii*n + nnn]*b[(lk_i*m + jj)*n + zz];
                        }
                        //printf("finish %d %e\n", lrg(n, m, p, k, i*m + ii), c[i*m + ii]);
                        c[(i*m + ii)*n + zz]+=s;
                        
                        //if (lrg(n, m, p, k, i*m + ii)==zz) c[(i*m + ii)*n + zz]-=1;
                    }
                    
                }
            }
        }
        
        MPI_Status st;
        MPI_Sendrecv_replace(b, max_rows*m*n, MPI_DOUBLE, dst, 0, src, 0, com, &st);
    }
    pair buf;
    int rrows=0, i_glob=0;
    rrows = rows;
    rrows*=m;
    i_glob = lrg(n, m, p, k, rrows-1);
    if (i_glob >= n) rrows -= (m - n%m);
    if (rows>0) {
        for (int zz=0; zz<n; zz++) {
            pc = c + zz;
            double ss=0;
            double SUM=0;
            for (int i=0; i<rows; i++) {
                int ttt = lrg(n, m, p, k, i*m + m-1);
                i_m = (ttt < n ? m : n - 1 - ttt + m);
                for (int ii=0; ii<i_m; ii++) {
                    ss = pc[(i*m + ii)*n];
                    if (lrg(n, m, p, k, i*m + ii)==zz) ss-=1;
                    SUM+=(ss>0 ? ss: -ss);
                }
            }
            int main_k=get_k(n, m, p, zz);
            if (main_k==k) for_normas[grl(n, m, p, k, zz)]+=SUM;
            else {
                buf.x = SUM;
                buf.i = zz;
                MPI_Send(&buf, 1, MPI_DOUBLE_INT, main_k, 0, com);
            } 
        }
        
        
        
        
        for (int z=0; z<k; z++) {
            int ROWS = get_rows(n, m, p, z);
            //rrows*=m;
            //i_glob = lrg(n, m, p, z, rrows-1);
            //if (i_glob >= n) rrows -= (m - n%m);
            //printf("rows %d %d\n", z, rrows);
            //rrows = n - rrows;
            if (ROWS > 0) {
                for (int r=0; r<rrows; r++) {
                    MPI_Status st;
                    MPI_Recv(&buf, 1, MPI_DOUBLE_INT, z, 0, com, &st);
                    for_normas[grl(n, m, p, k, buf.i)]+=buf.x;
                }
            }
        }
        for (int z=k+1; z<p; z++) {
            int ROWS = get_rows(n, m, p, z);
            //rrows = get_rows(n, m, p, z);
            //rrows*=m;
            //i_glob = lrg(n, m, p, z, rrows-1);
            //if (i_glob >= n) rrows -= (m - n%m);
            //printf("rows %d %d\n", z, rrows);
            //rrows = n - rrows;
            if (ROWS>0) {
                for (int r=0; r<rrows; r++) {
                    MPI_Status st;
                    MPI_Recv(&buf, 1, MPI_DOUBLE_INT, z, 0, com, &st);
                    for_normas[grl(n, m, p, k, buf.i)]+=buf.x;
                }
            }
        }
    }
    double mx=0, t=0, potential=0;
    //printf("rows %d %d\n", k, rrows);
    for (int z=0; z<rrows; z++) {
        mx = (mx < (t=for_normas[z]) ? t : mx);
    }
    if (k!=0) MPI_Send(&mx, 1, MPI_DOUBLE, 0, 0, com);
    else {
        for (int z=1; z<p; z++) {
            MPI_Status st;
            MPI_Recv(&potential, 1, MPI_DOUBLE, z, 0, com, &st);
            mx = (mx < potential ? potential : mx);
        }
    }
    MPI_Bcast(&mx, 1, MPI_DOUBLE, 0, com);
    return mx;
}


void counterRes(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com, double* for_normas, double* r1, double* r2) {
	if (n<=11000) {
		*r1=mpi_pseudonorma(a, b, c, n, m, k, p, com, for_normas);
		*r2=mpi_pseudonorma(b, a, c, n, m, k, p, com, for_normas);
		
	}
	else {
		*r1=0;
		*r2=0;
	}
}

double norma(double* a, int n) {
	int i, j;
	double* p, s=0, mx=0, t=0;
	for (i=0; i<n; i++) {
		p=a+i;
		for (j=0; j<n; j++) {
			s+=((t=p[j*n])>0 ? t : -t);
		}
		if (s>=mx) {
			mx=s;
		}
		s=0;
	}
	return mx;
}


double mpi_norma(double* c, int n, int m, int k, int p, MPI_Comm com, double* for_normas) {
    int rows = get_rows(n, m, p, k);
    int max_rows = get_max_rows(n, m, p);
    typedef struct {double x; int i;} pair;
    //int max_b = (m+n-1)/m;
    //int src = (k + p + 1) % p;
    //int dst = (k + p - 1) % p;
    //int nnn=0;
    //int lk_m = 0;
    int i_m=0;
    double* pc;
    //int max_b = (m + n - 1)/m;
    //printf("ROWS %d\n", rows);
    //printf("MAX_ROWS %d\n", max_rows);
    memset(for_normas, 0, max_rows*m*sizeof(double));
    pair buf;
    //printf("IND1\n");
    int rrows=0, i_glob=0;
    rrows = rows;
    rrows*=m;
    i_glob = lrg(n, m, p, k, rrows-1);
    if (i_glob >= n) rrows -= (m - n%m);
    if (rows>0) {
        for (int zz=0; zz<n; zz++) {
            pc = c + zz;
            double ss=0;
            double SUM=0;
            for (int i=0; i<rows; i++) {
                int ttt = lrg(n, m, p, k, i*m + m-1);
                i_m = (ttt < n ? m : n - 1 - ttt + m);
                for (int ii=0; ii<i_m; ii++) {
                    ss = pc[(i*m + ii)*n];
                    //if (lrg(n, m, p, k, i*m + ii)==zz) ss-=1;
                    SUM+=(ss>0 ? ss: -ss);
                }
            }
            //printf("IND22\n");
            int main_k=get_k(n, m, p, zz);
            if (main_k==k) for_normas[grl(n, m, p, k, zz)]+=SUM;
            else {
                buf.x = SUM;
                buf.i = zz;
                MPI_Send(&buf, 1, MPI_DOUBLE_INT, main_k, 0, com);
                //printf("SEND %d %d %d zz\n", k, main_k, zz);
            } 
        }
        //printf("IND333\n");
        
        for (int z=0; z<k; z++) {
            int ROWS = get_rows(n, m, p, z); 
            //rrows*=m;
            //i_glob = lrg(n, m, p, z, rrows-1); 
            //if (i_glob >= n) rrows -= (m - n%m);
            //printf("rows %d %d %d \n", z, rrows, k);
            //rrows = n - rrows;
            //printf("rows %d %d \n", z, rrows);
            if (ROWS > 0) {
                for (int r=0; r<rrows; r++) {
                    //printf("RECEIVED %d %d\n", k, z);
                    MPI_Status st;
                    MPI_Recv(&buf, 1, MPI_DOUBLE_INT, z, 0, com, &st);
                    
                    for_normas[grl(n, m, p, k, buf.i)]+=buf.x;
                }
            }
        }
        //printf("IND4444\n");
        
        for (int z=k+1; z<p; z++) {
            int ROWS = get_rows(n, m, p, z);
            //rrows*=m;
            //i_glob = lrg(n, m, p, z, rrows-1);
            //if (i_glob >= n) rrows -= (m - n%m);
            //rrows = n - rrows;
            //printf("rows %d %d\n", z, rrows);
            if (ROWS > 0) {
                for (int r=0; r<rrows; r++) {
                    //printf("RECEIVED %d %d\n", k, z);
                    MPI_Status st;
                    MPI_Recv(&buf, 1, MPI_DOUBLE_INT, z, 0, com, &st);
                    for_normas[grl(n, m, p, k, buf.i)]+=buf.x;
                }
            }
        }
    }
    
    //printf("IND55555 %d\n", k);
    double mx=0, t=0, potential=0;
    
    //printf("rows %d %d\n", k, rrows);
    for (int z=0; z<rrows; z++) {
        mx = (mx < (t=for_normas[z]) ? t : mx);
    }
    
    //printf("FORNORM %d\n", k);
    //print_array(for_normas, max_rows*m, 1, 0, n);
    //print_mass(for_normas, n, 1, m, p, k, buff, n, com);
    if (k!=0) {
        //MPI_Request req;
	    //MPI_Isend(&mx, 1, MPI_DOUBLE, 0, 0, com, &req);
        MPI_Send(&mx, 1, MPI_DOUBLE, 0, 0, com);
    }
    else {
        for (int z=1; z<p; z++) {
            //MPI_Request req3;
	        //MPI_Irecv(&potential, 1, MPI_DOUBLE, z, 0, com, &req3);
	        //MPI_Wait(&req3, MPI_STATUS_IGNORE);
            MPI_Status st;
            MPI_Recv(&potential, 1, MPI_DOUBLE, z, 0, com, &st);
            mx = (mx < potential ? potential : mx);
        }
    }
    
    MPI_Bcast(&mx, 1, MPI_DOUBLE, 0, com);
    return mx;
}

void changeCols(double* a, int n, int i, int j) {
	double t=0, *p;
	for (int k=0; k<n; k++) {
		p=a+k*n;
		t=p[i];
		p[i]=p[j];
		p[j]=t;
	}
}
void changeCols_pthread(double* a, int n, int m, int j, int jj, int n_thread, int p) {
	double t=0;
	int i=0, i2=0;
	for (i=n_thread*m; i<n; i+=p*m) {
	    int h=(i+m <n ? m : n - i);
	    for (i2=i; i2<i+h; i2++) {
	        t=a[i2*n+j];
		    a[i2*n+j]=a[i2*n+jj];
		    a[i2*n+jj]=t;
		}
	}
}
void mpi_changeCols(double* a, int n, int m, int j, int jj, int n_thread, int p) {
	double t=0;
	int i=0;
	int rows = get_rows(n, m, p, n_thread);
    rows*=m;
    int i_glob = lrg(n, m, p, n_thread, rows-1);
    
    if (i_glob >= n) rows -= (m - n%m);
    //printf("%d thread %d\n", n_thread, rows);
	for (i=0; i<rows; i++) {
	    for (int k=0; k<m; k++) {
            t=a[i*n+j*m + k];
	        a[i*n+j*m + k]=a[i*n+jj*m + k];
	        a[i*n+jj*m + k]=t;
	    }
	}
}
void changeCols_block(double* a, int N, int i, int j, int m) {
    int mi=m*i, mj=m*j;
    for (int k=0; k<m; k++) changeCols(a, N, mi+k, mj+k);
}
void changeCols_block_pthread(double* a, int N, int i, int j, int m, int n_thread, int p) {
    int mi=m*i, mj=m*j;
    for (int k=0; k<m; k++) changeCols_pthread(a, N, m, mi+k, mj+k, n_thread, p);
}

void set(double* inverse, double* help, int* swap, int n) { //res in help
	for (int i=0; i<n; i++) {
		double* p = help + swap[i]*n;
		double* q = inverse + i*n;
		for (int j=0; j<n; j++) {
			p[j]=q[j];
		}
	}
}

void set_big(double* inverse, double* help, int* swap, int k, int N, int m) {
	for (int i=0; i<k; i++) {
		for (int r=0; r<m; r++) {
			double* p = help + swap[i]*N*m+r*N;
			double* q = inverse + i*N*m+r*N;
			for (int j=0; j<N; j++) {
				p[j]=q[j];
			}
		}
	}
}

void set_big_pthread(double* inverse, double* help, int* swap, int k, int N, int m, int n_thread, int p) {
	for (int i=n_thread; i<k; i+=p) {
		for (int r=0; r<m; r++) {
			double* p = help + swap[i]*N*m+r*N;
			double* q = inverse + i*N*m+r*N;
			for (int j=0; j<N; j++) {
				p[j]=q[j];
			}
		}
	}
}
//SLEEP...
void mpi_set_big(double* inverse, double* help, int* swap, int* inv_swap, int N, int m, int n_thread, int pp, MPI_Comm com) {
    //int rows = get_rows(N, m, pp, n_thread);
    //rows*=m;
    //int i_glob = lrg(N, m, pp, n_thread, rows-1);
    //if (i_glob >= N) rows -= (m - N%m);
    int n = N/m;
	for (int i=0; i<n; i++) {
	    //double* p = help + inv_swap[i]*N;
	    //double* q = inverse + i*N*m;
	    int ending = swap[i]%pp;
	    int initial = i%pp;
	    //printf("WORK %d %d\n", i, n_thread);
	    int swii = swap[i]/pp;
	    int ii = i/pp;
	    //printf("initial %d ending %d \n", initial, ending);
	    if (initial==n_thread) {
	        //printf("%d %d    INIT\n", n_thread, swap[i]);
	        if (ending==n_thread) {
	            //printf("%d INNER SEND %d END\n", i, swap[i]);
	            //print_array(inverse + ii*N*m, N, m, 0, N*m);
	            for (int r=0; r<m; r++) {
			        double* p = help + swii*N*m+r*N;
			        double* q = inverse + ii*N*m+r*N;
			        for (int j=0; j<N; j++) {
				        p[j]=q[j];
			        }
		        }
	        } else {
	            //memcpy(buf, inverse + ii*N*m, N*m);
	            //buf[N*m] = (double)swap[i];
	            //printf("%d SEND %d END\n", i, swap[i]);
	            //print_array(inverse + ii*N*m, N, m, 0, N*m);
	            //printf("\n");
	            MPI_Request req;
	            MPI_Isend(&swap[i], 1, MPI_INT, swap[i]%pp, 0, com, &req);
	            MPI_Request req2;
	            MPI_Isend(inverse + ii*N*m, N*m, MPI_DOUBLE, swap[i]%pp, 0, com, &req2);
	        }
	    }
	    
	    ending = i%pp; //initial;
	    initial = inv_swap[i]%pp; 
	    //ii = inv_swap[i]/pp;
	    if (ending==n_thread && initial!=n_thread) {
	        
	        //MPI_Status st;
	        MPI_Request req3;
	        MPI_Irecv(&ii, 1, MPI_INT, inv_swap[i]%pp, 0, com, &req3);
	        MPI_Wait(&req3, MPI_STATUS_IGNORE);
	        //MPI_Status st_;
	        MPI_Request req4;
	        //ii/=pp;
            MPI_Irecv(help + (ii/pp)*N*m, N*m, MPI_DOUBLE, inv_swap[i]%pp, 0, com, &req4);
            MPI_Wait(&req4, MPI_STATUS_IGNORE);
            //printf("%d RECEIVED FROM %d END %d ii\n", i, inv_swap[i], ii);
            //print_array(help + (ii/pp)*N*m, N, m, 0, N*m);
            /*
            ii = (int) buf[N*m];
            ii/=pp;
            printf("%d RECEIVED FROM %d END %d ii\n", i, inv_swap[i], ii);
            print_array(buf, N, m, 0, N*m);
            printf("\n");
            for (int r=0; r<m; r++) {
                double* p = help + ii*N*m+r*N;
                for (int j=0; j<N; j++) {
	                p[j]=buf[r*N + j];
                }
            }
            */
	    }
	} 
}

void mpi_set_big_ost(double* inverse, double* help, int* swap, int* inv_swap, int N, int m, int n_thread, int pp, MPI_Comm com) {
    //int rows = get_rows(N, m, pp, n_thread);
    //rows*=m;
    //int i_glob = lrg(N, m, pp, n_thread, rows-1);
    //if (i_glob >= N) rows -= (m - N%m);
    int n = N/m;
    if (n_thread == n%pp) {
        int key = n/pp;
        for (int r=0; r<m; r++) {
	        double* p = help + key*N*m+r*N;
	        double* q = inverse + key*N*m+r*N;
	        for (int j=0; j<N; j++) {
		        p[j]=q[j];
	        }
        }
    }
	for (int i=0; i<n; i++) {
	    //double* p = help + inv_swap[i]*N;
	    //double* q = inverse + i*N*m;
	    int ending = swap[i]%pp;
	    int initial = i%pp;
	    //printf("WORK %d %d\n", i, n_thread);
	    int swii = swap[i]/pp;
	    int ii = i/pp;
	    //printf("initial %d ending %d \n", initial, ending);
	    if (initial==n_thread) {
	        //printf("%d %d    INIT\n", n_thread, swap[i]);
	        if (ending==n_thread) {
	            //printf("%d INNER SEND %d END\n", i, swap[i]);
	            //print_array(inverse + ii*N*m, N, m, 0, N*m);
	            for (int r=0; r<m; r++) {
			        double* p = help + swii*N*m+r*N;
			        double* q = inverse + ii*N*m+r*N;
			        for (int j=0; j<N; j++) {
				        p[j]=q[j];
			        }
		        }
	        } else {
	            //memcpy(buf, inverse + ii*N*m, N*m);
	            //buf[N*m] = (double)swap[i];
	            //printf("%d SEND %d END\n", i, swap[i]);
	            //print_array(inverse + ii*N*m, N, m, 0, N*m);
	            //printf("\n");
	            MPI_Request req;
	            MPI_Isend(&swap[i], 1, MPI_INT, swap[i]%pp, 0, com, &req);
	            MPI_Request req2;
	            MPI_Isend(inverse + ii*N*m, N*m, MPI_DOUBLE, swap[i]%pp, 0, com, &req2);
	        }
	    }
	    
	    ending = i%pp; //initial;
	    initial = inv_swap[i]%pp; 
	    //ii = inv_swap[i]/pp;
	    if (ending==n_thread && initial!=n_thread) {
	        
	        //MPI_Status st;
	        MPI_Request req3;
	        MPI_Irecv(&ii, 1, MPI_INT, inv_swap[i]%pp, 0, com, &req3);
	        MPI_Wait(&req3, MPI_STATUS_IGNORE);
	        //MPI_Status st_;
	        MPI_Request req4;
	        //ii/=pp;
            MPI_Irecv(help + (ii/pp)*N*m, N*m, MPI_DOUBLE, inv_swap[i]%pp, 0, com, &req4);
            MPI_Wait(&req4, MPI_STATUS_IGNORE);
            //printf("%d RECEIVED FROM %d END %d ii\n", i, inv_swap[i], ii);
            //print_array(help + (ii/pp)*N*m, N, m, 0, N*m);
            /*
            ii = (int) buf[N*m];
            ii/=pp;
            printf("%d RECEIVED FROM %d END %d ii\n", i, inv_swap[i], ii);
            print_array(buf, N, m, 0, N*m);
            printf("\n");
            for (int r=0; r<m; r++) {
                double* p = help + ii*N*m+r*N;
                for (int j=0; j<N; j++) {
	                p[j]=buf[r*N + j];
                }
            }
            */
	    }
	} 
}



void set_big_ost_pthread(double* inverse, double* help, int* swap, int k, int N, int m, int n_thread, int p) {
	for (int i=n_thread; i<k; i+=p) {
		for (int r=0; r<m; r++) {
			double* p = help + swap[i]*N*m+r*N;
			double* q = inverse + i*N*m+r*N;
			for (int j=0; j<N; j++) {
				p[j]=q[j];
			}
		}
	}
	for (int r=n_thread; r<N%m; r+=p) {
		double* p = help + k*N*m+r*N;
		double* q = inverse + k*N*m+r*N;
		for (int j=0; j<N; j++) {
			p[j]=q[j];
		}
	}
}


void set_big_ost(double* inverse, double* help, int* swap, int k, int N, int m) {
	for (int i=0; i<k; i++) {
		for (int r=0; r<m; r++) {
			double* p = help + swap[i]*N*m+r*N;
			double* q = inverse + i*N*m+r*N;
			for (int j=0; j<N; j++) {
				p[j]=q[j];
			}
		}
	}
	for (int r=0; r<N%m; r++) {
		double* p = help + k*N*m+r*N;
		double* q = inverse + k*N*m+r*N;
		for (int j=0; j<N; j++) {
			p[j]=q[j];
		}
	}
}

//answer in a
int solve_Gauss_block (double* a, double* inverse, int* swap, int n){ 
    for (int i=0; i<n; i++) swap[i]=i;
    double *p, *q, *s, *h;
    double mx=0, t=0, r=0, mxsgn=0, norm=norma(a, n);
    int mxcol=0;
    //inverse is unit
    
    //!!!!!!!!!!!!!!!!!
    create_matrix(inverse, n);
    for (int i=0; i<n; i++) {
    	mx=0;
        mxcol=0;
        p=a+i*n;
        for (int j=i; j<n; j++) {
                t=p[j];
                if ((r=fabs(t))>mx) {
                    mxsgn=t;
                    mx=r;
                    mxcol=j;
                }
        }
        if (mx<=eps*norm) return -1; //degenerate matrix
        //change
        if (mxcol!=i) {
        	changeCols(a, n, mxcol, i);
        }
        int d=swap[i];
		swap[i]=swap[mxcol];
		swap[mxcol]=d;

        //swapping

        //Gauss direct step
        p[i]=1;
        q=inverse+i*n;
        //rmxsgn=1/mxsgn;
        for (int j=0; j<i+1; j++) { //changed
            q[j]/=mxsgn;
        }
        for (int j=i+1; j<n; j++) {
            p[j]/=mxsgn;
        }
        s=a+i*n;
        h=inverse+i*n;
        
        for (int k=i+1; k<n; k++) {
        	p=a+k*n;
        	q=inverse+k*n;
        	double main=p[i];
        	p[i]=0;
        	for (int r=0; r<i+1; r++) //was n
        		q[r]-=main*h[r];//changed
        	for (int r=i+1; r<n; r++) 
        		p[r]-=main*s[r];
        }
    }

    
    for (int i=n-1; i>=0; i--) {
    	h=inverse+i*n;
    	for (int k=i-1; k>-1; k--) {
    		q=inverse+k*n;
    		double f=a[k*n+i];
    		for (int j=0; j<n; j++) {
    			q[j]-=h[j]*f;
    		}
    	}
    }
    set(inverse, a, swap, n); //res in a
    return 0;
}

void create_trivial(double* a, int i, int j, int n, int m) {
	int k=n/m, ost=n-k*m;
	double *t, *p;
	if (i<k && j<k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				if (l!=r) p[r]=0;
        			else p[r]=1;
			}
		}
	} else if (i<k && j==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				if (l!=r) p[r]=0;
        			else p[r]=1;
			}
		}
	} else if (j<k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				if (l!=r) p[r]=0;
        			else p[r]=1;
			}
		}
	} else if (j==k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				if (l!=r) p[r]=0;
        			else p[r]=1;
			}
		}
	}

}

void multiplication(double* a, double* b, double* result, int n, int m, int t){
	//double* p, *q;
	double s=0, s00=0, s01=0, s02=0, s10=0, s20=0, s11=0, s12=0, s21=0, s22=0;
	int i, j, r;
	int n3=n%3;
	int t3=t%3;
	/*
	for (i=0; i<n; i++) {
		for (j=0; j<t; j++) {
			result[i*n+j]=0;
		}
	}*/
	memset(result, 0, t*n*sizeof(double));
	//printf("result \n");
    //print_array(result, t, n, 0, t*n);
	for (i=0; i<n3; i++) { //n3
	    //s=0;
		for (j=0; j<t3; j++) {
			s=0;
			for (r=0; r<m; r++) {
				s+=a[i*n+r]*b[r*t+j];
				//printf("%d a %d b %d\n", i*t+j, i*n+r, r*t+j);
			}
			result[i*t+j]+=s;
			
		}
		for (;j<t; j+=3) {
			s00=0;
			s01=0;
			s02=0;
			for (r=0; r<m; r++) {
				s00+=a[i*n+r]*b[r*t+j];
				s01+=a[i*n+r]*b[r*t+j+1];
				s02+=a[i*n+r]*b[r*t+j+2];

			}
			result[i*t+j]+=s00;
			result[i*t+j+1]+=s01;
			result[i*t+j+2]+=s02;
			
		}
	}
	for (; i<n; i+=3) { //t
		for (j=0; j<t3; j++) { //n
			s00=0; s10=0; s20=0;
			for (r=0; r<m; r++) {
				s00+=a[i*n+r]*b[r*t+j];
				s10+=a[(i+1)*n+r]*b[r*t+j];
				s20+=a[(i+2)*n+r]*b[r*t+j];
			}
			result[i*t+j]+=s00;
			result[(i+1)*t+j]+=s10;
			result[(i+2)*t+j]+=s20;

		}
		for (;j<t; j+=3) { //n
			s00=0; s01=0; s02=0;
			s10=0; s11=0; s12=0;
			s20=0; s21=0; s22=0;
			for (r=0; r<m; r++) {
				s00+=a[i*n+r]*b[r*t+j];
				s01+=a[i*n+r]*b[r*t+j+1];
				s02+=a[i*n+r]*b[r*t+j+2];
				s10+=a[(i+1)*n+r]*b[r*t+j];
				s11+=a[(i+1)*n+r]*b[r*t+j+1];
				s12+=a[(i+1)*n+r]*b[r*t+j+2];
				s20+=a[(i+2)*n+r]*b[r*t+j];
				s21+=a[(i+2)*n+r]*b[r*t+j+1];
				s22+=a[(i+2)*n+r]*b[r*t+j+2];
			}
			result[i*t+j]+=s00;
			result[i*t+j+1]+=s01;
			result[i*t+j+2]+=s02;
			result[(i+1)*t+j]+=s10;
			result[(i+1)*t+j+1]+=s11;
			result[(i+1)*t+j+2]+=s12;
			result[(i+2)*t+j]+=s20;
			result[(i+2)*t+j+1]+=s21;
			result[(i+2)*t+j+2]+=s22;

		}
	}
	/*
	for (i=0; i<t; i++) {
		p=b+i;
		for (j=0; j<n; j++) {
			s=0;
			q=a+j*m;
			for (r=0; r<m; r++) {
				s+=(q[r]*p[r*n]);
			}
			result[j*t+i]=s;
		}
	}
	*/
}


void matrix_mult_vector(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com) {
    int rows = get_rows(n, m, p, k);
    int max_rows = get_max_rows(n, m, p);
    //int max_b = (m+n-1)/m;
    int src = (k + p + 1) % p;
    int dst = (k + p - 1) % p;
    int nnn=0;
    int lk_m = 0;
    int i_m=0;
    //int max_b = (m + n - 1)/m;
    //printf("ROWS %d\n", rows);
    //printf("MAX_ROWS %d\n", max_rows);
    memset(c, 0, rows*sizeof(double));
    for (int l=0; l<p; l++) {
        int lk = (k + l)%p;
        int lk_rows = get_rows(n, m, p, lk);
        //printf("LK_ROWS %d\n", lk_rows);
        for (int lk_i=0; lk_i<lk_rows; lk_i++) {
            for (int i=0; i<rows; i++) {
                int ttt = lrg(n, m, p, lk, lk_i*m + m-1);
                lk_m = (ttt < n ? m : n - 1 - ttt + m);
                ttt = lrg(n, m, p, k, i*m + m-1);
                i_m = (ttt < n ? m : n - 1 - ttt + m);
                //printf("I_M %d %d %d %d %d\n", i, lk_m, lk, lk*m + lk_i*m + m , ttt);
                for (int ii=0; ii<i_m; ii++) {
                    double s=0;
                    for (int jj=0; jj<lk_m; jj++) { //lk_m 
                        nnn = lrg(n, m, p, lk, lk_i*m + jj);
                        //printf("mult %d %d %e %e\n", lk_i*m + jj, nnn, a[i*m*n + ii*n + nnn], b[lk_i*m + jj]);
                        s+=a[i*m*n + ii*n + nnn]*b[lk_i*m + jj];
                    }
                    //printf("finish %d %e\n", lrg(n, m, p, k, i*m + ii), c[i*m + ii]);
                    c[i*m + ii]+=s;
                }
            }
        }
        
        MPI_Status st;
        MPI_Sendrecv_replace(b, max_rows*m, MPI_DOUBLE, dst, 0, src, 0, com, &st);
    }
}


void matrix_mult_matrix(double* a, double* b, double* c, int n, int m, int k, int p, MPI_Comm com) {
    int rows = get_rows(n, m, p, k);
    int max_rows = get_max_rows(n, m, p);
    //int max_b = (m+n-1)/m;
    int src = (k + p + 1) % p;
    int dst = (k + p - 1) % p;
    int nnn=0;
    int lk_m = 0;
    int i_m=0;
    //int max_b = (m + n - 1)/m;
    //printf("ROWS %d\n", rows);
    //printf("MAX_ROWS %d\n", max_rows);
    memset(c, 0, max_rows*n*sizeof(double));
    for (int l=0; l<p; l++) {
        int lk = (k + l)%p;
        int lk_rows = get_rows(n, m, p, lk);
        //printf("LK_ROWS %d\n", lk_rows);
        for (int lk_i=0; lk_i<lk_rows; lk_i++) {
            for (int i=0; i<rows; i++) {
                int ttt = lrg(n, m, p, lk, lk_i*m + m-1);
                lk_m = (ttt < n ? m : n - 1 - ttt + m);
                ttt = lrg(n, m, p, k, i*m + m-1);
                i_m = (ttt < n ? m : n - 1 - ttt + m);
                //printf("I_M %d %d %d %d %d\n", i, lk_m, lk, lk*m + lk_i*m + m , ttt);
                for (int zz=0; zz<n; zz++) {
                    for (int ii=0; ii<i_m; ii++) {
                        double s=0;
                        for (int jj=0; jj<lk_m; jj++) { //lk_m 
                            nnn = lrg(n, m, p, lk, lk_i*m + jj);
                            //printf("mult %d %d %e %e\n", lk_i*m + jj, nnn, a[i*m*n + ii*n + nnn], b[lk_i*m + jj]);
                            
                                //printf("mult %d %d %e %e\n", lk_i*m + jj, nnn, a[i*m*n + ii*n + nnn], b[lk_i*m*n + zz + jj]);
                                s+=a[i*m*n + ii*n + nnn]*b[(lk_i*m + jj)*n + zz];
                        }
                        //printf("finish %d %e\n", lrg(n, m, p, k, i*m + ii), c[i*m + ii]);
                        c[(i*m + ii)*n + zz]+=s;
                    }
                }
            }
        }
        
        MPI_Status st;
        MPI_Sendrecv_replace(b, max_rows*m*n, MPI_DOUBLE, dst, 0, src, 0, com, &st);
    }
}


void minus(double* a, double* block, int i, int j, int n, int m) {
	int k=n/m, ost=n-k*m;
	double *t, *p;
	if (i<k && j<k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				p[r]-=block[l*m+r];
			}
		}
	} else if (i<k && j==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				p[r]-=block[l*m+r];
			}
		}
	} else if (j<k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<m; r++) {
				p[r]-=block[l*m+r];
			}
		}
	} else if (j==k && i==k) {
		t=a+i*m*n+j*m;
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<ost; r++) {
				p[r]-=block[l*m+r];
			}
		}
	}
}

//CHANGE!!!!!!!
void row_minus(double* a, double* buf, int kk, int k, int lim_1, int n, int m, int flag, int ost, int g) {
    //int ost=n%m;
	double *t = a+ kk*m*n + lim_1*m, *p;
    int size = m;
    int add = size - m + ost;
    k--;
    //int g = n/m;
    size = (size <= n ? size : add);
	if (ost==0 || (kk<k && lim_1<g) || (flag == 0 && lim_1<g)) { //lim2lim2
	    //if (ost!=0 && lim_2 == g) size = add;
	    //printf("MINUS_ROW1\n");
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<size; r++) {
				p[r]-=buf[l*size+r];
				//printf("%d ket1\n", l*size+r);
			}
		}
	} else if (lim_1==g && (kk<k || flag==0))  { //lim2
	    //printf("MINUS_ROW2\n");
		for (int l=0; l<m; l++) {
			p=t+l*n;
			for (int r=0; r<add; r++) {
				p[r]-=buf[l*size+r];
				//printf("%d ket2\n", l*size+r);
			}
		}
		/*
		for (int l=size - m + ost; l<size; l++) {
			for (int r=0; r<m; r++) {
				buf[l*size+r]=0;
			}
		}
		*/
	} else if (kk==k && lim_1<g) { //lim2
	    //printf("MINUS_ROW3\n");
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<size; r++) {
				p[r]-=buf[l*size+r];
				//printf("%d ket3\n", l*size+r);
			}
		}
	}  else {
	    //printf("MINUS_ROW4\n");
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			for (int r=0; r<add; r++) {
				p[r]-=buf[l*size+r];
				//printf("%d ket4\n", l*size+r);
			}
		}
	}
}

void set_zero(double* a, int k, int i, int j, int n, int m, int flag) {
	int ost=n%m;
	double *t, *p;
	int g = n/m;
	k--;
	if ((i<k && j<g) || ost==0 || (flag == 0 && j<g)) {
		t=a+i*m*n+j*m;
		//printf("FFF0 i %d k %d j %d ost %d flad %d\n", i, k, j, ost, flag);
		for (int l=0; l<m; l++) {
			p=t+l*n;
			/*
			for (int r=0; r<m; r++) {
				p[r]=0;
			}
			*/
			memset(p, 0, m*sizeof(double));
		}
		
	} else if (j==g && (i<k || flag==0)) { //(lim_2==g && kk<k)
		t=a+i*m*n+j*m;
		//printf("FFF1\n");
		for (int l=0; l<m; l++) {
			p=t+l*n;
			/*
			for (int r=0; r<ost; r++) {
				p[r]=0;
			}
			*/
			memset(p, 0, ost*sizeof(double));
		}
	} else if (j<g && i==k) {
		t=a+i*m*n+j*m;
		//printf("FFF2\n");
		for (int l=0; l<ost; l++) {
			p=t+l*n;
			/*
			for (int r=0; r<m; r++) {
				p[r]=0;
			}
			*/
			memset(p, 0, m*sizeof(double));
		}
	} else {
		t=a+i*m*n+j*m;
		//printf("FFF3 i %d j %d k %d \n", i, j, k);
		for (int l=0; l<ost; l++) {
			
			p=t+l*n;
			/*
			for (int r=0; r<ost; r++) {
				//printf("%d\n", i*m*n+j*m+l*n+r);
				p[r]=0;
			}
			*/
			memset(p, 0, ost*sizeof(double));
		}

	}
}

//answer in a


int solve_Gauss(double* a, double* inverse, int* swap, int N, double* block, double* block_help, double* block_inverse, int* block_swap, int block_n, int n_thread, int p, double* copy_block, int read, MPI_Comm com, int* inv_swap, double norm, double* buf, double* buf2) {
    int n=N/block_n, first=0, ost=N%block_n;
    double mn=0, t=0, r=0, EPS;
    int mncol=0;
    //inverse is unit
    //if (n_thread==0) *normm=norma(a, N);
    
    
    
    if (read==4) {
        EPS=eps*0.001;
    } else EPS=eps;
    int j_rows = get_rows(N, block_n, p, n_thread);
    int max_r = (j_rows - 1)*p + n_thread;
    int flag = 0;
    
    //int max_rows = get_max_rows(N, m, p);
    
    //memset(buf, 0, N*block_n*sizeof(double));
    //memset(buf2, 0, N*block_n*sizeof(double));
    //memset(buf_ans, 0, N*block_n*sizeof(double));
    
    
    if (ost==0) {
	    for (int i=0; i<n; i++) { //main string
	    	mn=0;
		    mncol=-1;
		    first=0;
		    //printf("BBBBBBBBB\n");
		    int interest = i/p;
		    //printf("INTEREST %d %d\n", i, interest);
		    //int global_jj=0; //jj=0;
		    //if (i%p <= n_thread) global_jj = i - i%p + n_thread;
		    //else global_jj = i - i%p + p + n_thread;
		    //jj = global_jj / p;
		    //int j_rows = get_rows(N, block_n, p, n_thread);
		    int initial = (i%p < n_thread ? i/p : i/p + 1);
		    //printf("HERE BEFORE %e mn %d mncol\n", mn, mncol);
		    if (n_thread==i%p) {
		        for (int j=i; j<n; j++) {
		                //printf("%d i %d j %d n_thread\n", i, j, n_thread);
		                //printf("%e %d elem \n", a[i*N+j], n_thread);
			                if (n_thread!=j%p) {
			                    get_block_old(a, block, interest, j, N, block_n);
			                    MPI_Send(block, block_n*block_n, MPI_DOUBLE, j%p, 0, com);
			                } else {
			                    get_block_old(a, block, interest, j, N, block_n);
			                    int ret = solve_Gauss_block(block, block_inverse, block_swap, block_n); //inverse in block
		                        if (ret!=-1) {
				                    t=norma(block, block_n);
				                    //printf("%e\n", t);
				                    if ((r=fabs(t))<mn || first==0) {
				                        first=1;
				                        mn=r;
				                        //printf("%e mn %d nthread %d jjj\n", mn, n_thread, j);
				                        mncol=j;
				                    }
		                        }
			                }
			            //print_matrix_old(block, block_n, block_n, block_n);
		                
		        } 
		    } else {
                for (int jjj = initial; jjj < j_rows; jjj++) { //INITIAL
                    MPI_Status st;
                    MPI_Recv(block, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
                    int ret = solve_Gauss_block(block, block_inverse, block_swap, block_n); //inverse in block
                    if (ret!=-1) {
	                    t=norma(block, block_n);
	                    //printf("%e\n", t);
	                    if ((r=fabs(t))<mn || first==0) {
	                        first=1;
	                        mn=r;
	                        //printf("%e mn %d nthread %d jjj\n", mn, n_thread, jjj);
	                        mncol=jjj*p + n_thread;
	                    }
                    }
                }
            }
		    //printf("HERE %e mn %d mncol\n", mn, mncol);
		    //WAS IN GENERAL
		    /*
		    if (first==0) {
		        free(block_swap);
		        free(block);
		        free(block_inverse);
		        free(block_help);
		        return -1; //degenerate matrix BIGGEST
		    }
		    
		    */
		    pair minim;
		    minim.x = mn;
		    minim.i = mncol;
		    /*
		    if (first!=0) {
		        *inv_normas=mn;
		        *int_normas=mncol;
		    }
		    mncol=-1;
		    mn=-1;
		    */
		   
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_min(p, inv_normas, int_normas, &mn, &mncol);
		    //printf("RECV %e %d %d\n", EPS*norm*mn, mncol, i);
		    if (n_thread!=i%p) {
		        MPI_Send(&minim, 1, MPI_DOUBLE_INT, i%p, 0, com);
		    } else {
		        pair another_minim;  
		        for (int jjj=0; jjj<i%p; jjj++) {
		            MPI_Status st;
			        MPI_Recv(&another_minim, 1, MPI_DOUBLE_INT, jjj, 0, com, &st);
			        if ((another_minim.x>-1 && another_minim.x<mn && another_minim.i!=-1) || mncol==-1) {
			            //first=1;
			            mn = another_minim.x;
			            mncol = another_minim.i;
			        }
			        //printf("RECV %e %d %d\n", EPS*norm*mn, mncol, i);
			    }
			    for (int jjj=i%p + 1; jjj<p; jjj++) {
		            MPI_Status st;
			        MPI_Recv(&another_minim, 1, MPI_DOUBLE_INT, jjj, 0, com, &st);
			        if ((another_minim.x>-1 && another_minim.x<mn && another_minim.i!=-1) || mncol==-1)  {
			            //first=1;
			            mn = another_minim.x;
			            mncol = another_minim.i;
			        }
			        
			    }
			    minim.x = mn;
		        minim.i = mncol;
			}
			MPI_Bcast(&minim, 1, MPI_DOUBLE_INT, i%p, com);
		    //printf("%d nthread %e min %d %e\n", n_thread, minim.x, minim.i, norm);
		    int error_flag=0, error_fl=0;
		    if (minim.i==-1 || 1 < EPS*minim.x*norm) {
		        //printf("NORMNORM %e\n", EPS*minim.x*norm);
		        error_flag=1;
		        //or down??????????????????????????
                //return DEGENERATE;		    
		    }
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
                return -2;
            }
		    //check if DEGENERATE
		    //change
		    /*
		    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH1\n");
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH2\n");
	        */
		    //SLEEP!
		    if (minim.i!=i && minim.i!=-1) {
		        //void mpi_changeCols(double* a, int n, int m, int j, int jj, int n_thread, int p)
		        //printf("CHANGECOLS %d %d\n", minim.i, i);
		        mpi_changeCols(a, N, block_n, minim.i, i, n_thread, p);  
		        if (n_thread==0) {
		            int d=swap[i];
	                swap[i]=swap[minim.i];
	                swap[minim.i]=d;
	            }  
		    }
		    
		    /*
		    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH3\n");
	       
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	         if (n_thread==0) printf("EPOCH4\n");
	         */
	        //inv_normas[n_thread]=-1; //WHY WE NEED THIS?
	        //int_normas[n_thread]=-1;
		   
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_sum(p, 0, 0);
		    
		    
		    //swapping
		    
		    
		    //Gauss direct step
		    if (n_thread==i%p) {
		        //Можно сделать общим для ускорения или запомнить заранее, ищем эту штуку p раз
		        //Нужно, иначе конфликт по чтению
		        get_block_old(a, copy_block, interest, i, N, block_n); 
		        solve_Gauss_block(copy_block, block_inverse, block_swap, block_n); //in block exists inverse
		        create_trivial(a, interest, i, N, block_n);
            }
            //reduce_sum(p, 0, 0);
            /*
            if (n_thread==0) printf("EZZZZZZZZZZz\n");
            print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
            */
	        //if (n_thread==0) printf("EPOCH3\n");
            MPI_Bcast(copy_block, block_n*block_n, MPI_DOUBLE, i%p, com);
            
            
            //if ((i+1)%p <= n_thread) global_jj = (i+1) - (i+1)%p + n_thread;
		    //else global_jj = (i+1) - (i+1)%p + p + n_thread;
		    
            initial = ((i+1)%p <= n_thread ? (i+1)/p : (i+1)/p + 1);
            
		    if (i!=n) { //потому что при n один блок останется, he is already trivial
		        if (n_thread==i%p) { //fly
		            for (int j=0; j<i+1; j++) {
		                if (n_thread!=j%p) {
		                    get_block_old(inverse, block_inverse, interest, j, N, block_n);
		                    MPI_Send(block_inverse, block_n*block_n, MPI_DOUBLE, j%p, 0, com);
		                    MPI_Status st;
		                    MPI_Recv(block_help, block_n*block_n, MPI_DOUBLE, j%p, 0, com, &st);
		                } else {
		                    get_block_old(inverse, block_inverse, interest, j, N, block_n);
		                    multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
		                }
		                set_block_old(inverse, block_help, interest, j, N, block_n);
		            }
		            
		        } else {
		            int ending = (n_thread < i%p ? i/p + 1 : i/p);
                    for (int jjj = 0; jjj < ending; jjj++) {
                        MPI_Status st;
                        MPI_Recv(block_inverse, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
                        multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
                        MPI_Send(block_help, block_n*block_n, MPI_DOUBLE, i%p, 0, com);
                    }
		            
		        }
		        

		        if (n_thread==i%p) {
		            for (int j=i+1; j<n; j++) {
		                if (n_thread!=j%p) {
		                    get_block_old(a, block_inverse, interest, j, N, block_n);
		                    MPI_Send(block_inverse, block_n*block_n, MPI_DOUBLE, j%p, 0, com);
		                    MPI_Status st;
		                    MPI_Recv(block_help, block_n*block_n, MPI_DOUBLE, j%p, 0, com, &st);
		                } else {
		                    get_block_old(a, block_inverse, interest, j, N, block_n);
		                    multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
		                }
		                set_block_old(a, block_help, interest, j, N, block_n);
		            }
		        } else {
		            //j_rows = get_rows(N, block_n, p, n_thread);
                    
                    for (int jjj = initial; jjj < j_rows; jjj++) { //INITIAL
                        MPI_Status st;
                        MPI_Recv(block_inverse, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
                        multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
                        MPI_Send(block_help, block_n*block_n, MPI_DOUBLE, i%p, 0, com);
                    }
		        }
		        
		        /*
		        for (int j=jj; j<n; j+=p) {
		            //p[j]*=rmxsgn;
		            get_block(a, block_inverse, i, j, N, block_n);
		            multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n); //0
		            set_block(a, block_help, i, j, N, block_n);
		        }
		        */
		    }
		   
		    
		    
            //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_sum(p, 0, 0);
		    //OK
		    //printf("\n");
		    /*
		    
		    for (int k=jj; k<n; k+=p) {
			    get_block(a, block_help, k, i, N, block_n);//main
			    set_zero(a, k, i, N, block_n);
			    for (int r=0; r<i+1; r++)  {
				    get_block(inverse, block, i, r, N, block_n);
				    multiplication(block_help, block, block_inverse, block_n, block_n, block_n);
		            minus(inverse, block_inverse, k, r, N, block_n);
		            }
			    for (int r=i+1; r<n; r++) {
				    get_block(a, block, i, r, N, block_n);
				    multiplication(block_help, block, block_inverse, block_n, block_n, block_n);
		            minus(a, block_inverse, k, r, N, block_n);
		            	
			    }
		    }
		    
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    reduce_sum(p, 0, 0);
		    */
		    //if (n_thread==0) printf("A\n");
		    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    //if (n_thread==0) printf("INVERSE\n");
		    //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    /*
		    for (int r = 0; r <= i; r++) {
	            if (n_thread==i%p) {
	                get_block(inverse, block, j_rows, interest, r, N, block_n, flag);
	                print_matrix_old(block, block_n, block_n, block_n);
	            }
	            MPI_Bcast(block, block_n*block_n, MPI_DOUBLE, i%p, com); 
		        printf("STEP 1, %d\n", n_thread);
		        for (int k=initial; k < j_rows; k++) { //INITIAL
                    get_block_old(a, block_help, k, i, N, block_n);
                    set_zero(a, j_rows, k, i, N, block_n, flag);
		            
	                //printf("STEP 2, %d\n", n_thread);
	                //
	                
	                multiplication(block_help, block, block_inverse, block_n, block_n, block_n); //in ost change
                    //row_minus(inverse, buf_ans, k, j_rows, 0, i, N, block_n, flag, ost, n);
                    //row_minus(double* a, double* buf, int kk, int k, int lim_1, int lim_2, int n, int m, int flag, int ost, int g)
                    row_minus(inverse, block_inverse, k, j_rows, r, r, N, block_n, flag, ost, n);
		        }
		    }
		    if (n_thread==0) printf("A 1\n");
	        print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("INVERSE 1\n");
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    for (int r = i + 1; r < n; r++) {
		        
                if (n_thread==i%p) {
                    get_block(a, block, j_rows, interest, r, N, block_n, flag);
                }
                MPI_Bcast(block, block_n*block_n, MPI_DOUBLE, i%p, com);
                printf("n_thread %d initial %d j_rows %d\n", n_thread, initial, j_rows); 
                for (int k=initial; k < j_rows; k++) { //INITIAL
                    printf("ROW_MINYS\n");
                    get_block_old(a, block_help, k, i, N, block_n);
                    set_zero(a, j_rows, k, i, N, block_n, flag);
		            
                    multiplication(block_help, block, block_inverse, block_n, block_n, block_n); //in ost change
                    //row_minus(inverse, buf_ans, k, j_rows, 0, i, N, block_n, flag, ost, n);
                    //row_minus(double* a, double* buf, int kk, int k, int lim_1, int lim_2, int n, int m, int flag, int ost, int g)
                    row_minus(a, block_inverse, k, j_rows, r, r, N, block_n, flag, ost, n);
                }
            }
            */
            //printf("n_thread %d BEFORE %d initial %d j_rows\n", n_thread, initial, j_rows);
            
            /*
            if (n_thread==i%p) {
                for (int r = 0; r < n; r++) {
                    printf("ETAP n_thread %d \n", n_thread);
                    if (r <= i) get_block(inverse, block, j_rows, interest, r, N, block_n, flag);
                    else get_block(a, block, j_rows, interest, r, N, block_n, flag);
                    for (int j=0; j<n_thread; j++) MPI_Send(block, block_n*block_n, MPI_DOUBLE, j, 0, com);
                    for (int j=n_thread + 1; j<p; j++) MPI_Send(block, block_n*block_n, MPI_DOUBLE, j, 0, com);
                }
            }
            */

            if (n_thread==i%p) {
                //if (r <= i) get_block(inverse, block, j_rows, interest, r, N, block_n, flag);
                //else get_block(a, block, j_rows, interest, r, N, block_n, flag);
                get_row(inverse, buf, interest, j_rows, 0, i, N, block_n, flag, ost, n);
                get_row(a, buf2, interest, j_rows, i+1, n-1, N, block_n, flag, ost, n);
            }
            MPI_Bcast(buf, block_n*block_n*(i+1), MPI_DOUBLE, i%p, com); 
            MPI_Bcast(buf2, block_n*block_n*(n-i-1), MPI_DOUBLE, i%p, com);
            /*
            if (n_thread != i%p) {
                MPI_Status st;
                MPI_Recv(block, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
            }
            */
            for (int k=initial; k<j_rows; k++) {
                get_block_old(a, block_help, k, i, N, block_n);
                set_zero(a, j_rows, k, i, N, block_n, flag);
                    
                for (int r = 0; r <= i; r++) {
                    //printf("ETAP n_thread %d \n", n_thread);
                    get_block_old(buf, block, 0, r, block_n*(i+1), block_n);
                    //printf("n_thread %d \n", n_thread);
                    
                    multiplication(block_help, block, block_inverse, block_n, block_n, block_n); //in ost change
                    //printf("MULTIPLICATION\n");
                    //print_matrix_old(block_help, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 1\n");
                    //print_matrix_old(block, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 2\n");
                    //print_matrix_old(block_inverse, block_n, block_n, block_n);
                    row_minus(inverse, block_inverse, k, j_rows, r, N, block_n, flag, ost, n);
                }
                for (int r = i+1; r < n; r++) {
                    //printf("ETAP n_thread %d \n", n_thread);
                    get_block_old(buf2, block, 0, r - i - 1, block_n*(n-i-1), block_n);
                    //printf("n_thread %d \n", n_thread);
                    
                    multiplication(block_help, block, block_inverse, block_n, block_n, block_n); //in ost change
                    //printf("MULTIPLICATION\n");
                    //print_matrix_old(block_help, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 1\n");
                    //print_matrix_old(block, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 2\n");
                    //print_matrix_old(block_inverse, block_n, block_n, block_n);
                    row_minus(a, block_inverse, k, j_rows, r, N, block_n, flag, ost, n);
                }
            }
            //if (n_thread==0) printf("A 2\n");
	        //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        //if (n_thread==0) printf("INVERSE 2\n");
	        //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);

		    /*
		    if (n_thread==i%p) {
                get_row(inverse, buf, interest, j_rows, 0, i, N, block_n, flag, ost, n); //ROW
                get_row(a, buf2, interest, j_rows, i+1, n-1, N, block_n, flag, ost, n); //ROW
            }
            MPI_Bcast(buf, block_n*block_n*(i+1), MPI_DOUBLE, i%p, com); 
            MPI_Bcast(buf2, block_n*block_n*(n-i-1), MPI_DOUBLE, i%p, com);
            */
            /*
            for (int k=initial; k<j_rows; k++) {
                get_block_old(a, block_help, k, i, N, block_n);
                set_zero(a, j_rows, k, i, N, block_n, flag);
                
                multiplication(block_help, buf, buf_ans, block_n, block_n, block_n*(i+1)); //in ost change
                row_minus(inverse, buf_ans, k, j_rows, 0, i, N, block_n, flag, ost, n);
 
                multiplication(block_help, buf2, buf_ans, block_n, block_n, block_n*(n-i-1)); //in ost change
                row_minus(a, buf_ans, k, j_rows, i+1, n-1, N, block_n, flag, ost, n);
            }
            */
		    /*
		    if (n_thread==0) printf("EPOCH555\n");
		    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
            */
            //if (n_thread==0) printf("EPOCH\n");
	        //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_sum(p, 0, 0);
	    }
	    
        //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	    //reduce_sum(p, 0, 0);
	    //printf("HERE1\n");
	    //INVERSE STEP
	    if (n_thread==0) {
	        for (int u=0; u<n; u++) {
	            inv_swap[swap[u]]=u; 
	        }
	    }
	    MPI_Bcast(swap, N, MPI_INT, 0, com);
	    MPI_Bcast(inv_swap, N, MPI_INT, 0, com);
	    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    //if (n_thread==0) printf("EPOCH\n");
	    /*
	    printf("\n");
	    print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
        printf("\n");
        */
        //if (n_thread==0) printf("A 3\n");
	    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    //if (n_thread==0) printf("INVERSE 3\n");
	    //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
        
        int jj=0;
	    for (int i=n-1; i>=0; i--) {
	        int interest = i/p;
	        if (i%p > n_thread) jj = i/p;
		    else jj = i/p - 1;
		    //jj=get_rows(i, block_n, p, n_thread)-1;
		    
		    
		    if (n_thread==i%p) {
		        get_row(inverse, buf, interest, j_rows, 0, n-1, N, block_n, flag, ost, n); //ROW
		        //printf("arr %d n %d row\n", interest, n_thread);
		        //print_array(buf, N, block_n, 0, N);
		    }
		    MPI_Bcast(buf, block_n*N, MPI_DOUBLE, i%p, com);
		    
		    //printf("THREAD %d jj %d\n", n_thread, jj);
		    //printf("arrend\n");
		    //memcpy(buf, buf, N*block_n);
		    //printf("STEP 3, %d\n", n_thread);
		    
			        //multiplication(block_help, buf, buf_ans, block_n, block_n, N);
		        //if (n_thread==i%p) get_block(inverse, block, j_rows, interest, j, N, block_n, flag);
	            //MPI_Bcast(block, block_n*block_n, MPI_DOUBLE, i%p, com); 
            for (int k=jj; k>-1; k--) {
        		get_block_old(a, block_help, k, i, N, block_n);
        		//printf("STEP 4, %d\n", n_thread);
                for (int j=0; j<n; j++) {
                    get_block_old(buf, block, 0, j, N, block_n);
		            multiplication(block_help, block, block_inverse, block_n, block_n, block_n);
		            /*
		            printf("mult\n");
		            //print_array(block_help, block_n, 1, 0, N);
		            //print_array(buf, N, 1, 0, N);
		            printf("BUFANS 3\n");
	                print_array(buf_ans, N, block_n, 0, N);
	                */
	                row_minus(inverse, block_inverse, k, j_rows, j, N, block_n, flag, ost, n);
                    //row_minus(inverse, buf_ans, k, j_rows, 0, n-1, N, block_n, flag, ost, n);
	            }
	    	}
	    	//printf("STEP 5, %d\n", n_thread);
	    	//if (n_thread==0) printf("inverse step\n");
	        //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    	//reduce_sum(p, 0, 0);
	    }
	    
	    /*
	    if (n_thread==0) printf("CHANGIING\n");
	    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    if (n_thread==0) printf("\n");
	    print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	    
	    //set_big_pthread(double* inverse, double* help, int* swap, int k, int N, int m, int n_thread, int p)
	    //void mpi_set_big(double* inverse, double* help, int* swap, int N, int m, int n_thread, int p)
	    printf("swap\n");
		print_array_int(swap, n, 1, 0, N);
		printf("inv_swap\n");
		print_array_int(inv_swap, n, 1, 0, N);
		printf("arrend\n");
		*/
		mpi_set_big(inverse, a, swap, inv_swap, N, block_n, n_thread, p, com);
	    
	    return 0;
	    //printf("RET\n");
	    //DONE
    } else {
        if (max_r == n) flag = 1;
        //printf("J_ROWS %d thread %d\n", j_rows, n_thread);
        for (int i=0; i<n+1; i++) { //main string
	    	mn=0;
		    mncol=-1;
		    first=0;
		    //printf("BBBBBBBBB\n");
		    int interest = i/p;
		    //printf("INTEREST %d %d\n", i, interest);
		    //int global_jj=0; //jj=0;
		    //if (i%p <= n_thread) global_jj = i - i%p + n_thread;
		    //else global_jj = i - i%p + p + n_thread;
		    //jj = global_jj / p;
		    //int j_rows = get_rows(N, block_n, p, n_thread);
		    int initial = (i%p < n_thread ? i/p : i/p + 1);
		    //printf("HERE BEFORE %e mn %d mncol\n", mn, mncol);
		    if (n_thread==i%p) {
		        for (int j=i; j<n; j++) {
		                //printf("%d i %d j %d n_thread\n", i, j, n_thread);
		                //printf("%e %d elem \n", a[i*N+j], n_thread);
			                if (n_thread!=j%p) {
			                    get_block(a, block, j_rows, interest, j, N, block_n, flag);
			                    MPI_Send(block, block_n*block_n, MPI_DOUBLE, j%p, 0, com);
			                } else {
			                    get_block(a, block, j_rows, interest, j, N, block_n, flag);
			                    int ret = solve_Gauss_block(block, block_inverse, block_swap, block_n); //inverse in block
		                        if (ret!=-1) {
				                    t=norma(block, block_n);
				                    //printf("%e\n", t);
				                    if ((r=fabs(t))<mn || first==0) {
				                        first=1;
				                        mn=r;
				                        //printf("%e mn %d nthread %d jjj\n", mn, n_thread, j);
				                        mncol=j;
				                    }
		                        }
			                }
			            //print_matrix_old(block, block_n, block_n, block_n);
		                
		        } 
		        if (i==n) {
	                //get_block(a, block, interest, j, N, block_n);
	                get_block(a, copy_block, j_rows, interest, n, N, block_n, flag);
		            get_block_old(copy_block, block_help, 0, 0, block_n, ost);
                    int ret = solve_Gauss_block(block_help, block_inverse, block_swap, ost); //inverse in block
                    set_block_old(copy_block, block_help, 0, 0, block_n, ost);
                    if (ret!=-1) {
	                    t=norma(copy_block,ost);
	                    //printf("%e\n", t);
	                    if ((r=fabs(t))<mn || first==0) {
	                        first=1;
	                        mn=r;
	                        //printf("%e mn %d nthread %d jjj\n", mn, n_thread, i);
	                        mncol=i;
	                    }
		            }
		        }
		    } else {
		        int jj_rows = j_rows;
		        if ((j_rows-1)*p + n_thread==n) jj_rows--;
                for (int jjj = initial; jjj < jj_rows; jjj++) {
                    MPI_Status st;
                    MPI_Recv(block, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
                    int ret = solve_Gauss_block(block, block_inverse, block_swap, block_n); //inverse in block
                    if (ret!=-1) {
	                    t=norma(block, block_n);
	                    //printf("%e\n", t);
	                    if ((r=fabs(t))<mn || first==0) {
	                        first=1;
	                        mn=r;
	                        //printf("%e mn %d nthread %d jjj\n", mn, n_thread, jjj);
	                        mncol=jjj*p + n_thread;
	                    }
                    }
                }
                
            }
		    //printf("HERE %e mn %d mncol\n", mn, mncol);
		    //WAS IN GENERAL
		    /*
		    if (first==0) {
		        free(block_swap);
		        free(block);
		        free(block_inverse);
		        free(block_help);
		        return -1; //degenerate matrix BIGGEST
		    }
		    
		    */
		    pair minim;
		    minim.x = mn;
		    minim.i = mncol;
		    /*
		    if (first!=0) {
		        *inv_normas=mn;
		        *int_normas=mncol;
		    }
		    mncol=-1;
		    mn=-1;
		    */
		   
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_min(p, inv_normas, int_normas, &mn, &mncol);
		    //printf("RECV %e %d %d\n", EPS*norm*mn, mncol, i);
		    if (n_thread!=i%p) {
		        MPI_Send(&minim, 1, MPI_DOUBLE_INT, i%p, 0, com);
		    } else {
		        pair another_minim;  
		        for (int jjj=0; jjj<i%p; jjj++) {
		            MPI_Status st;
			        MPI_Recv(&another_minim, 1, MPI_DOUBLE_INT, jjj, 0, com, &st);
			        if ((another_minim.x>-1 && another_minim.x<mn && another_minim.i!=-1) || mncol==-1) {
			            //first=1;
			            mn = another_minim.x;
			            mncol = another_minim.i;
			        }
			        //printf("RECV %e %d %d\n", EPS*norm*mn, mncol, i);
			    }
			    for (int jjj=i%p + 1; jjj<p; jjj++) {
		            MPI_Status st;
			        MPI_Recv(&another_minim, 1, MPI_DOUBLE_INT, jjj, 0, com, &st);
			        if ((another_minim.x>-1 && another_minim.x<mn && another_minim.i!=-1) || mncol==-1)  {
			            //first=1;
			            mn = another_minim.x;
			            mncol = another_minim.i;
			        }
			        
			    }
			    minim.x = mn;
		        minim.i = mncol;
			}
			MPI_Bcast(&minim, 1, MPI_DOUBLE_INT, i%p, com);
		    //printf("%d nthread %e min %d %e\n", n_thread, minim.x, minim.i, norm);
		    int error_flag=0, error_fl=0;
		    if (minim.i==-1 || 1 < EPS*minim.x*norm) {
		        //printf("NORMNORM %e\n", EPS*minim.x*norm);
		        error_flag=1;
		         //or down??????????????????????????
                //return DEGENERATE;		    
		    }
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
                return -2;
            }
            
            
		    //check if DEGENERATE
		    //change
		    /*
		    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH1\n");
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH2\n");
	        */
		    //SLEEP!
		    if (minim.i!=i && minim.i!=-1) {
		        //void mpi_changeCols(double* a, int n, int m, int j, int jj, int n_thread, int p)
		        //printf("CHANGECOLS %d %d\n", minim.i, i);
		        mpi_changeCols(a, N, block_n, minim.i, i, n_thread, p);  
		        if (n_thread==0) {
		            int d=swap[i];
	                swap[i]=swap[minim.i];
	                swap[minim.i]=d;
	            }  
		    }
		    
		    /*
		    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH3\n");
	       
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	         if (n_thread==0) printf("EPOCH4\n");
	         */
	        //inv_normas[n_thread]=-1; //WHY WE NEED THIS?
	        //int_normas[n_thread]=-1;
		   
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_sum(p, 0, 0);
		    
		    
		    //swapping
		    
		    
		    //Gauss direct step
		    if (n_thread==i%p) {
		        //Можно сделать общим для ускорения или запомнить заранее, ищем эту штуку p раз
		        //Нужно, иначе конфликт по чтению
		        if (i!=n) {
		            get_block(a, copy_block, j_rows, interest, i, N, block_n, flag); 
		            solve_Gauss_block(copy_block, block_inverse, block_swap, block_n); //in block exists inverse
		            create_trivial(a, interest, i, N, block_n);
		        } else {
		            get_block(a, copy_block, j_rows, interest, i, N, block_n, flag); 
		            get_block_old(copy_block, block_help, 0, 0, block_n, ost);
		            solve_Gauss_block(block_help, block_inverse, block_swap, ost); //in block exists inverse
		            //create_trivial(a, interest, i, N, block_n);
		            
		            double* t=a+interest*block_n*N+i*block_n;
		            for (int l=0; l<ost; l++) {
			            double* p=t+l*N;
			            for (int r=0; r<ost; r++) {
				            if (l!=r) p[r]=0;
                    		else p[r]=1;
			            }
		            }
		            
		            //memset(copy_block, 0, block_n*block_n*sizeof(double));
		            set_block_old(copy_block, block_help, 0, 0, block_n, ost);
		        }
            }
            //reduce_sum(p, 0, 0);
            /*
            if (n_thread==0) printf("EZZZZZZZZZZz\n");
            print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        if (n_thread==0) printf("EPOCH333\n");
	        */
            MPI_Bcast(copy_block, block_n*block_n, MPI_DOUBLE, i%p, com);
            //if (n_thread==0) print_array(copy_block, block_n, block_n, 0, block_n*block_n);
            
            //if ((i+1)%p <= n_thread) global_jj = (i+1) - (i+1)%p + n_thread;
		    //else global_jj = (i+1) - (i+1)%p + p + n_thread;
		    
            initial = ((i+1)%p <= n_thread ? (i+1)/p : (i+1)/p + 1);
            //if (n_thread==0) printf("EPOCH5789\n");
		    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    //if (i!=n) { //потому что при n один блок останется, he is already trivial PROBLEM
		        if (n_thread==i%p) { //fly
		            for (int j=0; j<i+1; j++) {
		                if (n_thread!=j%p) {
		                    get_block(inverse, block_inverse, j_rows, interest, j, N, block_n, flag); //FIND
		                    /*
		                    printf("BLOCK_INVERSE %d\n", j);
		                    print_array(block_inverse, block_n, block_n, 0, block_n*block_n);
		                    printf("\n");
		                    */
		                    MPI_Send(block_inverse, block_n*block_n, MPI_DOUBLE, j%p, 0, com);
		                    MPI_Status st;
		                    MPI_Recv(block_help, block_n*block_n, MPI_DOUBLE, j%p, 0, com, &st);
		                } else {
		                    
		                    //printf("BLOCK_INVERSE %d\n", j);
		                    get_block(inverse, block_inverse, j_rows, interest, j, N, block_n, flag);
		                    /*
		                    if (n_thread == 0) {
		                    printf("STEP 1\n");
		                    print_array(copy_block, block_n, block_n, 0, block_n*block_n);
		                    printf("\n");
		                    }
		                    */
		                    multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
		                }
		                set_block(inverse, block_help, j_rows, interest, j, N, block_n, flag);
		                //printf("BLOCK_HELP\n");
		                //print_array(block_help, block_n, block_n, 0, block_n*block_n);
		                //printf("\n");
		            }
		            
		        } else {
		            int ending = (n_thread < i%p ? i/p + 1 : i/p);
                    for (int jjj = 0; jjj < ending; jjj++) {
                        MPI_Status st;
                        MPI_Recv(block_inverse, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
                        /*
                        if (n_thread == 0) {
                        printf("STEP 2\n");
                        print_array(copy_block, block_n, block_n, 0, block_n*block_n);
                        printf("\n");
                        }
                        */
                        multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
                        MPI_Send(block_help, block_n*block_n, MPI_DOUBLE, i%p, 0, com);
                    }
		            
		        }
		        

		        if (n_thread==i%p) {
		            for (int j=i+1; j<n+1; j++) {
		                if (n_thread!=j%p) {
		                    get_block(a, block_inverse, j_rows, interest, j, N, block_n, flag);
		                    //printf("FOR A2 j_rows %d interest %d j %d flag %d\n", j_rows, interest, j, flag);
		                    MPI_Send(block_inverse, block_n*block_n, MPI_DOUBLE, j%p, 0, com);
		                    MPI_Status st;
		                    MPI_Recv(block_help, block_n*block_n, MPI_DOUBLE, j%p, 0, com, &st);
		                } else {
		                    get_block(a, block_inverse, j_rows, interest, j, N, block_n, flag);
		                    //printf("FOR A1 j_rows %d interest %d j %d \n", j_rows, interest, j);
		                    //print_array(block_inverse, block_n, block_n, 0, block_n*block_n);
		                    /*
		                    if (n_thread == 0) {
		                    printf("STEP 3\n");
		                    print_array(copy_block, block_n, block_n, 0, block_n*block_n);
		                    printf("\n");
		                    }
		                    */
		                    multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
		                    //printf("FOR AAA\n");
		                    //print_array(block_help, block_n, block_n, 0, block_n*block_n);
		                }
		                set_block(a, block_help, j_rows, interest, j, N, block_n, flag);
		            }
		        } else {
		            //j_rows = get_rows(N, block_n, p, n_thread);
                    
                    for (int jjj = initial; jjj < j_rows; jjj++) { //IS RIGHT?
                        MPI_Status st;
                        MPI_Recv(block_inverse, block_n*block_n, MPI_DOUBLE, i%p, 0, com, &st);
                        //printf("FOR A2\n");
		                //print_array(block_inverse, block_n, block_n, 0, block_n*block_n);
		                /*
		                if (n_thread == 0) {
		                printf("STEP 4\n");
	                    print_array(copy_block, block_n, block_n, 0, block_n*block_n);
	                    printf("\n");
	                    }
	                    */
                        multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n);
                        //printf("FOR AA\n");
		                //print_array(block_help, block_n, block_n, 0, block_n*block_n);
                        MPI_Send(block_help, block_n*block_n, MPI_DOUBLE, i%p, 0, com);
                    }
		        }
		         
		        /*
		        for (int j=jj; j<n; j+=p) {
		            //p[j]*=rmxsgn;
		            get_block(a, block_inverse, i, j, N, block_n);
		            multiplication(copy_block, block_inverse, block_help, block_n, block_n, block_n); //0
		            set_block(a, block_help, i, j, N, block_n);
		        }
		        */
		    //} 
		    /*
		    if (n_thread==0) printf("EPOCH5\n");
		    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        
	        if (n_thread==0) printf("EPOCH6\n");
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    */
            //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_sum(p, 0, 0);
		    //OK
		    
		    //PAUSE
		    
		    //if (n_thread==0) printf("\n");
		    
		    //if (n_thread==0) printf("EPOCH5\n");
		    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        
	        //if (n_thread==0) printf("EPOCH6\n");
	        //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
		    
		    
		    int size1 = (i + 1)*block_n;
            int add1 = size1 - block_n + ost;
            size1 = (size1 <= N ? size1 : add1);
            
            int size2 = (n - i)*block_n;
            int add2 = size2 - block_n + ost;
            size2 = (size2 <= N ? size2 : add2);
		    if (n_thread==i%p) {
                //if (r <= i) get_block(inverse, block, j_rows, interest, r, N, block_n, flag);
                //else get_block(a, block, j_rows, interest, r, N, block_n, flag);
                get_row(inverse, buf, interest, j_rows, 0, i, N, block_n, flag, ost, n);
                get_row(a, buf2, interest, j_rows, i+1, n, N, block_n, flag, ost, n);
                //print_matrix_old(buf, (i + 1)*block_n, block_n, block_n);
                //print_matrix_old(buf2, size*block_n, block_n, block_n);
            }
            
            MPI_Bcast(buf, block_n*size1, MPI_DOUBLE, i%p, com); 
            MPI_Bcast(buf2, block_n*size2, MPI_DOUBLE, i%p, com);
            

            
            for (int k=initial; k<j_rows; k++) {
                //get_block(a, block, j_rows, interest, j, N, block_n, flag);
                //get_block_old(a, block_help, k, i, N, block_n);
                get_block(a, block_help, j_rows, k, i, N, block_n, flag);
                set_zero(a, j_rows, k, i, N, block_n, flag);
                    
                for (int r = 0; r <= i; r++) {
                    //printf("ETAP n_thread %d \n", n_thread);
                    get_block_old(buf, block, 0, r, size1, block_n);
                    //printf("n_thread %d \n", n_thread);
                    /*
                    if (n_thread == 0) {
                    printf("STEP 5\n"); !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                    print_array(block_help, block_n, block_n, 0, block_n*block_n);
                    printf("\n");
                    }
                    */
                    multiplication(block_help, block, block_inverse, block_n, block_n, block_n); //in ost change
                    //printf("MULTIPLICATION\n");
                    //print_matrix_old(block_help, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 1\n");
                    //print_matrix_old(block, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 2\n");
                    //print_matrix_old(block_inverse, block_n, block_n, block_n);
                    row_minus(inverse, block_inverse, k, j_rows, r, N, block_n, flag, ost, n);
                }
                for (int r = i+1; r < n + 1; r++) {
                    //printf("ETAP n_thread %d \n", n_thread);
                    get_block_old(buf2, block, 0, r - i - 1, size2, block_n);
                    //printf("n_thread %d \n", n_thread);
                    /*
                    if (n_thread == 0) {
                    printf("STEP 6\n");
                    print_array(block_help, block_n, block_n, 0, block_n*block_n);
                    printf("\n");
                    }
                    */
                    multiplication(block_help, block, block_inverse, block_n, block_n, block_n); //in ost change
                    //printf("MULTIPLICATION\n");
                    //print_matrix_old(block_help, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 1\n");
                    //print_matrix_old(block, block_n, block_n, block_n);
                    //printf("MULTIPLICATION 2\n");
                    //print_matrix_old(block_inverse, block_n, block_n, block_n);
                    row_minus(a, block_inverse, k, j_rows, r, N, block_n, flag, ost, n);
                }
            }
		    

		    
		    
		    
		    /*
            if (n_thread==0) printf("EPOCH555 A\n");
            print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
            if (n_thread==0) printf("EPOCH555 INVERSE\n");
	        print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	        */
		    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		    //reduce_sum(p, 0, 0);
	    }
	    
        //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	    //reduce_sum(p, 0, 0);
	    //printf("HERE1\n");
	    //INVERSE STEP
	    if (n_thread==0) {
	        for (int u=0; u<n; u++) {
	            inv_swap[swap[u]]=u; 
	        }
	    }
	    MPI_Bcast(swap, N, MPI_INT, 0, com);
	    MPI_Bcast(inv_swap, N, MPI_INT, 0, com);
	    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    //if (n_thread==0) printf("EPOCH\n");
	    /*
	    if (n_thread == 0) printf("\n");
	    print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
        if (n_thread == 0) printf("\n");
        */
        //if (n_thread==0) printf("EPOCH after\n");
	    //print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
        
        //if (n_thread==0) printf("EPOCH afffter\n");
        //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
        
        
        int jj=0;
        
        for (int i=n; i>=0; i--) {
	        int interest = i/p;
	        if (i%p > n_thread) jj = i/p;
		    else jj = i/p - 1;
		    //jj=get_rows(i, block_n, p, n_thread)-1;
		    
		    
		    if (n_thread==i%p) {
		        get_row(inverse, buf, interest, j_rows, 0, n, N, block_n, flag, ost, n); //ROW
		        //printf("arr %d n %d row\n", interest, n_thread);
		        //print_array(buf, N, block_n, 0, N);
		    }
		    MPI_Bcast(buf, block_n*N, MPI_DOUBLE, i%p, com);
		    
		    //printf("THREAD %d jj %d\n", n_thread, jj);
		    //printf("arrend\n");
		    //memcpy(buf, buf, N*block_n);
		    //printf("STEP 3, %d\n", n_thread);
		    
			        //multiplication(block_help, buf, buf_ans, block_n, block_n, N);
		        //if (n_thread==i%p) get_block(inverse, block, j_rows, interest, j, N, block_n, flag);
	            //MPI_Bcast(block, block_n*block_n, MPI_DOUBLE, i%p, com); 
            for (int k=jj; k>-1; k--) {
        		//get_block_old(a, block_help, k, i, N, block_n);
        	    get_block(a, block_help, j_rows, k, i, N, block_n, flag);
        		//printf("STEP 4, %d\n", n_thread);
                for (int j=0; j < n + 1; j++) {
                    get_block_old(buf, block, 0, j, N, block_n);
                    //get_block(double* a, double* block, int k, int i, int j, int n, int m, int flag)
                    /*
                    if (n_thread == 0) {
                    printf("STEP 7\n");
                    print_array(block_help, block_n, block_n, 0, block_n*block_n);
                    printf("\n");
                    }
                    */
		            multiplication(block_help, block, block_inverse, block_n, block_n, block_n);
	                row_minus(inverse, block_inverse, k, j_rows, j, N, block_n, flag, ost, n);
                    //row_minus(inverse, buf_ans, k, j_rows, 0, n-1, N, block_n, flag, ost, n);
	            }
	    	}
	    	//printf("STEP 5, %d\n", n_thread);
	    	//if (n_thread==0) printf("inverse step\n");
	        //print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    	//reduce_sum(p, 0, 0);
	    }
        
        
        
	    /*
	    if (n_thread==0) printf("CHANGIING\n");
	    print_matrix(a, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    if (n_thread==0) printf("\n");
	    print_matrix(inverse, N, block_n, p, n_thread, buf, N, MPI_COMM_WORLD);
	    */
	    //SYNCRONIZATION POINT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	    
	    //set_big_pthread(double* inverse, double* help, int* swap, int k, int N, int m, int n_thread, int p)
	    //void mpi_set_big(double* inverse, double* help, int* swap, int N, int m, int n_thread, int p)
	    /*
	    printf("swap\n");
		print_array_int(swap, n, 1, 0, N);
		printf("inv_swap\n");
		print_array_int(inv_swap, n, 1, 0, N);
		printf("arrend\n");
		*/
		mpi_set_big_ost(inverse, a, swap, inv_swap, N, block_n, n_thread, p, com);
	    
	    return 0;
	    //printf("RET\n");
	    //DONE
        
    }
    
    return -1;
}
