FLAGS = mpicxx -c -isystem /usr/lib/x86_64-linux-gnu/openmpi/include/ -mfpmath=sse -fstack-protector-all -O3 -W -Wall -Wextra -Wunused -Wcast-align -Werror -pedantic -pedantic-errors -Wfloat-equal -Wpointer-arith -Wformat-security -Wmissing-format-attribute -Wformat=1 -Wwrite-strings -Wcast-align -Wno-long-long -Woverloaded-virtual -Wnon-virtual-dtor -Wcast-qual -Wno-suggest-attribute=format

all : a.out

a.out : main.o io_array.o solve.o
	mpicxx $^ -lm -o $@
main.o : main.cpp io_status.h io_array.h solve.h
	$(FLAGS) main.cpp $<
io_array.o : io_array.cpp io_status.h io_array.h
	$(FLAGS) io_array.cpp $<
solve.o : solve.cpp io_status.h io_array.h solve.h
	$(FLAGS) solve.cpp $<

clean : 
	rm -f *.o *.out
