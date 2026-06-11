# ===== HDF5 + GSL (Conda environment) =====
# Uses libraries from the currently active conda env

HDF5_C_INCLUDE = -I $(CONDA_PREFIX)/include
HDF5_C_LIBS = -L $(CONDA_PREFIX)/lib -lpthread -lssl -lcrypto -lz -lm -lhdf5 -lhdf5_hl -lgsl -lgslcblas

# ===== Compiler setup =====
CC = cc
CFLAGS = -O3 -std=c99 -pedantic -Wall -Wextra -Wwrite-strings -g
# ===== Include and Link paths =====
INCLDIRS = $(HDF5_C_INCLUDE) -I /usr/include -I ../
LFLAGS = $(HDF5_C_LIBS)
# ===== Sources =====
SOURCES = read_hdf5.c write_hdf5.c NFW_CDF.c hod.c compute_mocks.c
OBJECTS = $(SOURCES:.c=.o)
HEADERS = read_hdf5.h
EXEC = compute_mocks

.c.o:
	$(CC) $(CFLAGS) $(INCLDIRS) -c $<

all: $(EXEC)

$(EXEC): $(OBJECTS)
	$(CC) $(CFLAGS) -o $(EXEC) $(OBJECTS) $(LFLAGS)

$(OBJECTS): $(HEADERS) Makefile

clean:
	rm -f $(EXEC) *~ $(OBJECTS)


