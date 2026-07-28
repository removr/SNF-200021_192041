SRC_DIR := src
OBJ_DIR := obj
BIN_DIR := .

SRC := $(wildcard $(SRC_DIR)/*.c)
OBJ := $(patsubst $(SRC_DIR)/%.c, $(OBJ_DIR)/%.o, $(SRC))
BIN := *.out *.mexa64

MATLAB := /usr/local/MATLAB/R2026a
MEX := $(MATLAB)/bin/mex

BEMBEL := ~/bembel-main/
EIGEN := ~/usr/include/eigen3/

CC := gcc
CFLAGS=-I $(MATLAB)/extern/include -I include -O -fPIC -ansi -Wall

CXX := g++
CXXFLAGS := -I $(BEMBEL) -I $(EIGEN) -I $(MATLAB)/extern/include -std=c++11 -O3 -fPIC -fopenmp

LDFLAGS := -g -L /usr/local/lib -lm

.PHONY: all clean clean-vim

all: anisoKon getJs firstCompression secondCompression assembleMatrix assembleMatrix_txt

anisoKon:	$(OBJ_DIR)/anisoKon.o $(OBJ_DIR)/anisoTrafo.o $(OBJ_DIR)/mask13.o $(OBJ_DIR)/sparse.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $(OBJ_DIR)/anisoKon.o $(OBJ_DIR)/anisoTrafo.o $(OBJ_DIR)/mask13.o $(OBJ_DIR)/sparse.o $(OBJ_DIR)/multiindex13.o

getJs:		$(OBJ_DIR)/getJs.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $(OBJ_DIR)/getJs.o $(OBJ_DIR)/multiindex13.o

firstCompression:	$(OBJ_DIR)/firstCompression.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $(OBJ_DIR)/firstCompression.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o $(OBJ_DIR)/multiindex13.o

secondCompression:	$(OBJ_DIR)/secondCompression.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $(OBJ_DIR)/secondCompression.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o $(OBJ_DIR)/multiindex13.o

assembleMatrix:		$(OBJ_DIR)/assembleMatrix.o
	$(MEX) $(OBJ_DIR)/assembleMatrix.o LDFLAGS="$(LDFLAGS)"

assembleMatrix_txt:		$(OBJ_DIR)/assembleMatrix_txt.o
	$(CXX) -O3 -fopenmp $(OBJ_DIR)/assembleMatrix_txt.o -I $(BEMBEL) -I $(EIGEN) -o assembleMatrix_txt.out


$(OBJ_DIR)/%.o:	$(SRC_DIR)/%.c | $(OBJ_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(OBJ_DIR)/%.o:	$(SRC_DIR)/%.cpp | $(OBJ_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(OBJ_DIR):
	mkdir -p $@

clean:
	@$(RM) -rv $(OBJ_DIR)

clean-bin:
	@$(RM) -v $(BIN)
