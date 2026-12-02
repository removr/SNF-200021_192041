SRC_DIR := src
OBJ_DIR := obj
LIB_DIR := lib
TEST_DIR := tests

SRC := $(wildcard $(SRC_DIR)/*.c)
OBJ := $(patsubst $(SRC_DIR)/%.c, $(OBJ_DIR)/%.o, $(SRC))
BIN := *.out *.mexa64
LIB := *.so
TEST := BEM_matrix_lvl_*.txt W_compressed_matlab_lvl_*.txt $(TEST_DIR)/__pycache__/

MATLAB := /usr/local/MATLAB/R2026a
MEX := $(MATLAB)/bin/mex

BEMBEL := $(HOME)/bembel-main/
EIGEN := /usr/include/eigen3/

PY_EXT := $(shell python3-config --extension-suffix)
PYBIND_INC := $(shell python3 -m pybind11 --includes)
PY_LIBS := $(LIB_DIR)/BEM$(PY_EXT) $(LIB_DIR)/awTransform$(PY_EXT) $(LIB_DIR)/awCompression$(PY_EXT)

CC := gcc
CFLAGS := -I $(MATLAB)/extern/include -I include -O -fPIC -ansi -Wall -MMD -MP

CXX := g++
CXXFLAGS := -I $(BEMBEL) -I $(EIGEN) -I $(MATLAB)/extern/include -I include $(PYBIND_INC) -std=c++11 -O3 -fPIC -fopenmp -MMD -MP

LDFLAGS := -g -L /usr/local/lib -lm

.PHONY: all clean clean-bin clean-test test

all:	matlab python assembleMatrix_txt.out

matlab:	anisoKon.mexa64 getJs.mexa64 firstCompression.mexa64 secondCompression.mexa64 assembleMatrix.mexa64

python:	$(PY_LIBS)

anisoKon.mexa64:	$(OBJ_DIR)/anisoKon.o $(OBJ_DIR)/anisoTrafo.o $(OBJ_DIR)/mask13.o $(OBJ_DIR)/sparse.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $^

getJs.mexa64:	$(OBJ_DIR)/getJs.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $^

firstCompression.mexa64:	$(OBJ_DIR)/firstCompression.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $^

secondCompression.mexa64:	$(OBJ_DIR)/secondCompression.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o $(OBJ_DIR)/multiindex13.o
	$(MEX) $^

assembleMatrix.mexa64:	$(OBJ_DIR)/assembleMatrix.o
	$(MEX) $^ LDFLAGS="$(LDFLAGS)"

assembleMatrix_txt.out:	$(OBJ_DIR)/assembleMatrix_txt.o
	$(CXX) -O3 -fopenmp $^ -I $(BEMBEL) -I $(EIGEN) -o assembleMatrix_txt.out

$(LIB_DIR)/BEM$(PY_EXT): $(OBJ_DIR)/py_BEM.o | $(LIB_DIR)
	$(CXX) -shared -fopenmp $^ -o $@

$(LIB_DIR)/awTransform$(PY_EXT): $(OBJ_DIR)/py_awTransform.o $(OBJ_DIR)/anisoTrafo.o $(OBJ_DIR)/mask13.o $(OBJ_DIR)/sparse.o $(OBJ_DIR)/multiindex13.o | $(LIB_DIR)
	$(CXX) -shared $^ -o $@

$(LIB_DIR)/awCompression$(PY_EXT): $(OBJ_DIR)/py_awCompression.o $(OBJ_DIR)/py_getJs.o $(OBJ_DIR)/py_firstCompression.o $(OBJ_DIR)/py_secondCompression.o $(OBJ_DIR)/multiindex13.o $(OBJ_DIR)/blockCompression.o $(OBJ_DIR)/distances.o $(OBJ_DIR)/coordinates13.o | $(LIB_DIR)
	$(CXX) -shared $^ -o $@

test:
	$(MAKE) matlab
	$(MAKE) python
	$(MAKE) assembleMatrix_txt.out
	for file in `ls -p $(TEST_DIR)/ | grep -v / | grep py`; do\
		module="$(TEST_DIR).$${file%.py}";\
		echo "================ $${module} ================\n";\
		python3 -m $${module};\
	done;


$(OBJ_DIR)/%.o:	$(SRC_DIR)/%.c | $(OBJ_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(OBJ_DIR)/%.o:	$(SRC_DIR)/%.cpp | $(OBJ_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(OBJ_DIR):
	mkdir -p $@

$(LIB_DIR):
	mkdir -p $@

clean:
	@$(RM) -rv $(OBJ_DIR) __pycache__/

clean-bin:
	@$(RM) -rv $(BIN) $(LIB_DIR)

clean-test:
	@$(RM) -rv $(TEST)

DEPS := $(wildcard $(OBJ_DIR)/*.d)

-include $(DEPS)

