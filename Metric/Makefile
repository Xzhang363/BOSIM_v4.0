ifndef FILE
FILE=wpneim-p.cpp
# FILE=rib-s.cpp
# FILE=pineim.cpp
# FILE=wgeim.cpp
# FILE=mmieim.cpp
# FILE=pneim.cpp
# FILE=pneim-p.cpp
# FILE=wpneim-p.cpp
# FILE=pneimv.cpp
# FILE=strip.cpp
endif
#
# https://www.siio.eu/eims.html
#
# FLAGS = -ffast-math -O2 -Wall -ggdb -fopenmp
FLAGS = -ffast-math -O2 -Wall -ggdb -pthread -std=c++11
CC = g++
# CC = x86_64-w64-mingw32-g++		# TODO: support windows

OBJ = slams.o slamarr.o slamode.o gengwed.o structure.o matrix.o complex.o inout.o integral.o matlvis.o slaref.o bepfld.o quepfld.o bundle.o cmt.o eim.o veims.o fbmode.o
# OBJ=$(patsubst %.cpp, %.o, $(wildcard *.cpp))
# HEAD = slams.h slamarr.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h integral.h matlvis.h slaref.h bepfld.h quepfld.h bundle.h cmt.h eim.h veims.h fbmode.h metric.h profiledef.h

# ---------------------------------------------------------------------

# s : s.cpp $(OBJ) $(HEAD)
   #  $(CC) $(FLAGS) s.cpp $(OBJ)  -o s

# sobj=$(patsubst %.cpp %.o, $(FILE))
target=$(FILE:.cpp=.exe)

all: $(target)
	@echo $(target)	"Generated Successfully!!"

$(target) : $(FILE) $(OBJ) $(HEAD)
	$(CC) $(FLAGS) $(FILE) $(OBJ)  -o $@

# ---------------------------------------------------------------------

fbmode.o : fbmode.cpp fbmode.h bepfld.h slamarr.h slamode.h matlvis.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c fbmode.cpp

veims.o : veims.cpp veims.h slams.h slamarr.h slamode.h integral.h matlvis.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c veims.cpp

cmt.o : cmt.cpp cmt.h matlvis.h slamarr.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c cmt.cpp

eim.o : eim.cpp eim.h matlvis.h slams.h slamarr.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c eim.cpp

slaref.o : slaref.cpp slaref.h slamarr.h slamode.h gengwed.h structure.h complex.h
	$(CC) $(FLAGS) -c slaref.cpp

bundle.o : bundle.cpp quepfld.h bepfld.h slams.h matlvis.h slamarr.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c bundle.cpp

quepfld.o : quepfld.cpp quepfld.h bepfld.h slams.h matlvis.h slamarr.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c quepfld.cpp

bepfld.o : bepfld.cpp bepfld.h quepfld.h matlvis.h slamarr.h slams.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c bepfld.cpp

slams.o : slams.cpp slams.h slamarr.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c slams.cpp

slamarr.o : slamarr.cpp slamarr.h bepfld.h matlvis.h slamode.h gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c slamarr.cpp

slamode.o : slamode.cpp slamode.h slamarr.h slams.h matlvis.h gengwed.h structure.h matrix.h complex.h inout.h integral.h
	$(CC) $(FLAGS) -c slamode.cpp

matlvis.o : matlvis.cpp matlvis.h complex.h structure.h
	$(CC) $(FLAGS) -c matlvis.cpp

integral.o : integral.cpp integral.h gengwed.h complex.h
	$(CC) $(FLAGS) -c integral.cpp

gengwed.o : gengwed.cpp gengwed.h structure.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c gengwed.cpp

structure.o : structure.cpp structure.h matlvis.h gengwed.h matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c structure.cpp

matrix.o : matrix.cpp matrix.h complex.h inout.h
	$(CC) $(FLAGS) -c matrix.cpp

complex.o : complex.cpp complex.h inout.h
	$(CC) $(FLAGS) -c complex.cpp

inout.o : inout.cpp inout.h
	$(CC) $(FLAGS) -c inout.cpp

# ---------------------------------------------------------------------

obj : $(OBJ) $(HEAD)
	make -s $(OBJ)

# ---------------------------------------------------------------------

clean :
	rm -f *.o
	rm -f $(TARGET)
	@# rm -f s s.cpp
	@# rm *.m

edit:
	vim $(FILE)

inputf=$(FILE:eim.cpp=profile.txt)

run:
	# echo $(inputf)
	# ./$(target) -i $(inputf)
	# ./$(target) -i psprofile_s.txt
	./$(target) -i psprofile_temp.txt

debug:
	# gdb --args ./$(target) -i $(inputf)
	# gdb --args ./$(target) -i psprofile_s.txt
	gdb --args ./$(target) -i psprofile_temp.txt

check:
	vimdiff output.txt output-bck.txt
	# diff output.txt output-bck.txt


