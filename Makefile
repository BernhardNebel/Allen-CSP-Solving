# Makefile to create all programs

#CFLAGS  = -g
CFLAGS = -O3 
#CFLAGS = -O3 -m486
#CC = gcc

all: solve gencsp prop gen3cnfset cover  genall splitinfo 

allenfop.o: allen.h allenop.h allenfop.h allenop.c allenfop.c

allenop.o: allen.h allenop.h allenop.c

allenio.o: allen.h allenop.h allenfop.h allenio.c

pc1.o:  allen.h  allenfop.h pc1.c

pcvb.o:  allen.h  allenfop.h pcvb.c

solve.o: allen.h allenfop.h allenio.h solve.c

solve: allen.h allenfop.h allenio.h allenop.o allenfop.o allenio.o pc1.o pcvb.o solve.o
	$(CC) solve.o pc1.o pcvb.o allenio.o allenop.o allenfop.o -o solve

gencsp.o: allen.h allenfop.h allenop.h allenio.h gencsp.c

gencsp: allen.h allenfop.h allenio.h allenop.o allenfop.o allenio.o gencsp.o
	$(CC)  gencsp.o allenio.o allenop.o allenfop.o -o gencsp

prop.o:  allen.h allenfop.h allenop.h allenio.h prop.c

prop:   allen.h allenfop.h allenio.h allenop.o allenfop.o allenio.o prop.o
	$(CC)  prop.o allenio.o allenop.o allenfop.o -o prop

gen3cnfset.o: allen.h allenfop.h allenop.h allenio.h gen3cnfset.c

gen3cnfset:   allen.h allenfop.h allenio.h allenop.o allenfop.o allenio.o gen3cnfset.o
	$(CC)  gen3cnfset.o allenio.o allenop.o allenfop.o -o gen3cnfset

cover.o: allen.h allenio.h allenop.h allenfop.h cover.c

cover:   allen.h allenio.h allenop.h allenio.c allenop.c allenfop.o cover.o
	$(CC)  cover.o allenio.o allenop.o allenfop.o -o cover

genall.o: allen.h  allenio.h allenop.h genall.c

genall:  allen.h  allenio.h allenfop.o allenop.o allenio.o genall.o
	$(CC)  genall.o allenio.o allenop.o -o genall

splitinfo.o:  allen.h allenfop.h allenop.h allenio.h splitinfo.c

splitinfo:   allen.h allenfop.h allenio.h allenop.o allenfop.o allenio.o splitinfo.o
	$(CC)  splitinfo.o allenio.o allenop.o allenfop.o -o splitinfo

clean:
	-rm -f solve
	-rm -f gencsp
	-rm -f prop
	-rm -f gen3cnfset
	-rm -f cover
	-rm -f genall
	-rm -f splitinfo
	-rm -f *.o
	-rm -f *~
	-rm -f #*#
	-rm -f core
