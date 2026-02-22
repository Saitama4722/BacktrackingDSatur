EXEC=BacktrackingDSatur
EXEC_STATUS=BacktrackingDSaturStatus

HEADS=bktdsat.h bktdsat_status.h colorrtns.h graph.h maxclique.h mysys.h

OBJ=bkdmain.o bktdsat.o colorrtns.o graph.o maxclique.o
OBJ_STATUS=bkdmain_status.o bktdsat_status.o colorrtns.o graph.o maxclique.o

CPP=mpicxx
OPTS=-std=c++17 -O3 -Wall -Wextra -Wpedantic ${GFLAGS}

all: ${EXEC} ${EXEC_STATUS}

${EXEC}: ${OBJ}
	${CPP} ${OPTS} -o $@ ${OBJ}

${EXEC_STATUS}: ${OBJ_STATUS}
	${CPP} ${OPTS} -o $@ ${OBJ_STATUS}

bkdmain_status.o: bkdmain_status.cpp ${HEADS}
	${CPP} ${OPTS} -c -o $@ bkdmain_status.cpp

bktdsat_status.o: bktdsat_status.cpp ${HEADS}
	${CPP} ${OPTS} -c -o $@ bktdsat_status.cpp

%.o: %.cpp ${HEADS}
	${CPP} ${OPTS} -c -o $@ $<

clean:
	rm -f ${OBJ} ${OBJ_STATUS} ${EXEC} ${EXEC_STATUS}