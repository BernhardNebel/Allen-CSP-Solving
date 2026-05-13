#define QMAX 128

extern RELTYPE llqtab[QMAX][QMAX];
extern RELTYPE lhqtab[QMAX][QMAX];
extern RELTYPE hlqtab[QMAX][QMAX];
extern RELTYPE hhqtab[QMAX][QMAX];
extern RELTYPE invtab[MAXSET];
extern int valtab[MAXSET];

extern void initfop();

#define FINV(r) 	(invtab[r])

#define FCOMP(r1,r2)	((llqtab[r1&(QMAX-1)][r2&(QMAX-1)])| \
			 (lhqtab[r1&(QMAX-1)][r2>>7])| \
			 (hlqtab[r1>>7][r2&(QMAX-1)])| \
			 (hhqtab[r1>>7][r2>>7]))

#define FVAL(r)         (valtab[r])
