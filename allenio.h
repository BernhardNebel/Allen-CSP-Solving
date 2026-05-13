#include <stdio.h>

extern char *sprrel(char *s, RELTYPE r);
extern char *sprcons(char *s, RELTYPE r, int node1, int node2);
extern void printcsp(FILE *outfile, int maxnodeid, char *typeid, 
		     RELTYPE csp[MAXCSP][MAXCSP]); 
extern int parsecons(char *line, RELTYPE *r, int *node1, int *node2);
extern int parserel(char *line, RELTYPE *r);
extern int parsecsp(FILE *infile, int limit, int *maxnodeid, char *typeid,
		     RELTYPE csp[MAXCSP][MAXCSP]);
extern int parsealg(FILE *infile, char alg[MAXSET]);

