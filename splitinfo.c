/* takes an an argument a cover file, reads from standard
   input a sequence of CSPs and computes the average branching
   factor:
     splitinfo coverfile
*/
#include "allen.h"
#include "allenio.h"

const char *usagestring = "\nsplitinfo <coverfile> read CSPs from standard input and compute split\n"
  "factor (for non-universal relations)\n";

RELTYPE splitinfo[MAXSET][14];
int ccountall;
int ccount[13];

void usage()
{
  fprintf(stderr,"%s\n",usagestring);
  exit(1);
}

void readsplitfile(char *s)
{
  int i,j,inp;
  FILE *splitfile;

  if ((splitfile = fopen(s,"r")) == NULL) {
    fprintf(stderr, "Relation-cover file '%s' not found\n",s);
    exit(1);
  }
  for (i=0;i<MAXSET;i++) 
    for (j=0; j<14; j++) {
      if (fscanf(splitfile,"%d",&inp) != 1) {
	fprintf(stderr, "Format error in relation-cover file '%s'\n",s);
	exit(1);
      } else {
	splitinfo[i][j] = inp;
      }
    }
  if ((fscanf(splitfile,"%d",&inp) == 1) || (!feof(splitfile))) {
	fprintf(stderr, "No eof in relation-cover file '%s'\n",s);
      	exit(1);
      }
}



void printstat()
{
  fprintf(stdout,"Coverage:\n");
  fprintf(stdout,"  1: %4d\n  2: %4d\n  3: %4d\n  4: %4d\n  5: %4d\n  6: %4d\n  7: %4d\n  8: %4d\n  9: %4d\n 10: %4d\n 11: %4d\n 12: %4d\n 13: %4d\n",
	  ccount[0],ccount[1],ccount[2],ccount[3],ccount[4],
	  ccount[5],ccount[6],ccount[7],ccount[8],ccount[9],
	  ccount[10],ccount[11],ccount[12]);
  fprintf(stdout,"  average branching: %8.3f\n",((double)(ccount[0]*1+
							   ccount[1]*2+
							   ccount[2]*3+
							   ccount[3]*4+
							   ccount[4]*5+
							   ccount[5]*6+
							   ccount[6]*7+
							   ccount[7]*8+
							   ccount[8]*9+
							   ccount[9]*10+
							   ccount[10]*11+
							   ccount[11]*12+
							   ccount[12]*13)/
						  (double)ccountall));
}

int main(int argc, char **argv)
{
  int i,j,maxnode;
  RELTYPE r;
  static char csptype[100];
  static RELTYPE csp[MAXCSP][MAXCSP];

  if (argc != 2) usage();
  readsplitfile(argv[1]);
  ccountall = 0;
  for (i=0; i<13; i++) ccount[i] = 0;
  while (parsecsp(stdin, MAXCSP-1, &maxnode, csptype, csp) == 1) {
    for (i=0; i<=maxnode; i++)
      for (j=i+1; j<= maxnode; j++) {
	if ((r=csp[i][j]) != DALL) {
	  ccount[splitinfo[r][0]-1]++;
	  ccountall++;
	}
      }
  }
  printstat();
}
