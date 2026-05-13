/* generate det of all nontrivial relations */

#include "allen.h"
#include "allenio.h"

int main()
{
  int i;
  char relstr[100];

  for (i=1; i<MAXSET; i++) {
    sprrel(relstr,i);
    printf("%s\n",relstr);
  }
  printf(".\n");
}
