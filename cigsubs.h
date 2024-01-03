#include "nicksam.h" 

int cig2pos(int *pos, char *cig)  ;  
void applycig(char *outs, char *ins, int *pos, int zlen, char miss) ;
int checkcigar(char *cigar) ;
void fixindelsq(READ *rpt, READ *rptx) ;  
int isindel(char *cigar) ;

