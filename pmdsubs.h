
double pmd_half(READ *readpt, char *polys,  char *cpgs, int *****htab)  ;
double pmd_pontus(READ *readpt, int udgtype, int pmdoff)  ;
double pmd_nick(READ *readpt, HISTINFO **histinfo, HISTS ***bighistlist, char *polys, char *cpgs, int *****htab) ;
double pmd_nick25(READ *readpt, HISTINFO **histinfo, HISTS ***bighistlist, char *polys, char *cpgs, int *****htab) ;
double pmd_nick26(READ *readpt, HISTINFO **histinfo, HISTS ***bighistlist, char *polys, char *cpgs, int *****htab, double pmdflat) ;

int setudgtype(char *mode) ;       
void clearpmdhist(int npops) ;
void destroypmdhist() ;
void addpmdhist(int ipop, double y) ;
void printpmdhist()  ;
int emsetup(double *pdamval, double ******pee, double ******pdd, HISTINFO **histinfo, int numrgcats, int emiter) ;
double emdamage(double *pdamval, double *****pee, double *****pdd, 
  HISTINFO **histinfo, HISTS ***bighistlist, int *****htab, int numrgcats)  ;
void emcreatepars(double *pdamvals, double *****eex, double *****ddx, 
 HISTINFO **histinfo, HISTS ***bighistlist, int *****htab, int numrgcats, int xtype, double pzflat)  ;
double drfest(double *cprob, double *baseprob, int rcat, double *cscore) ;



