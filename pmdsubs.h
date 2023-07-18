
double pmd_half(READ *readpt, char *polys,  char *cpgs)  ;
double pmd_pontus(READ *readpt, int udgtype, int pmdoff)  ;
double pmd_nick(READ *readpt, HISTINFO **histinfo, HISTS ***bighistlist, char *polys, char *cpgs) ;
int setudgtype(char *mode) ;       
void clearpmdhist(int npops) ;
void destroypmdhist() ;
void addpmdhist(int ipop, double y) ;
void printpmdhist()  ;

