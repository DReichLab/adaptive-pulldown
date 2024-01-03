#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <stdbool.h>

ssize_t parse_cigar(char *in, uint32_t **a_cigar, char **cigar_ops, size_t *a_mem);
int parse_cigar_string(char *in, uint32_t *a_cigar, char* ops_cigar, uint32_t n_cigar);
void process_read_with_cigar(char **outseq, char **outqual, char *seq, char *qual, char *cigar_string);
bool consumes_reference(const char op);
bool consumes_query(const char op);
int expected_read_length(const uint32_t *cigar_lengths,const char* cigar_ops, const uint32_t n_ops);


