#include <stdio.h>

#include "geno.h"

int main(int argc, char **argv){
	genotype_matrix geno;

	printf("reading %s\n", argv[1]);
	genotype_matrix_initialize(&geno);
	int result = genotype_matrix_read_file_full(&geno, argv[1], 0, NULL, NULL);
	if (result < 0){
		printf("Error %d", result);
		return result;
	}

	genotype_matrix_write_packed_file(&geno, argv[2], !geno.transpose);

	genotype_matrix_destructor(&geno);
	return 0;
}
