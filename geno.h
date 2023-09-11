#ifndef GENO_PACKING_H
#define GENO_PACKING_H

#include <stdbool.h>

#define GENO_HEADER_SIZE 48

typedef struct{
	long byte_index; // offset to find byte
	int bit_shift; // bits needed to shift [0, 2, 4, 6]
} bit_array_position;


typedef struct genotype_matrix_t genotype_matrix; // forward declaration to enable function pointer
/*
 *
 */
typedef struct genotype_matrix_t{
	// normal has SNP rows and sample columns
	// transpose has sample rows and SNP columns
	bool transpose;
	int num_rows;
	int num_columns;
	int row_size_bytes; // to keep rows byte-aligned

	void (*get_position)(const genotype_matrix*, int sample, int snp, bit_array_position *);

	int individual_file_hash;
	int snp_file_hash;

	char *memory_map_start;
	long memory_map_length;

	unsigned char *genotypes;
} genotype_matrix;

void genotype_matrix_initialize(genotype_matrix *this);
void genotype_matrix_allocate(genotype_matrix *this, int num_samples, int num_snps, bool transpose);
void genotype_matrix_destructor(genotype_matrix *this);

void genotype_matrix_header(const genotype_matrix *this, bool transpose, char *dest);
int genotype_matrix_write_packed_file(const genotype_matrix *this, const char *filename, bool transpose);

//
void row_position(int offset, bit_array_position *position);
void normal_position(const genotype_matrix *this, int sample, int snp, bit_array_position *position);
void transpose_position(const genotype_matrix *this, int sample, int snp, bit_array_position *position);

int genotype_matrix_read_file(genotype_matrix *this, const char * const genotype_filename, int flags, const int *individual_file_hash, const int *snp_file_hash);

long genotype_matrix_byte_size(const genotype_matrix *this);
int genotype_matrix_num_snps(const genotype_matrix *this);
int genotype_matrix_num_samples(const genotype_matrix *this);

char genotype_matrix_get_genotype_internal(const genotype_matrix *this, const bit_array_position *position);
char genotype_matrix_get_genotype(const genotype_matrix *this, int sample, int snp);

void array_set_genotype(unsigned char *genotypes, int offset, char value);
/**
 *
 */
void genotype_matrix_set_genotype(genotype_matrix *this, int sample, int snp, char value);

#endif
