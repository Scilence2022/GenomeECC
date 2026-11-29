#ifndef GENOME_ECC_H
#define GENOME_ECC_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

enum { MAX_CODEWORD = 65535, MAX_BLOCK_BASES = 1020, MAX_ANCHOR_BASES = 60 };

typedef struct {
    unsigned char *data;
    size_t len, capacity;
} Buffer;

typedef enum { UNKNOWN, LINEAR, CIRCULAR } Topology;

typedef struct {
    size_t block, chunk, anchor, crc;
} Geometry;

typedef struct {
    Geometry geometry;
    size_t length, blocks, parity_count;
    const unsigned char *payload;
    size_t payload_len;
} Group;

typedef struct {
    char *id, *title;
    Topology topology;
    unsigned char sha[32];
    Buffer sequence;
    Group *groups;
    size_t group_count, length, blocks;
} Record;

typedef struct {
    Record *records;
    size_t count, capacity;
} Records;

typedef enum { AUTO, V2, LEGACY_GENOME, LEGACY_CHROMOSOME } Format;

typedef struct {
    Buffer blob;
    Records records;
    Format format;
} Archive;

typedef struct {
    Geometry geometry;
    double rate;
    size_t group_blocks;
    Format format;
} EncodeOptions;

typedef struct {
    size_t missing, rejected, corrected;
} RecoveryStats;

typedef struct Graph Graph;
typedef struct Input Input;

_Noreturn void fail(const char *format, ...);
void *resize(void *data, size_t count, size_t width);
void *allocate_zero(size_t count, size_t width);
void reserve(Buffer *buffer, size_t extra);
void append(Buffer *buffer, const void *data, size_t length);
void put_byte(Buffer *buffer, unsigned char byte);
size_t min_size(size_t a, size_t b);
size_t ceil_div(size_t n, size_t d);
char *copy_string(const char *value, size_t length);
const char *skip_spaces(const char *s);
uint32_t next_utf8(const char **cursor);
bool valid_utf8(const char *s);
char *extract_id(const char *title);
const char *topology_name(Topology topology);
int base_code(unsigned char base);
void pack_bases(unsigned char *packed, const char *sequence, size_t length, size_t width);
void unpack_bases(char *sequence, const unsigned char *packed, size_t length);
void sha256_bytes(unsigned char result[32], const void *data, size_t length);

Buffer read_file(const char *path);
Input *open_input(const char *path);
bool read_line(Input *input, Buffer *line);
void close_input(Input *input);
Records read_fasta(const char *path);
Record *add_record(Records *records);
Record *find_record(const Records *records, const char *id);
void free_records(Records *records);
void check_output(const char *output, const char *input);
FILE *open_output(const char *path);
void publish_output(FILE *file, const char *path);
void write_file(const char *path, const Buffer *buffer);
void write_fasta(FILE *file, const char *title, const Buffer *sequence);

uint16_t read_be16(const unsigned char *p);
void write_be16(unsigned char *p, uint16_t value);
void rs_encode(const unsigned char *packed, size_t blocks, size_t width,
               size_t parity_count, unsigned char *parity);
bool rs_restore(unsigned char *packed, size_t blocks, size_t width, size_t parity_count,
                const unsigned char *parity, const size_t *erasures, size_t erased,
                size_t *corrected);

const char *format_name(Format format);
bool valid_geometry(Geometry geometry);
size_t block_length(const Group *group, size_t index);
const unsigned char *chunk_anchor(const Group *group, size_t chunk);
uint16_t block_checksum(const Group *group, size_t index);
uint16_t crc_value(const unsigned char *packed, size_t length, size_t width);
Buffer encode_archive(const Records *records, EncodeOptions options);
Archive load_archive(const char *path, Format format);
void free_archive(Archive *archive);
void verify_reference(const Archive *archive, const Records *reference, bool exact);
Buffer restore_record(const Record *record, char *const *candidates, bool has_sha,
                      RecoveryStats *stats);

Graph *new_graph(size_t k, size_t min_coverage, size_t max_paths);
void count_reads(Graph *graph, const char *path);
void assemble_record(const Graph *graph, const Record *record, char **candidates);
void free_graph(Graph *graph);

#endif
