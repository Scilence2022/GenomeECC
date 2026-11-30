#include "genome_ecc.h"

#include <errno.h>
#include <openssl/evp.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

struct Input {
    gzFile file;
    const char *path;
    unsigned char bytes[65536];
    size_t at, end;
};

static char *pending_output;

_Noreturn void fail(const char *format, ...)
{
    va_list args;
    va_start(args, format);
    fputs("error: ", stderr);
    vfprintf(stderr, format, args);
    fputc('\n', stderr);
    va_end(args);
    if (pending_output)
        unlink(pending_output);
    exit(EXIT_FAILURE);
}

void *resize(void *data, size_t count, size_t width)
{
    if (count > SIZE_MAX / width)
        fail("allocation size overflow");
    void *result = realloc(data, count ? count * width : 1);
    if (!result)
        fail("out of memory");
    return result;
}

void *allocate_zero(size_t count, size_t width)
{
    if (count > SIZE_MAX / width)
        fail("allocation size overflow");
    void *result = calloc(count ? count : 1, width);
    if (!result)
        fail("out of memory");
    return result;
}

void reserve(Buffer *buffer, size_t extra)
{
    if (extra > SIZE_MAX - buffer->len)
        fail("buffer size overflow");
    size_t needed = buffer->len + extra;
    if (needed > buffer->capacity) {
        size_t capacity = buffer->capacity ? buffer->capacity : 256;
        while (capacity < needed)
            capacity = capacity <= SIZE_MAX / 2 ? capacity * 2 : needed;
        buffer->data = resize(buffer->data, capacity, 1);
        buffer->capacity = capacity;
    }
}

void append(Buffer *buffer, const void *data, size_t length)
{
    if (length) {
        reserve(buffer, length);
        memcpy(buffer->data + buffer->len, data, length);
        buffer->len += length;
    }
}

void put_byte(Buffer *buffer, unsigned char byte)
{
    append(buffer, &byte, 1);
}

size_t min_size(size_t a, size_t b)
{
    return a < b ? a : b;
}

size_t ceil_div(size_t n, size_t d)
{
    return n / d + (n % d != 0);
}

char *copy_string(const char *value, size_t length)
{
    if (length == SIZE_MAX)
        fail("string is too long");
    char *copy = resize(NULL, length + 1, 1);
    memcpy(copy, value, length);
    copy[length] = '\0';
    return copy;
}

uint32_t next_utf8(const char **cursor)
{
    const unsigned char *p = (const unsigned char *)*cursor;
    uint32_t code = *p++;
    *cursor = (const char *)p;
    if (code < 128)
        return code;
    unsigned extra;
    uint32_t minimum;
    if (code >= 0xc2 && code <= 0xdf) {
        extra = 1;
        minimum = 0x80;
        code &= 0x1f;
    } else if (code >= 0xe0 && code <= 0xef) {
        extra = 2;
        minimum = 0x800;
        code &= 0x0f;
    } else if (code >= 0xf0 && code <= 0xf4) {
        extra = 3;
        minimum = 0x10000;
        code &= 0x07;
    } else {
        return UINT32_MAX;
    }
    for (unsigned i = 0; i < extra; ++i) {
        if ((*p & 0xc0) != 0x80)
            return UINT32_MAX;
        code = (code << 6) | (*p++ & 0x3f);
    }
    *cursor = (const char *)p;
    if (code < minimum || code > 0x10ffff || (code >= 0xd800 && code <= 0xdfff))
        return UINT32_MAX;
    return code;
}

bool valid_utf8(const char *s)
{
    while (*s)
        if (next_utf8(&s) == UINT32_MAX)
            return false;
    return true;
}

static bool space(uint32_t code)
{
    return (code >= 9 && code <= 13) || (code >= 0x1c && code <= 0x20) ||
           code == 0x85 || code == 0xa0 || code == 0x1680 ||
           (code >= 0x2000 && code <= 0x200a) || code == 0x2028 || code == 0x2029 ||
           code == 0x202f || code == 0x205f || code == 0x3000;
}

const char *skip_spaces(const char *s)
{
    while (*s) {
        const char *next = s;
        if (!space(next_utf8(&next)))
            break;
        s = next;
    }
    return s;
}

static const char *token_end(const char *s)
{
    while (*s) {
        const char *next = s;
        if (space(next_utf8(&next)))
            break;
        s = next;
    }
    return s;
}

char *extract_id(const char *title)
{
    while (*title == '>')
        ++title;
    const char *first = skip_spaces(title);
    const char *end = token_end(first);
    for (const char *p = first; p < end; ++p) {
        if (*p == '|') {
            const char *next = memchr(p + 1, '|', (size_t)(end - p - 1));
            if (!next)
                break;
            if (next > p + 1)
                return copy_string(p + 1, (size_t)(next - p - 1));
        }
    }
    return copy_string(first, (size_t)(end - first));
}

static int ascii_lower(unsigned char ch)
{
    return ch >= 'A' && ch <= 'Z' ? ch + ('a' - 'A') : ch;
}

static bool starts_word(const char *text, const char *word)
{
    while (*word)
        if (ascii_lower((unsigned char)*text++) != *word++)
            return false;
    return true;
}

static bool word_char(unsigned char ch)
{
    return ch >= 128 || (ch >= '0' && ch <= '9') ||
           (ascii_lower(ch) >= 'a' && ascii_lower(ch) <= 'z') || ch == '_';
}

static unsigned topology_word(const char *text, bool include_hyphen)
{
    if (starts_word(text, "linear") && !word_char((unsigned char)text[6]) &&
        (!include_hyphen || text[6] != '-'))
        return LINEAR;
    if (starts_word(text, "circular") && !word_char((unsigned char)text[8]) &&
        (!include_hyphen || text[8] != '-'))
        return CIRCULAR;
    return UNKNOWN;
}

static Topology extract_topology(const char *title)
{
    const char *description = skip_spaces(token_end(title));
    unsigned implicit = 0, explicit = 0;
    for (const char *p = description; *p; ++p) {
        if (p > description && word_char((unsigned char)p[-1]))
            continue;
        if (starts_word(p, "topology")) {
            const char *equal = skip_spaces(p + 8);
            if (*equal == '=')
                explicit |= topology_word(skip_spaces(equal + 1), false);
        }
        if (p > description && p[-1] == '-')
            continue;
        if (starts_word(p, "non") && (p[3] == '-' || p[3] == ' ') &&
            topology_word(p + 4, false) == CIRCULAR) {
            if (p[12] != '-')
                implicit |= LINEAR;
            p += 11;
            continue;
        }
        implicit |= topology_word(p, true);
    }
    unsigned result = explicit ? explicit : implicit;
    return result == LINEAR || result == CIRCULAR ? (Topology)result : UNKNOWN;
}

const char *topology_name(Topology topology)
{
    if (topology == LINEAR)
        return "linear";
    if (topology == CIRCULAR)
        return "circular";
    return "unknown";
}

int base_code(unsigned char base)
{
    switch (base) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return -1;
    }
}

void pack_bases(unsigned char *packed, const char *sequence, size_t length, size_t width)
{
    memset(packed, 0, width);
    for (size_t i = 0; i < length; ++i) {
        int code = base_code((unsigned char)sequence[i]);
        if (code < 0)
            fail("unsupported nucleotide in block at base %zu", i + 1);
        packed[i / 4] |= (unsigned char)((unsigned)code << (6 - 2 * (i % 4)));
    }
}

void unpack_bases(char *sequence, const unsigned char *packed, size_t length)
{
    for (size_t i = 0; i < length; ++i)
        sequence[i] = "ACGT"[(packed[i / 4] >> (6 - 2 * (i % 4))) & 3];
}

void sha256_bytes(unsigned char result[32], const void *data, size_t length)
{
    if (!EVP_Digest(data, length, result, NULL, EVP_sha256(), NULL))
        fail("cannot compute SHA-256");
}

Buffer read_file(const char *path)
{
    FILE *file = fopen(path, "rb");
    if (!file)
        fail("%s: %s", path, strerror(errno));
    Buffer buffer = {0};
    size_t count;
    do {
        reserve(&buffer, 65536);
        count = fread(buffer.data + buffer.len, 1, 65536, file);
        buffer.len += count;
    } while (count == 65536);
    if (ferror(file) || fclose(file) != 0)
        fail("%s: cannot read file", path);
    return buffer;
}

Input *open_input(const char *path)
{
    Input *input = allocate_zero(1, sizeof(*input));
    input->path = path;
    input->file = gzopen(path, "rb");
    if (!input->file)
        fail("%s: %s", path, strerror(errno));
    return input;
}

bool read_line(Input *input, Buffer *line)
{
    line->len = 0;
    while (true) {
        if (input->at == input->end) {
            int got = gzread(input->file, input->bytes, sizeof(input->bytes));
            if (got < 0) {
                int code;
                fail("%s: %s", input->path, gzerror(input->file, &code));
            }
            input->at = 0;
            input->end = (size_t)got;
            if (got == 0) {
                if (!line->len)
                    return false;
                break;
            }
        }
        const unsigned char *start = input->bytes + input->at;
        const unsigned char *newline = memchr(start, '\n', input->end - input->at);
        size_t count = newline ? (size_t)(newline - start) : input->end - input->at;
        if (memchr(start, '\0', count))
            fail("%s: unexpected NUL byte", input->path);
        append(line, start, count);
        input->at += count + (newline != NULL);
        if (newline)
            break;
    }
    if (line->len && line->data[line->len - 1] == '\r')
        --line->len;
    reserve(line, 1);
    line->data[line->len] = '\0';
    return true;
}

void close_input(Input *input)
{
    if (gzclose(input->file) != Z_OK)
        fail("%s: cannot finish reading input", input->path);
    free(input);
}

Record *add_record(Records *records)
{
    if (records->count == records->capacity) {
        size_t added = records->capacity / 2 + 8;
        if (added > SIZE_MAX - records->capacity)
            fail("too many records");
        records->capacity += added;
        records->records = resize(records->records, records->capacity, sizeof(Record));
    }
    Record *record = &records->records[records->count++];
    *record = (Record){0};
    return record;
}

Record *find_record(const Records *records, const char *id)
{
    for (size_t i = 0; i < records->count; ++i)
        if (strcmp(records->records[i].id, id) == 0)
            return &records->records[i];
    return NULL;
}

void free_records(Records *records)
{
    for (size_t i = 0; i < records->count; ++i) {
        Record *record = &records->records[i];
        free(record->id);
        free(record->title);
        free(record->sequence.data);
        free(record->groups);
    }
    free(records->records);
}

static char *trim(char *value)
{
    char *start = (char *)skip_spaces(value);
    char *end = start;
    const char *cursor = start;
    while (*cursor) {
        if (!space(next_utf8(&cursor)))
            end = (char *)cursor;
    }
    *end = '\0';
    return start;
}

Records read_fasta(const char *path)
{
    Input *input = open_input(path);
    Buffer line = {0};
    Records records = {0};
    Record *record = NULL;
    size_t number = 0;
    while (read_line(input, &line)) {
        ++number;
        char *text = trim((char *)line.data);
        if (!*text)
            continue;
        if (*text == '>') {
            if (record && !record->sequence.len)
                fail("%s:%zu: empty FASTA record %s", path, number, record->id);
            char *title = trim(text + 1);
            if (!valid_utf8(title) || strchr(title, '\r'))
                fail("%s:%zu: invalid FASTA title", path, number);
            char *id = extract_id(title);
            if (!*id || find_record(&records, id))
                fail("%s:%zu: missing or duplicate FASTA identifier %s", path, number, id);
            record = add_record(&records);
            record->id = id;
            record->title = copy_string(title, strlen(title));
            record->topology = extract_topology(title);
            continue;
        }
        if (!record)
            fail("%s:%zu: sequence before first FASTA header", path, number);
        size_t length = strlen(text);
        reserve(&record->sequence, length);
        for (size_t i = 0; i < length; ++i) {
            int code = base_code((unsigned char)text[i]);
            if (code < 0)
                fail("%s:%zu: record %s, base %zu: expected A/C/G/T",
                     path, number, record->id, record->sequence.len + i + 1);
            record->sequence.data[record->sequence.len + i] = (unsigned char)"ACGT"[code];
        }
        record->sequence.len += length;
    }
    close_input(input);
    free(line.data);
    if (!record)
        fail("%s: no FASTA records", path);
    if (!record->sequence.len)
        fail("%s: empty FASTA record %s", path, record->id);
    return records;
}

void check_output(const char *output, const char *input)
{
    struct stat source, target;
    if (strcmp(output, input) == 0 ||
        (stat(input, &source) == 0 && stat(output, &target) == 0 &&
         source.st_dev == target.st_dev && source.st_ino == target.st_ino))
        fail("output must differ from the input files");
}

FILE *open_output(const char *path)
{
    size_t size = strlen(path) + sizeof(".tmp.XXXXXX");
    char *temporary = resize(NULL, size, 1);
    snprintf(temporary, size, "%s.tmp.XXXXXX", path);
    int descriptor = mkstemp(temporary);
    if (descriptor < 0)
        fail("%s: %s", path, strerror(errno));
    pending_output = temporary;
    FILE *file = fdopen(descriptor, "wb");
    if (!file)
        fail("%s: %s", path, strerror(errno));
    return file;
}

void publish_output(FILE *file, const char *path)
{
    if (fflush(file) != 0 || fsync(fileno(file)) != 0 || fclose(file) != 0 ||
        rename(pending_output, path) != 0)
        fail("%s: %s", path, strerror(errno));
    free(pending_output);
    pending_output = NULL;
}

void write_file(const char *path, const Buffer *buffer)
{
    FILE *file = open_output(path);
    if (fwrite(buffer->data, 1, buffer->len, file) != buffer->len)
        fail("%s: cannot write archive", path);
    publish_output(file, path);
}

void write_fasta(FILE *file, const char *title, const Buffer *sequence)
{
    if (fprintf(file, ">%s\n", title) < 0)
        fail("cannot write FASTA header");
    for (size_t start = 0; start < sequence->len;) {
        size_t length = min_size(80, sequence->len - start);
        if (fwrite(sequence->data + start, 1, length, file) != length || fputc('\n', file) == EOF)
            fail("cannot write FASTA sequence");
        start += length;
    }
}
