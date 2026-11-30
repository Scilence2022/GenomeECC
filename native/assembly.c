#include "genome_ecc.h"

#include <stdlib.h>
#include <string.h>

typedef struct {
    uint64_t key;
    uint32_t count;
} Kmer;

struct Graph {
    Kmer *table;
    size_t capacity, used;
    size_t k, max_paths;
    uint32_t min_coverage;
    uint64_t mask, reverse_top[4];
};

static size_t kmer_slot(const Kmer *table, size_t capacity, uint64_t key)
{
    uint64_t hash = key;
    hash = (hash ^ (hash >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    hash = (hash ^ (hash >> 27)) * UINT64_C(0x94d049bb133111eb);
    hash ^= hash >> 31;
    size_t slot = (size_t)hash & (capacity - 1);
    while (table[slot].count && table[slot].key != key)
        slot = (slot + 1) & (capacity - 1);
    return slot;
}

Graph *new_graph(size_t k, size_t min_coverage, size_t max_paths)
{
    if (!k || k > 32)
        fail("k-mer size must be in 1..32");
    Graph *graph = allocate_zero(1, sizeof(*graph));
    graph->k = k;
    graph->min_coverage = (uint32_t)min_coverage;
    graph->max_paths = max_paths;
    graph->mask = UINT64_MAX >> (64 - 2 * k);
    for (unsigned code = 0; code < 4; ++code)
        graph->reverse_top[code] = (uint64_t)(3 - code) << (2 * (k - 1));
    graph->capacity = 1024;
    graph->table = allocate_zero(graph->capacity, sizeof(*graph->table));
    return graph;
}

static void grow_graph(Graph *graph)
{
    if (graph->capacity > SIZE_MAX / 2)
        fail("too many distinct k-mers");
    size_t capacity = graph->capacity * 2;
    Kmer *table = allocate_zero(capacity, sizeof(*table));
    for (size_t i = 0; i < graph->capacity; ++i) {
        Kmer entry = graph->table[i];
        if (entry.count)
            table[kmer_slot(table, capacity, entry.key)] = entry;
    }
    free(graph->table);
    graph->table = table;
    graph->capacity = capacity;
}

static void add_kmer(Graph *graph, uint64_t key)
{
    size_t slot = kmer_slot(graph->table, graph->capacity, key);
    if (!graph->table[slot].count) {
        graph->table[slot].key = key;
        graph->table[slot].count = 1;
        if (++graph->used >= graph->capacity - graph->capacity / 4)
            grow_graph(graph);
    } else if (graph->table[slot].count < UINT32_MAX) {
        ++graph->table[slot].count;
    }
}

typedef struct {
    uint64_t forward, reverse;
    size_t valid;
} Rolling;

static uint64_t push_base(const Graph *graph, Rolling *rolling, unsigned code)
{
    rolling->forward = ((rolling->forward << 2) | code) & graph->mask;
    rolling->reverse = (rolling->reverse >> 2) | graph->reverse_top[code];
    return rolling->forward < rolling->reverse ? rolling->forward : rolling->reverse;
}

static void count_bases(Graph *graph, Rolling *rolling, const Buffer *line)
{
    for (size_t i = 0; i < line->len; ++i) {
        int code = base_code(line->data[i]);
        if (code < 0) {
            *rolling = (Rolling){0};
            continue;
        }
        uint64_t key = push_base(graph, rolling, (unsigned)code);
        if (rolling->valid < graph->k)
            ++rolling->valid;
        if (rolling->valid == graph->k)
            add_kmer(graph, key);
    }
}

static void count_fasta(Graph *graph, Input *input, Buffer *line, const char *path)
{
    Rolling rolling = {0};
    bool has_bases = false;
    while (read_line(input, line)) {
        if (line->data[0] == '>') {
            if (!has_bases)
                fail("%s: empty FASTA read", path);
            rolling = (Rolling){0};
            has_bases = false;
        } else if (line->len) {
            count_bases(graph, &rolling, line);
            has_bases = true;
        }
    }
    if (!has_bases)
        fail("%s: empty FASTA read", path);
}

static void count_fastq(Graph *graph, Input *input, Buffer *line, const char *path)
{
    size_t record = 0;
    do {
        ++record;
        if (line->data[0] != '@')
            fail("%s: FASTQ record %zu: missing @ header", path, record);
        size_t bases = 0;
        Rolling rolling = {0};
        bool got_line;
        while ((got_line = read_line(input, line)) && line->data[0] != '+') {
            count_bases(graph, &rolling, line);
            if (line->len > SIZE_MAX - bases)
                fail("%s: FASTQ record %zu is too long", path, record);
            bases += line->len;
        }
        if (!got_line || !bases)
            fail("%s: FASTQ record %zu: missing sequence or + separator", path, record);
        while (bases) {
            if (!read_line(input, line) || line->len > bases)
                fail("%s: FASTQ record %zu: quality length differs from sequence", path, record);
            bases -= line->len;
        }
    } while (read_line(input, line));
}

void count_reads(Graph *graph, const char *path)
{
    Input *input = open_input(path);
    Buffer line = {0};
    while (read_line(input, &line) && !line.len) {
    }
    if (!line.len)
        fail("%s: no reads", path);
    if (line.data[0] == '>')
        count_fasta(graph, input, &line, path);
    else if (line.data[0] == '@')
        count_fastq(graph, input, &line, path);
    else
        fail("%s: expected FASTA or FASTQ reads", path);
    free(line.data);
    close_input(input);
}

void free_graph(Graph *graph)
{
    if (graph) {
        free(graph->table);
        free(graph);
    }
}

static uint32_t coverage(const Graph *graph, uint64_t key)
{
    return graph->table[kmer_slot(graph->table, graph->capacity, key)].count;
}

typedef struct {
    char *data;
    size_t capacity, count;
} PathList;

typedef struct {
    PathList current, next;
    size_t length, stride;
} Search;

static char *add_path(PathList *list, size_t stride, size_t limit)
{
    if (list->count == list->capacity) {
        size_t extra = min_size(list->capacity / 2 + 1, limit - list->capacity);
        list->capacity += extra;
        list->data = resize(list->data, list->capacity, stride);
    }
    return list->data + list->count++ * stride;
}

static void set_seed(Search *search, const char *anchor, size_t length)
{
    search->current.count = 0;
    search->length = length;
    memcpy(add_path(&search->current, search->stride, 1), anchor, length + 1);
}

static bool repeated_kmer(const char *path, const char *kmer)
{
    for (size_t i = 0; i < 4; ++i) {
        const char *match = strstr(path, kmer);
        if (!match)
            return false;
        path = match + 1;
    }
    return true;
}

static void extend_paths(Search *search, const Graph *graph, size_t target)
{
    if (search->length < graph->k && search->length < target) {
        search->current.count = 0;
        return;
    }
    while (search->length < target && search->current.count) {
        search->next.count = 0;
        for (size_t p = 0; p < search->current.count; ++p) {
            const char *path = search->current.data + p * search->stride;
            const char *suffix = path + search->length - graph->k;
            Rolling current = {0};
            uint64_t key = 0;
            for (size_t i = 0; i < graph->k; ++i)
                key = push_base(graph, &current, (unsigned)base_code((unsigned char)suffix[i]));
            uint64_t cov = coverage(graph, key);
            char kmer[33];
            memcpy(kmer, suffix + 1, graph->k - 1);
            kmer[graph->k] = '\0';
            for (unsigned code = 0; code < 4; ++code) {
                Rolling next = current;
                uint64_t next_cov = coverage(graph, push_base(graph, &next, code));
                if (next_cov < graph->min_coverage || (cov && (cov > 20 * next_cov || next_cov > 20 * cov)))
                    continue;
                kmer[graph->k - 1] = "ACGT"[code];
                if (repeated_kmer(path, kmer))
                    continue;
                if (search->next.count == graph->max_paths) {
                    search->current.count = 0;
                    return;
                }
                char *out = add_path(&search->next, search->stride, graph->max_paths);
                memcpy(out, path, search->length);
                out[search->length] = "ACGT"[code];
                out[search->length + 1] = '\0';
            }
        }
        PathList previous = search->current;
        search->current = search->next;
        search->next = previous;
        ++search->length;
    }
}

static void reverse_complement(char *dest, const char *source, size_t length)
{
    for (size_t i = 0; i < length; ++i)
        dest[i] = "TGCA"[base_code((unsigned char)source[length - 1 - i])];
}

static void filter_paths(Search *search, const Group *group, size_t block, size_t offset,
                         bool reverse)
{
    size_t length = block_length(group, block);
    uint16_t crc = block_checksum(group, block);
    size_t width = group->geometry.block / 4;
    size_t kept = 0;
    for (size_t i = 0; i < search->current.count; ++i) {
        char *path = search->current.data + i * search->stride;
        const char *bases = path + offset;
        char oriented[MAX_BLOCK_BASES];
        if (reverse) {
            reverse_complement(oriented, bases, length);
            bases = oriented;
        }
        unsigned char packed[MAX_BLOCK_BASES / 4];
        pack_bases(packed, bases, length, width);
        if (crc_value(packed, width, group->geometry.crc) == crc) {
            if (kept != i)
                memcpy(search->current.data + kept * search->stride, path, search->length + 1);
            ++kept;
        }
    }
    search->current.count = kept;
}

static size_t seed_anchor(char *seed, const Group *group, size_t chunk, bool reverse)
{
    size_t remaining = group->length - chunk * group->geometry.chunk * group->geometry.block;
    size_t length = min_size(remaining, group->geometry.anchor * 4);
    char decoded[MAX_ANCHOR_BASES];
    unpack_bases(decoded, chunk_anchor(group, chunk), length);
    if (reverse)
        reverse_complement(seed, decoded, length);
    else
        memcpy(seed, decoded, length);
    seed[length] = '\0';
    return length;
}

static void assemble_chunk(const Graph *graph, const Group *group, size_t chunk,
                           const Group *following, size_t next_chunk, Search *search,
                           char **candidates)
{
    Geometry g = group->geometry;
    size_t first = chunk * g.chunk;
    size_t count = min_size(g.chunk, group->blocks - first);
    size_t bases = min_size(count * g.block, group->length - first * g.block);
    char seed[MAX_ANCHOR_BASES + 1];
    size_t seed_length = seed_anchor(seed, group, chunk, false);
    set_seed(search, seed, seed_length);
    size_t prefix = 0;
    for (size_t i = 0; i < count; ++i) {
        size_t length = block_length(group, first + i);
        extend_paths(search, graph, i * g.block + length);
        filter_paths(search, group, first + i, i * g.block, false);
        if (!search->current.count)
            break;
        if (search->current.count == 1) {
            for (; prefix <= i; ++prefix)
                candidates[prefix] = copy_string(search->current.data + prefix * g.block,
                                                 block_length(group, first + prefix));
        }
    }
    if (!following || prefix == count)
        return;
    seed_length = seed_anchor(seed, following, next_chunk, true);
    set_seed(search, seed, seed_length);
    size_t confirmed = count;
    for (size_t end = count; end > prefix; --end) {
        size_t i = end - 1;
        size_t offset = seed_length + bases - (i * g.block + block_length(group, first + i));
        extend_paths(search, graph, seed_length + bases - i * g.block);
        filter_paths(search, group, first + i, offset, true);
        if (!search->current.count)
            break;
        if (search->current.count == 1) {
            while (confirmed > i) {
                size_t j = --confirmed;
                size_t length = block_length(group, first + j);
                size_t at = seed_length + bases - (j * g.block + length);
                char *candidate = resize(NULL, length + 1, 1);
                reverse_complement(candidate, search->current.data + at, length);
                candidate[length] = '\0';
                candidates[j] = candidate;
            }
        }
    }
}

void assemble_record(const Graph *graph, const Record *record, char **candidates)
{
    Geometry g = record->groups[0].geometry;
    Search search = {.stride = g.chunk * g.block + MAX_ANCHOR_BASES + 1};
    size_t offset = 0;
    for (size_t i = 0; i < record->group_count; ++i) {
        const Group *group = &record->groups[i];
        size_t count = ceil_div(group->blocks, g.chunk);
        for (size_t chunk = 0; chunk < count; ++chunk) {
            const Group *following = NULL;
            size_t next_chunk = 0;
            if (chunk + 1 < count) {
                following = group;
                next_chunk = chunk + 1;
            } else if (i + 1 < record->group_count) {
                following = &record->groups[i + 1];
            } else if (record->topology == CIRCULAR) {
                following = &record->groups[0];
            }
            assemble_chunk(graph, group, chunk, following, next_chunk, &search, candidates + offset);
            offset += min_size(g.chunk, group->blocks - chunk * g.chunk);
        }
    }
    free(search.current.data);
    free(search.next.data);
}
