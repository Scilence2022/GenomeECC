#include "genome_ecc.h"

#include <json-c/json.h>
#include <math.h>
#include <openssl/evp.h>
#include <stdlib.h>
#include <string.h>

enum { GROUP_HEADER = 25, ENVELOPE_HEADER = 12, METADATA_LIMIT = 16 * 1024 * 1024 };
static const unsigned char magic[] = {'G', 'E', 'C', 'C', 2, '\r', '\n', 0x1a};

uint16_t read_be16(const unsigned char *p)
{
    return (uint16_t)((p[0] << 8) | p[1]);
}

void write_be16(unsigned char *p, uint16_t value)
{
    p[0] = (unsigned char)(value >> 8);
    p[1] = (unsigned char)value;
}

static uint32_t read_be32(const unsigned char *p)
{
    return ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) |
           ((uint32_t)p[2] << 8) | p[3];
}

static void write_be32(unsigned char *p, uint32_t value)
{
    write_be16(p, (uint16_t)(value >> 16));
    write_be16(p + 2, (uint16_t)value);
}

const char *format_name(Format format)
{
    static const char *const names[] = {"auto", "v2", "legacy-genome", "legacy-chromosome"};
    return names[format];
}

bool valid_geometry(Geometry g)
{
    return g.block >= 4 && g.block <= MAX_BLOCK_BASES && g.block % 4 == 0 &&
           g.chunk >= 1 && g.chunk <= 63 && g.anchor <= MAX_ANCHOR_BASES / 4 &&
           g.anchor <= (g.block / 4) * g.chunk && (g.crc == 1 || g.crc == 2);
}

static bool same_geometry(Geometry a, Geometry b)
{
    return a.block == b.block && a.chunk == b.chunk && a.anchor == b.anchor && a.crc == b.crc;
}

static size_t chunk_width(Geometry geometry)
{
    return geometry.anchor + geometry.chunk * geometry.crc;
}

static size_t chunk_bytes(const Group *group)
{
    return ceil_div(group->blocks, group->geometry.chunk) * chunk_width(group->geometry);
}

static size_t column_width(Geometry geometry)
{
    return 2 * ceil_div(geometry.block / 4, 2);
}

static size_t payload_length(const Group *group)
{
    return GROUP_HEADER + chunk_bytes(group) + column_width(group->geometry) * group->parity_count;
}

size_t block_length(const Group *group, size_t index)
{
    return min_size(group->geometry.block, group->length - index * group->geometry.block);
}

const unsigned char *chunk_anchor(const Group *group, size_t chunk)
{
    return group->payload + GROUP_HEADER + chunk * chunk_width(group->geometry);
}

uint16_t block_checksum(const Group *group, size_t index)
{
    Geometry g = group->geometry;
    const unsigned char *code = chunk_anchor(group, index / g.chunk) +
                                g.anchor + (index % g.chunk) * g.crc;
    return g.crc == 1 ? *code : read_be16(code);
}

uint16_t crc_value(const unsigned char *packed, size_t length, size_t width)
{
    static uint16_t tables[2][256];
    static bool initialized;
    if (!initialized) {
        for (size_t i = 0; i < 256; ++i) {
            unsigned crc8 = (unsigned)i;
            unsigned crc16 = (unsigned)i << 8;
            for (size_t b = 0; b < 8; ++b) {
                crc8 = (crc8 << 1) ^ ((crc8 & 0x80) ? 0x07U : 0);
                crc16 = (crc16 << 1) ^ ((crc16 & 0x8000) ? 0x1021U : 0);
            }
            tables[0][i] = (uint8_t)crc8;
            tables[1][i] = (uint16_t)crc16;
        }
        initialized = true;
    }
    uint16_t value = 0;
    if (width == 1) {
        for (size_t i = 0; i < length; ++i)
            value = tables[0][value ^ packed[i]];
    } else {
        for (size_t i = 0; i < length; ++i)
            value = (uint16_t)(value << 8) ^ tables[1][(value >> 8) ^ packed[i]];
    }
    return value;
}

static void md5_bytes(unsigned char result[16], const void *data, size_t length)
{
    if (!EVP_Digest(data, length, result, NULL, EVP_md5(), NULL))
        fail("cannot compute the archive's MD5 checksum");
}

static bool matches_md5(const Group *group, unsigned char *packed)
{
    unsigned char digest[16];
    size_t length = ceil_div(group->length, 4);
    md5_bytes(digest, packed, length);
    if (memcmp(digest, group->payload + 4, sizeof(digest)) == 0)
        return true;
    if (group->length % 4 == 0) {
        packed[length] = 0;
        md5_bytes(digest, packed, length + 1);
        return memcmp(digest, group->payload + 4, sizeof(digest)) == 0;
    }
    return false;
}

static bool parse_group(Group *group, const unsigned char *payload, size_t len)
{
    if (len < GROUP_HEADER)
        return false;
    unsigned packed_geometry = read_be16(payload + 20);
    *group = (Group){
        .geometry = {packed_geometry >> 6, packed_geometry & 63,
                     payload[22] >> 4, payload[22] & 15},
        .length = read_be32(payload),
        .parity_count = read_be16(payload + 23),
        .payload = payload,
        .payload_len = len,
    };
    if (!group->length || !valid_geometry(group->geometry))
        return false;
    group->blocks = ceil_div(group->length, group->geometry.block);
    return group->blocks + group->parity_count <= MAX_CODEWORD &&
           len == payload_length(group);
}

static void encode_group(Buffer *output, const char *sequence, size_t length,
                         Geometry geometry, size_t parity)
{
    size_t blocks = ceil_div(length, geometry.block);
    if (length > UINT32_MAX || blocks + parity > MAX_CODEWORD)
        fail("group exceeds the Reed–Solomon codeword limit of %d symbols", MAX_CODEWORD);
    Group group = {.geometry = geometry, .length = length, .blocks = blocks, .parity_count = parity};
    size_t size = payload_length(&group);
    reserve(output, size);
    unsigned char *data = output->data + output->len;
    memset(data, 0, size);

    size_t width = geometry.block / 4;
    unsigned char *packed = resize(NULL, blocks * width, 1);
    pack_bases(packed, sequence, length, blocks * width);
    write_be32(data, (uint32_t)length);
    md5_bytes(data + 4, packed, ceil_div(length, 4));
    write_be16(data + 20, (uint16_t)((geometry.block << 6) | geometry.chunk));
    data[22] = (unsigned char)((geometry.anchor << 4) | geometry.crc);
    write_be16(data + 23, (uint16_t)parity);
    size_t meta_width = chunk_width(geometry);
    for (size_t i = 0; i < blocks; ++i) {
        size_t slot = i % geometry.chunk;
        unsigned char *chunk = data + GROUP_HEADER + (i / geometry.chunk) * meta_width;
        if (slot == 0) {
            size_t actual = ceil_div(length, 4) - i * width;
            memcpy(chunk, packed + i * width, min_size(geometry.anchor, actual));
        }
        unsigned char *code = chunk + geometry.anchor + slot * geometry.crc;
        uint16_t crc = crc_value(packed + i * width, width, geometry.crc);
        if (geometry.crc == 1)
            *code = (unsigned char)crc;
        else
            write_be16(code, crc);
    }
    rs_encode(packed, blocks, width, parity, data + GROUP_HEADER + chunk_bytes(&group));
    free(packed);
    output->len += size;
}

static struct json_object *require_json(struct json_object *object)
{
    if (!object)
        fail("out of memory creating archive metadata");
    return object;
}

static void json_append(struct json_object *array, struct json_object *value)
{
    if (json_object_array_add(array, require_json(value)) != 0)
        fail("cannot append archive metadata");
}

static void json_field(struct json_object *object, const char *key, struct json_object *value)
{
    if (json_object_object_add(object, key, require_json(value)) != 0)
        fail("cannot add archive metadata field %s", key);
}

static void print_sha(char hex[65], const unsigned char sha[32])
{
    const char digits[] = "0123456789abcdef";
    for (size_t i = 0; i < 32; ++i) {
        hex[i * 2] = digits[sha[i] >> 4];
        hex[i * 2 + 1] = digits[sha[i] & 15];
    }
    hex[64] = '\0';
}

static void append_metadata(Buffer *archive, const char *json)
{
    size_t start = archive->len;
    const char *run = json;
    /* Match the Python writer's ASCII JSON, including UTF-16 surrogate pairs. */
    while (*json) {
        if ((unsigned char)*json < 127) {
            ++json;
            continue;
        }
        append(archive, run, (size_t)(json - run));
        uint32_t code = next_utf8(&json);
        if (code == UINT32_MAX)
            fail("archive metadata is not UTF-8");
        char escaped[13];
        if (code <= 0xffff) {
            snprintf(escaped, sizeof(escaped), "\\u%04x", (unsigned)code);
            append(archive, escaped, 6);
        } else {
            code -= 0x10000;
            snprintf(escaped, sizeof(escaped), "\\u%04x\\u%04x",
                     (unsigned)(0xd800 + (code >> 10)), (unsigned)(0xdc00 + (code & 0x3ff)));
            append(archive, escaped, 12);
        }
        if (archive->len - start > METADATA_LIMIT)
            fail("archive metadata exceeds 16 MiB");
        run = json;
    }
    append(archive, run, (size_t)(json - run));
    size_t length = archive->len - start;
    if (length > METADATA_LIMIT)
        fail("archive metadata exceeds 16 MiB");
    write_be32(archive->data + sizeof(magic), (uint32_t)length);
}

Buffer encode_archive(const Records *records, EncodeOptions options)
{
    Geometry g = options.geometry;
    if (!valid_geometry(g))
        fail("invalid block, chunk, anchor or CRC geometry");
    if (!isfinite(options.rate) || options.rate < 0 || options.rate > 1)
        fail("redundancy must be finite and in 0..1");
    size_t group_blocks = options.group_blocks;
    if (options.format == V2) {
        if (group_blocks < g.chunk || group_blocks > MAX_CODEWORD)
            fail("group size must be in %zu..%d blocks", g.chunk, MAX_CODEWORD);
        group_blocks -= group_blocks % g.chunk;
        if (group_blocks + (size_t)ceil(options.rate * group_blocks) > MAX_CODEWORD)
            fail("group size and redundancy exceed the Reed–Solomon codeword limit");
    }
    if (options.format == LEGACY_GENOME && records->count > 255)
        fail("legacy genome format accepts at most 255 records");
    if (options.format == LEGACY_CHROMOSOME && records->count != 1)
        fail("legacy chromosome format accepts exactly one record");

    struct json_object *metadata = options.format == V2 ? require_json(json_object_new_array()) : NULL;
    Buffer payloads = {0};
    if (options.format == LEGACY_GENOME)
        put_byte(&payloads, (unsigned char)records->count);
    for (size_t r = 0; r < records->count; ++r) {
        const Record *record = &records->records[r];
        struct json_object *lengths = NULL;
        if (metadata) {
            struct json_object *item = require_json(json_object_new_object());
            json_append(metadata, item);
            unsigned char digest[32];
            char hash[65];
            sha256_bytes(digest, record->sequence.data, record->sequence.len);
            print_sha(hash, digest);
            json_field(item, "id", json_object_new_string(record->id));
            json_field(item, "title", json_object_new_string(record->title));
            json_field(item, "topology", json_object_new_string(topology_name(record->topology)));
            json_field(item, "sha256", json_object_new_string(hash));
            lengths = require_json(json_object_new_array());
            json_field(item, "groups", lengths);
        }
        size_t step = metadata ? group_blocks * g.block : record->sequence.len;
        for (size_t start = 0; start < record->sequence.len;) {
            size_t length = min_size(step, record->sequence.len - start);
            size_t count = ceil_div(length, g.block);
            size_t before = payloads.len;
            if (options.format == LEGACY_GENOME) {
                unsigned char zero[4] = {0};
                append(&payloads, zero, sizeof(zero));
            }
            encode_group(&payloads, (const char *)record->sequence.data + start, length,
                         g, (size_t)ceil(count * options.rate));
            if (metadata)
                json_append(lengths, json_object_new_int64((int64_t)(payloads.len - before)));
            else if (options.format == LEGACY_GENOME)
                write_be32(payloads.data + before, (uint32_t)(payloads.len - before - 4));
            start += length;
        }
    }
    if (!metadata)
        return payloads;
    const char *json = json_object_to_json_string_ext(metadata,
                          JSON_C_TO_STRING_PLAIN | JSON_C_TO_STRING_NOSLASHESCAPE);
    if (!json)
        fail("cannot serialize archive metadata");
    Buffer result = {0};
    append(&result, magic, sizeof(magic));
    unsigned char field[4] = {0};
    append(&result, field, sizeof(field));
    append_metadata(&result, json);
    append(&result, payloads.data, payloads.len);
    unsigned char digest[32];
    sha256_bytes(digest, result.data, result.len);
    append(&result, digest, sizeof(digest));
    json_object_put(metadata);
    free(payloads.data);
    return result;
}

static struct json_object *typed_field(struct json_object *item, const char *key, enum json_type type)
{
    struct json_object *value;
    if (!json_object_object_get_ex(item, key, &value) || !json_object_is_type(value, type))
        fail("invalid v2 archive metadata field %s", key);
    return value;
}

static const char *string_field(struct json_object *item, const char *key)
{
    struct json_object *value = typed_field(item, key, json_type_string);
    const char *text = json_object_get_string(value);
    if (strlen(text) != (size_t)json_object_get_string_len(value) || !valid_utf8(text))
        fail("invalid string in v2 archive metadata field %s", key);
    return text;
}

static unsigned hex_value(char digit)
{
    if (digit >= '0' && digit <= '9')
        return (unsigned)(digit - '0');
    if (digit >= 'a' && digit <= 'f')
        return (unsigned)(digit - 'a') + 10;
    fail("invalid v2 record digest");
}

static void load_identity(Records *records, struct json_object *item)
{
    if (!json_object_is_type(item, json_type_object) || json_object_object_length(item) != 5)
        fail("invalid v2 record metadata");
    const char *id = string_field(item, "id");
    const char *title = string_field(item, "title");
    const char *topology = string_field(item, "topology");
    const char *hash = string_field(item, "sha256");
    char *extracted = extract_id(title);
    if (!*id || strcmp(id, extracted) || find_record(records, id) || strpbrk(title, "\r\n"))
        fail("invalid or duplicate v2 record identifier %s", id);
    free(extracted);
    Record *record = add_record(records);
    record->id = copy_string(id, strlen(id));
    record->title = copy_string(title, strlen(title));
    if (!strcmp(topology, "linear"))
        record->topology = LINEAR;
    else if (!strcmp(topology, "circular"))
        record->topology = CIRCULAR;
    else if (strcmp(topology, "unknown"))
        fail("invalid v2 record topology");
    if (strlen(hash) != 64)
        fail("invalid v2 record digest");
    for (size_t i = 0; i < sizeof(record->sha); ++i)
        record->sha[i] = (unsigned char)((hex_value(hash[2 * i]) << 4) | hex_value(hash[2 * i + 1]));
}

/* json-c replaces duplicate keys. After shape validation, any extra colon
   outside a string denotes a repeated field in this flat record schema. */
static size_t field_count(const unsigned char *data, size_t length)
{
    bool in_string = false;
    size_t count = 0;
    for (size_t i = 0; i < length; ++i) {
        if (in_string && data[i] == '\\') {
            if (length - i >= 6 && !memcmp(data + i + 1, "u0000", 5))
                fail("NUL byte in v2 archive metadata");
            ++i;
        } else if (data[i] == '"')
            in_string = !in_string;
        else if (!in_string && data[i] == ':')
            ++count;
    }
    return count;
}

static void add_group(Record *record, size_t i, Group group)
{
    if (i && !same_geometry(record->groups[0].geometry, group.geometry))
        fail("record %s: inconsistent group geometry", record->id);
    if (i + 1 < record->group_count && group.length % (group.geometry.block * group.geometry.chunk))
        fail("record %s: nonterminal group ends inside a chunk", record->id);
    if (group.length > SIZE_MAX - record->length || group.blocks > SIZE_MAX - record->blocks)
        fail("record %s is too long", record->id);
    record->groups[i] = group;
    record->length += group.length;
    record->blocks += group.blocks;
}

static void parse_v2(Archive *archive)
{
    const unsigned char *data = archive->blob.data;
    size_t len = archive->blob.len;
    if (len < ENVELOPE_HEADER + 32 || memcmp(data, magic, sizeof(magic)))
        fail("invalid or truncated GenomeECC v2 header");
    size_t end = len - 32;
    size_t length = read_be32(data + sizeof(magic));
    if (!length || length > METADATA_LIMIT || length > end - ENVELOPE_HEADER)
        fail("invalid v2 metadata length");
    unsigned char digest[32];
    sha256_bytes(digest, data, end);
    if (memcmp(digest, data + end, sizeof(digest)))
        fail("v2 archive checksum mismatch");

    const unsigned char *json = data + ENVELOPE_HEADER;
    struct json_tokener *tokener = json_tokener_new();
    if (!tokener)
        fail("cannot allocate v2 metadata parser");
    json_tokener_set_flags(tokener, JSON_TOKENER_STRICT | JSON_TOKENER_VALIDATE_UTF8);
    struct json_object *metadata = json_tokener_parse_ex(tokener, (const char *)json, (int)length);
    if (json_tokener_get_error(tokener) != json_tokener_success ||
        json_tokener_get_parse_end(tokener) != length ||
        !json_object_is_type(metadata, json_type_array) || !json_object_array_length(metadata))
        fail("invalid v2 archive metadata");
    json_tokener_free(tokener);

    size_t offset = ENVELOPE_HEADER + length;
    size_t count = json_object_array_length(metadata);
    for (size_t r = 0; r < count; ++r) {
        struct json_object *item = json_object_array_get_idx(metadata, r);
        load_identity(&archive->records, item);
        Record *record = &archive->records.records[r];
        struct json_object *sizes = typed_field(item, "groups", json_type_array);
        record->group_count = json_object_array_length(sizes);
        if (!record->group_count || record->group_count > (end - offset) / GROUP_HEADER)
            fail("record %s: invalid group count", record->id);
        record->groups = resize(NULL, record->group_count, sizeof(*record->groups));
        for (size_t i = 0; i < record->group_count; ++i) {
            struct json_object *value = json_object_array_get_idx(sizes, i);
            if (!json_object_is_type(value, json_type_int))
                fail("record %s, group %zu: invalid ECC payload length", record->id, i);
            int64_t bytes = json_object_get_int64(value);
            Group group;
            if (bytes < GROUP_HEADER || (uint64_t)bytes > end - offset ||
                !parse_group(&group, data + offset, (size_t)bytes))
                fail("record %s, group %zu: invalid ECC payload", record->id, i);
            add_group(record, i, group);
            offset += (size_t)bytes;
        }
    }
    if (field_count(json, length) != count * 5)
        fail("duplicate v2 archive metadata field");
    if (offset != end)
        fail("trailing bytes in v2 archive");
    json_object_put(metadata);
}

static size_t parse_legacy_genome(const Buffer *blob, Group groups[255])
{
    if (!blob->len || !blob->data[0])
        return 0;
    size_t offset = 1;
    size_t count = blob->data[0];
    for (size_t i = 0; i < count; ++i) {
        if (blob->len - offset < 4)
            return 0;
        size_t length = read_be32(blob->data + offset);
        offset += 4;
        if (length > blob->len - offset || !parse_group(&groups[i], blob->data + offset, length))
            return 0;
        offset += length;
    }
    return offset == blob->len ? count : 0;
}

Archive load_archive(const char *path, Format format)
{
    Archive archive = {.blob = read_file(path), .format = format};
    if (format == V2 || (format == AUTO && archive.blob.len >= 4 &&
                         !memcmp(archive.blob.data, magic, 4))) {
        archive.format = V2;
        parse_v2(&archive);
        return archive;
    }

    Group genome[255], chromosome;
    size_t count = format != LEGACY_CHROMOSOME ? parse_legacy_genome(&archive.blob, genome) : 0;
    bool naked = format != LEGACY_GENOME &&
                 parse_group(&chromosome, archive.blob.data, archive.blob.len);
    if (count && naked)
        fail("ambiguous legacy layout; select --format explicitly");
    if (!count && !naked)
        fail("invalid or unsupported legacy ECC layout");
    archive.format = naked ? LEGACY_CHROMOSOME : LEGACY_GENOME;
    for (size_t i = 0; i < (naked ? 1 : count); ++i) {
        Record *record = add_record(&archive.records);
        char id[8], title[16];
        snprintf(id, sizeof(id), "%u", (unsigned)i);
        snprintf(title, sizeof(title), "record-%u", (unsigned)i);
        record->id = copy_string(id, strlen(id));
        record->title = copy_string(title, strlen(title));
        record->group_count = 1;
        record->groups = resize(NULL, 1, sizeof(*record->groups));
        add_group(record, 0, naked ? chromosome : genome[i]);
    }
    return archive;
}

void free_archive(Archive *archive)
{
    free_records(&archive->records);
    free(archive->blob.data);
}

static void verify_sha(const Record *record, const Buffer *sequence)
{
    unsigned char digest[32];
    sha256_bytes(digest, sequence->data, sequence->len);
    if (memcmp(digest, record->sha, sizeof(digest)))
        fail("record %s: sequence SHA-256 mismatch", record->id);
}

void verify_reference(const Archive *archive, const Records *reference, bool exact)
{
    if (archive->records.count != reference->count)
        fail("reference record count differs from archive");
    Buffer regenerated = {0};
    for (size_t r = 0; r < archive->records.count; ++r) {
        const Record *record = &archive->records.records[r];
        const Record *source = archive->format == V2 ? find_record(reference, record->id) :
                                                      &reference->records[r];
        if (!source || source->sequence.len != record->length)
            fail("record %s: missing reference or sequence length mismatch", record->id);
        if (archive->format == V2)
            verify_sha(record, &source->sequence);
        size_t offset = 0;
        for (size_t i = 0; i < record->group_count; ++i) {
            const Group *group = &record->groups[i];
            const char *bases = (const char *)source->sequence.data + offset;
            size_t width = ceil_div(group->length, 4);
            unsigned char *packed = resize(NULL, width + 1, 1);
            pack_bases(packed, bases, group->length, width);
            if (!matches_md5(group, packed))
                fail("record %s, group %zu: sequence checksum mismatch", record->id, i);
            free(packed);
            if (exact) {
                regenerated.len = 0;
                encode_group(&regenerated, bases, group->length, group->geometry, group->parity_count);
                if (memcmp(regenerated.data, group->payload, group->payload_len))
                    fail("record %s, group %zu: regenerated ECC differs", record->id, i);
            }
            offset += group->length;
        }
    }
    free(regenerated.data);
}

Buffer restore_record(const Record *record, char *const *candidates, bool has_sha,
                      RecoveryStats *stats)
{
    Buffer sequence = {0};
    *stats = (RecoveryStats){0};
    reserve(&sequence, record->length);
    size_t offset = 0;
    for (size_t g = 0; g < record->group_count; ++g) {
        const Group *group = &record->groups[g];
        size_t width = group->geometry.block / 4;
        unsigned char *packed = allocate_zero(group->blocks * width + 1, 1);
        size_t *erasures = resize(NULL, group->blocks, sizeof(*erasures));
        size_t erased = 0;
        for (size_t i = 0; i < group->blocks; ++i) {
            const char *candidate = candidates[offset + i];
            if (candidate) {
                size_t actual = block_length(group, i);
                size_t length = strlen(candidate);
                if (length != actual && length != group->geometry.block)
                    fail("record %s, block %zu: expected %zu bases", record->id, offset + i, actual);
                unsigned char *data = packed + i * width;
                pack_bases(data, candidate, actual, width);
                if (crc_value(data, width, group->geometry.crc) == block_checksum(group, i))
                    continue;
                ++stats->rejected;
                memset(data, 0, width);
            } else {
                ++stats->missing;
            }
            erasures[erased++] = i;
        }
        const unsigned char *parity = group->payload + GROUP_HEADER + chunk_bytes(group);
        if (!rs_restore(packed, group->blocks, width, group->parity_count, parity,
                        erasures, erased, &stats->corrected))
            fail("record %s, group %zu: Reed–Solomon recovery failed (%zu erasures, %zu parity symbols)",
                 record->id, g, erased, group->parity_count);
        if (!matches_md5(group, packed))
            fail("record %s, group %zu: recovered sequence checksum mismatch", record->id, g);
        unpack_bases((char *)sequence.data + sequence.len, packed, group->length);
        sequence.len += group->length;
        offset += group->blocks;
        free(packed);
        free(erasures);
    }
    if (has_sha)
        verify_sha(record, &sequence);
    return sequence;
}
