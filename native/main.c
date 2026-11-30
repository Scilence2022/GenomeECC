#include "genome_ecc.h"

#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef enum { ENCODE, INFO, VERIFY, RECOVER } Command;

typedef struct {
    Command command;
    const char *genome, *ecc, *output, *blocks;
    const char **reads;
    size_t read_count, k, min_coverage, max_paths;
    bool exact;
    EncodeOptions encoding;
    Format format;
} Options;

static void usage(FILE *file)
{
    fputs(
        "Usage: genome-ecc-c encode -g FASTA -o ARCHIVE [options]\n"
        "       genome-ecc-c info -e ARCHIVE [--format FORMAT]\n"
        "       genome-ecc-c verify -e ARCHIVE -g FASTA [--exact] [--format FORMAT]\n"
        "       genome-ecc-c recover -e ARCHIVE --reads FASTQ [FASTA ...] -o FASTA [options]\n"
        "       genome-ecc-c recover -e ARCHIVE --blocks TSV -o FASTA [--format FORMAT]\n"
        "\n"
        "Formats: v2, legacy-genome, legacy-chromosome (auto is available for input)\n"
        "Encode options: --block-len 320 --chunk-size 10 --anchor-bytes 8\n"
        "                --ecc-mode crc8 --redundancy 0.04 --group-blocks 4096\n"
        "Read options:   --kmer-size 31 (capped by anchors by default)\n"
        "                --min-kmer-coverage 5 --max-paths 1000\n",
        file);
}

static Format parse_format(const char *text)
{
    for (Format format = AUTO; format <= LEGACY_CHROMOSOME; ++format)
        if (strcmp(text, format_name(format)) == 0)
            return format;
    fail("unknown archive format %s", text);
}

static bool parse_size(const char *text, size_t *value)
{
    if (!*text || text[strspn(text, "0123456789")])
        return false;
    errno = 0;
    uintmax_t parsed = strtoumax(text, NULL, 10);
    if (errno || parsed > SIZE_MAX)
        return false;
    *value = (size_t)parsed;
    return true;
}

static size_t number(const char *text, const char *option)
{
    size_t value;
    if (!parse_size(text, &value))
        fail("%s requires an integer", option);
    return value;
}

static double rate(const char *text)
{
    char *end;
    double value = strtod(text, &end);
    if (text == end || *end || !isfinite(value) || value < 0 || value > 1)
        fail("--redundancy requires a finite number in 0..1");
    return value;
}

static Options parse_options(int argc, char **argv)
{
    enum { FORMAT = 256, BLOCK_LEN, CHUNK_SIZE, ANCHOR, ECC_MODE, REDUNDANCY, GROUP_BLOCKS,
           READS, BLOCKS, KMER, COVERAGE, MAX_PATHS, EXACT };
    static const struct option long_options[] = {
        {"genome", required_argument, NULL, 'g'}, {"ecc", required_argument, NULL, 'e'},
        {"output", required_argument, NULL, 'o'}, {"format", required_argument, NULL, FORMAT},
        {"block-len", required_argument, NULL, BLOCK_LEN},
        {"chunk-size", required_argument, NULL, CHUNK_SIZE},
        {"anchor-bytes", required_argument, NULL, ANCHOR},
        {"ecc-mode", required_argument, NULL, ECC_MODE},
        {"redundancy", required_argument, NULL, REDUNDANCY},
        {"group-blocks", required_argument, NULL, GROUP_BLOCKS},
        {"reads", required_argument, NULL, READS}, {"blocks", required_argument, NULL, BLOCKS},
        {"kmer-size", required_argument, NULL, KMER},
        {"min-kmer-coverage", required_argument, NULL, COVERAGE},
        {"max-paths", required_argument, NULL, MAX_PATHS},
        {"exact", no_argument, NULL, EXACT}, {"help", no_argument, NULL, 'h'},
        {0},
    };
    Options options = {.min_coverage = 5, .max_paths = 1000,
                       .encoding = {{320, 10, 8, 1}, .04, 4096, V2}};
    if (!strcmp(argv[0], "encode"))
        options.command = ENCODE;
    else if (!strcmp(argv[0], "info"))
        options.command = INFO;
    else if (!strcmp(argv[0], "verify"))
        options.command = VERIFY;
    else if (!strcmp(argv[0], "recover"))
        options.command = RECOVER;
    else
        fail("unknown command %s; use --help", argv[0]);

    int option, index = 0;
    bool explicit_group = false, read_option = false;
    options.format = options.command == ENCODE ? V2 : AUTO;
    while ((option = getopt_long(argc, argv, "g:e:o:h", long_options, &index)) != -1) {
        if (option >= BLOCK_LEN && option <= GROUP_BLOCKS && options.command != ENCODE)
            fail("--%s is an encode option", long_options[index].name);
        if (option >= READS && option <= MAX_PATHS && options.command != RECOVER)
            fail("--%s is a recover option", long_options[index].name);
        switch (option) {
        case 'h': usage(stdout); exit(EXIT_SUCCESS);
        case 'g': options.genome = optarg; break;
        case 'e': options.ecc = optarg; break;
        case 'o': options.output = optarg; break;
        case FORMAT: options.format = parse_format(optarg); break;
        case BLOCK_LEN: options.encoding.geometry.block = number(optarg, "--block-len"); break;
        case CHUNK_SIZE: options.encoding.geometry.chunk = number(optarg, "--chunk-size"); break;
        case ANCHOR: options.encoding.geometry.anchor = number(optarg, "--anchor-bytes"); break;
        case ECC_MODE:
            if (!strcmp(optarg, "crc8"))
                options.encoding.geometry.crc = 1;
            else if (!strcmp(optarg, "crc16"))
                options.encoding.geometry.crc = 2;
            else
                fail("--ecc-mode must be crc8 or crc16");
            break;
        case REDUNDANCY: options.encoding.rate = rate(optarg); break;
        case GROUP_BLOCKS:
            explicit_group = true;
            options.encoding.group_blocks = number(optarg, "--group-blocks");
            break;
        case READS:
            if (!options.reads)
                options.reads = resize(NULL, (size_t)argc, sizeof(*options.reads));
            options.reads[options.read_count++] = optarg;
            while (optind < argc && argv[optind][0] != '-')
                options.reads[options.read_count++] = argv[optind++];
            break;
        case BLOCKS: options.blocks = optarg; break;
        case KMER:
            read_option = true;
            options.k = number(optarg, "--kmer-size");
            if (!options.k || options.k > 32)
                fail("--kmer-size must be in 1..32");
            break;
        case COVERAGE:
            read_option = true;
            options.min_coverage = number(optarg, "--min-kmer-coverage");
            if (!options.min_coverage || options.min_coverage > UINT32_MAX)
                fail("--min-kmer-coverage must be in 1..%" PRIu32, UINT32_MAX);
            break;
        case MAX_PATHS:
            read_option = true;
            options.max_paths = number(optarg, "--max-paths");
            if (!options.max_paths)
                fail("--max-paths must be positive");
            break;
        case EXACT: options.exact = true; break;
        default: exit(EXIT_FAILURE);
        }
    }
    if (optind < argc)
        fail("unexpected argument %s", argv[optind]);
    if (options.exact && options.command != VERIFY)
        fail("--exact is a verify option");
    switch (options.command) {
    case ENCODE:
        if (!options.genome || !options.output || options.ecc || options.format == AUTO)
            fail("encode requires -g FASTA and -o ARCHIVE; use --help");
        if (explicit_group && options.format != V2)
            fail("--group-blocks requires v2 format");
        options.encoding.format = options.format;
        break;
    case INFO:
        if (!options.ecc || options.genome || options.output)
            fail("info requires -e ARCHIVE; use --help");
        break;
    case VERIFY:
        if (!options.ecc || !options.genome || options.output)
            fail("verify requires -e ARCHIVE and -g FASTA; use --help");
        break;
    case RECOVER:
        if (!options.ecc || !options.output || options.genome ||
            ((options.blocks != NULL) == (options.read_count != 0)))
            fail("recover requires -e ARCHIVE, -o FASTA, and one of --reads or --blocks");
        if (read_option && !options.read_count)
            fail("read assembly options require --reads");
        break;
    }
    return options;
}

static void describe_archive(const Archive *archive)
{
    printf("format      : %s\ntotal bytes : %zu\nchromosomes : %zu\n",
           format_name(archive->format), archive->blob.len, archive->records.count);
    for (size_t i = 0; i < archive->records.count; ++i) {
        const Record *record = &archive->records.records[i];
        Geometry g = record->groups[0].geometry;
        printf("  [%zu] id=%s topology=%s length=%zu block_len=%zu chunk_size=%zu "
               "blocks=%zu groups=%zu anchor=%zuB crc=%zuB parity_per_group=",
               i, record->id, topology_name(record->topology), record->length, g.block, g.chunk,
               record->blocks, record->group_count, g.anchor, g.crc);
        for (size_t j = 0; j < record->group_count; ++j)
            printf("%s%zu", j ? "," : "", record->groups[j].parity_count);
        fputc('\n', stdout);
    }
}

static void load_blocks(const Records *records, char ***candidates, const char *path)
{
    Input *input = open_input(path);
    size_t line_number = 0;
    Buffer line = {0};
    while (read_line(input, &line)) {
        ++line_number;
        char *text = (char *)skip_spaces((const char *)line.data);
        size_t len = strlen(text);
        while (len && strchr(" \t\r\v\f", text[len - 1]))
            text[--len] = '\0';
        if (!len || *text == '#')
            continue;
        char *index_text = strchr(text, '\t');
        if (!index_text)
            fail("%s:%zu: expected record<TAB>index<TAB>sequence", path, line_number);
        *index_text++ = '\0';
        char *sequence = strchr(index_text, '\t');
        size_t index;
        if (!sequence)
            fail("%s:%zu: expected record<TAB>index<TAB>sequence", path, line_number);
        *sequence++ = '\0';
        if (!parse_size(index_text, &index) || !*sequence || strchr(sequence, '\t'))
            fail("%s:%zu: expected record<TAB>index<TAB>sequence", path, line_number);
        const Record *record = find_record(records, text);
        if (!record || index >= record->blocks)
            fail("%s:%zu: unknown record or block index out of range", path, line_number);
        char **value = &candidates[record - records->records][index];
        if (*value)
            fail("%s:%zu: duplicate block for %s/%zu", path, line_number, text, index);
        *value = copy_string(sequence, strlen(sequence));
    }
    free(line.data);
    close_input(input);
}

static Graph *build_graph(const Records *records, const Options *options)
{
    size_t limit = 32;
    for (size_t i = 0; i < records->count; ++i) {
        const Record *record = &records->records[i];
        size_t anchor = 4 * record->groups[0].geometry.anchor;
        if (record->length > anchor)
            limit = min_size(limit, anchor);
    }
    size_t k = options->k ? options->k : min_size(31, limit);
    if (!k || k > limit)
        fail("k-mer size must fit the available anchors (maximum %zu); use --blocks for archives without anchors",
             limit);
    Graph *graph = new_graph(k, options->min_coverage, options->max_paths);
    for (size_t i = 0; i < options->read_count; ++i)
        count_reads(graph, options->reads[i]);
    return graph;
}

static void recover(const Archive *archive, const Options *options)
{
    check_output(options->output, options->ecc);
    if (options->blocks)
        check_output(options->output, options->blocks);
    for (size_t i = 0; i < options->read_count; ++i)
        check_output(options->output, options->reads[i]);

    const Records *records = &archive->records;
    Graph *graph = options->read_count ? build_graph(records, options) : NULL;
    char ***positioned = NULL;
    if (options->blocks) {
        positioned = resize(NULL, records->count, sizeof(*positioned));
        for (size_t i = 0; i < records->count; ++i)
            positioned[i] = allocate_zero(records->records[i].blocks, sizeof(**positioned));
        load_blocks(records, positioned, options->blocks);
    }
    FILE *output = open_output(options->output);
    RecoveryStats *stats = resize(NULL, records->count, sizeof(*stats));
    for (size_t i = 0; i < records->count; ++i) {
        const Record *record = &records->records[i];
        char **candidates = positioned ? positioned[i] : allocate_zero(record->blocks, sizeof(*candidates));
        if (graph)
            assemble_record(graph, record, candidates);
        else
            for (size_t j = 0; j < record->blocks; ++j)
                if (candidates[j] && !strcmp(candidates[j], "-")) {
                    free(candidates[j]);
                    candidates[j] = NULL;
                }
        Buffer sequence = restore_record(record, candidates, archive->format == V2, &stats[i]);
        write_fasta(output, record->title, &sequence);
        free(sequence.data);
        for (size_t j = 0; j < record->blocks; ++j)
            free(candidates[j]);
        free(candidates);
    }
    publish_output(output, options->output);
    for (size_t i = 0; i < records->count; ++i)
        printf("%s: %zu bases verified, %zu missing blocks, %zu CRC-rejected blocks, "
               "%zu corrected RS symbols\n", records->records[i].id, records->records[i].length,
               stats[i].missing, stats[i].rejected, stats[i].corrected);
    free(stats);
    free(positioned);
    free_graph(graph);
}

int main(int argc, char **argv)
{
    if (argc == 1 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")) {
        usage(argc == 1 ? stderr : stdout);
        return argc == 1 ? EXIT_FAILURE : EXIT_SUCCESS;
    }
    Options options = parse_options(argc - 1, argv + 1);
    if (options.command == ENCODE) {
        check_output(options.output, options.genome);
        Records reference = read_fasta(options.genome);
        Buffer blob = encode_archive(&reference, options.encoding);
        write_file(options.output, &blob);
        printf("Wrote %zu ECC bytes for %zu record(s) to %s\n", blob.len, reference.count, options.output);
        free(blob.data);
        free_records(&reference);
    } else {
        Archive archive = load_archive(options.ecc, options.format);
        if (options.command == INFO)
            describe_archive(&archive);
        else if (options.command == VERIFY) {
            Records reference = read_fasta(options.genome);
            verify_reference(&archive, &reference, options.exact);
            printf("OK: %s for %zu record(s)\n",
                   options.exact ? "regenerated ECC matches" : "sequence checksums match",
                   archive.records.count);
            free_records(&reference);
        } else {
            recover(&archive, &options);
        }
        free_archive(&archive);
    }
    free(options.reads);
    return EXIT_SUCCESS;
}
