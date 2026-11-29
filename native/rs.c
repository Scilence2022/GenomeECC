#include "genome_ecc.h"

#include <stdlib.h>
#include <string.h>

/* GF(2^16), primitive polynomial 0x1002d, generator 2, first root 1. */
static uint16_t gf_exp[2 * MAX_CODEWORD];
static uint16_t gf_log[MAX_CODEWORD + 1];

static void init_field(void)
{
    if (gf_exp[0])
        return;
    unsigned value = 1;
    for (size_t i = 0; i < MAX_CODEWORD; ++i) {
        gf_exp[i] = gf_exp[i + MAX_CODEWORD] = (uint16_t)value;
        gf_log[value] = (uint16_t)i;
        value <<= 1;
        if (value & 0x10000)
            value ^= 0x1002d;
    }
}

static uint16_t mul(uint16_t a, uint16_t b)
{
    return a && b ? gf_exp[(size_t)gf_log[a] + gf_log[b]] : 0;
}

static uint16_t divide(uint16_t a, uint16_t b)
{
    return a ? gf_exp[(size_t)gf_log[a] + MAX_CODEWORD - gf_log[b]] : 0;
}

static uint16_t symbol(const unsigned char *packed, size_t width, size_t column)
{
    unsigned value = (unsigned)packed[column] << 8;
    if (column + 1 < width)
        value |= packed[column + 1];
    return (uint16_t)value;
}

static void write_symbol(unsigned char *packed, size_t width, size_t column, uint16_t value)
{
    packed[column] = (unsigned char)(value >> 8);
    if (column + 1 < width)
        packed[column + 1] = (unsigned char)value;
}

void rs_encode(const unsigned char *packed, size_t blocks, size_t width,
               size_t parity_count, unsigned char *parity)
{
    if (!parity_count)
        return;
    init_field();
    uint16_t *generator = allocate_zero(parity_count + 1, sizeof(*generator));
    uint16_t *logs = resize(NULL, parity_count, sizeof(*logs));
    uint16_t *work = resize(NULL, blocks + parity_count, sizeof(*work));
    generator[0] = 1;
    for (size_t i = 0; i < parity_count; ++i)
        for (size_t j = i + 1; j > 0; --j)
            generator[j] ^= mul(generator[j - 1], gf_exp[i]);
    for (size_t i = 0; i < parity_count; ++i)
        logs[i] = generator[i + 1] ? gf_log[generator[i + 1]] : MAX_CODEWORD;

    for (size_t column = 0; column < width; column += 2) {
        for (size_t i = 0; i < blocks; ++i)
            work[i] = symbol(packed + i * width, width, column);
        memset(work + blocks, 0, parity_count * sizeof(*work));
        for (size_t i = 0; i < blocks; ++i) {
            if (!work[i])
                continue;
            const uint16_t *powers = gf_exp + gf_log[work[i]];
            for (size_t j = 0; j < parity_count; ++j)
                if (logs[j] != MAX_CODEWORD)
                    work[i + 1 + j] ^= powers[logs[j]];
        }
        for (size_t j = 0; j < parity_count; ++j)
            write_be16(parity + 2 * j, work[blocks + j]);
        parity += 2 * parity_count;
    }
    free(work);
    free(logs);
    free(generator);
}

static bool syndromes(const uint16_t *word, size_t length, uint16_t *values, size_t count)
{
    bool nonzero = false;
    for (size_t i = 0; i < count; ++i) {
        const uint16_t *powers = gf_exp + i;
        uint16_t value = word[0];
        for (size_t j = 1; j < length; ++j)
            value = word[j] ^ (value ? powers[gf_log[value]] : 0);
        values[i] = value;
        nonzero |= value != 0;
    }
    return nonzero;
}

/* Berlekamp–Massey, with the locator stored in ascending coefficient order. */
static size_t error_locator(const uint16_t *syndrome, size_t count, uint16_t *locator,
                            uint16_t *previous, uint16_t *saved)
{
    memset(locator, 0, (count + 1) * sizeof(*locator));
    memset(previous, 0, (count + 1) * sizeof(*previous));
    previous[0] = locator[0] = 1;
    size_t degree = 0, previous_degree = 0, shift = 1;
    uint16_t last = 1;
    for (size_t n = 0; n < count; ++n) {
        uint16_t discrepancy = syndrome[n];
        for (size_t i = 1; i <= degree; ++i)
            discrepancy ^= mul(locator[i], syndrome[n - i]);
        if (!discrepancy) {
            ++shift;
            continue;
        }
        bool grows = 2 * degree <= n;
        if (grows)
            memcpy(saved, locator, (degree + 1) * sizeof(*saved));
        uint16_t factor = divide(discrepancy, last);
        for (size_t i = 0; i <= previous_degree; ++i)
            locator[i + shift] ^= mul(factor, previous[i]);
        if (grows) {
            memset(previous, 0, (previous_degree + 1) * sizeof(*previous));
            memcpy(previous, saved, (degree + 1) * sizeof(*previous));
            previous_degree = degree;
            degree = n + 1 - degree;
            last = discrepancy;
            shift = 1;
        } else {
            ++shift;
        }
    }
    return degree;
}

static uint16_t evaluate(const uint16_t *polynomial, size_t degree, uint16_t x)
{
    uint16_t value = polynomial[degree];
    while (degree)
        value = mul(value, x) ^ polynomial[--degree];
    return value;
}

typedef struct {
    uint16_t *syndrome, *reduced, *locator, *previous, *saved, *evaluator;
    size_t *positions;
} Decoder;

static bool correct_column(uint16_t *word, size_t length, size_t parity_count,
                           const size_t *erasures, size_t erased, Decoder d, size_t *corrected)
{
    if (!syndromes(word, length, d.syndrome, parity_count))
        return true;

    /* Remove known erasure contributions before searching for unknown errors. */
    memcpy(d.reduced, d.syndrome, parity_count * sizeof(*d.reduced));
    size_t remaining = parity_count;
    for (size_t i = 0; i < erased; ++i) {
        uint16_t x = gf_exp[length - 1 - erasures[i]];
        --remaining;
        for (size_t j = 0; j < remaining; ++j)
            d.reduced[j] = mul(d.reduced[j], x) ^ d.reduced[j + 1];
    }
    size_t errors = error_locator(d.reduced, remaining, d.locator, d.previous, d.saved);
    if (2 * errors > remaining || (!errors && !erased))
        return false;

    memcpy(d.positions, erasures, erased * sizeof(*d.positions));
    size_t count = erased;
    if (errors) {
        for (size_t i = 0; i < length; ++i) {
            uint16_t inverse = gf_exp[MAX_CODEWORD - (length - 1 - i)];
            if (!evaluate(d.locator, errors, inverse)) {
                if (count == erased + errors)
                    return false;
                d.positions[count++] = i;
            }
        }
        if (count != erased + errors)
            return false;
    }

    /* Build the full errata locator and the low coefficients of S(x) times it. */
    memset(d.locator, 0, (count + 1) * sizeof(*d.locator));
    d.locator[0] = 1;
    for (size_t i = 0; i < count; ++i) {
        uint16_t x = gf_exp[length - 1 - d.positions[i]];
        for (size_t j = i + 1; j > 0; --j)
            d.locator[j] ^= mul(d.locator[j - 1], x);
    }
    for (size_t i = 0; i < count; ++i) {
        uint16_t value = 0;
        for (size_t j = 0; j <= i; ++j)
            value ^= mul(d.locator[j], d.syndrome[i - j]);
        d.evaluator[i] = value;
    }
    /* Forney's formula. In characteristic two only odd terms survive differentiation. */
    for (size_t i = 0; i < count; ++i) {
        size_t exponent = length - 1 - d.positions[i];
        uint16_t inverse = gf_exp[MAX_CODEWORD - exponent];
        uint16_t square = mul(inverse, inverse);
        uint16_t derivative = 0;
        for (size_t j = count % 2 ? count : count - 1; j > 1; j -= 2)
            derivative = mul(derivative ^ d.locator[j], square);
        derivative ^= d.locator[1];
        if (!derivative)
            return false;
        uint16_t numerator = mul(gf_exp[exponent], evaluate(d.evaluator, count - 1, inverse));
        word[d.positions[i]] ^= divide(numerator, derivative);
    }
    if (syndromes(word, length, d.syndrome, parity_count))
        return false;
    *corrected += count;
    return true;
}

bool rs_restore(unsigned char *packed, size_t blocks, size_t width, size_t parity_count,
                const unsigned char *parity, const size_t *erasures, size_t erased,
                size_t *corrected)
{
    if (erased > parity_count)
        return false;
    if (!parity_count)
        return true;
    init_field();

    size_t length = blocks + parity_count;
    size_t stride = parity_count + 1;
    uint16_t *word = resize(NULL, length, sizeof(*word));
    uint16_t *workspace = resize(NULL, 6 * stride, sizeof(*workspace));
    Decoder d = {
        workspace, workspace + stride, workspace + 2 * stride,
        workspace + 3 * stride, workspace + 4 * stride, workspace + 5 * stride,
        resize(NULL, parity_count, sizeof(size_t)),
    };
    bool ok = true;
    for (size_t column = 0; column < width; column += 2) {
        for (size_t i = 0; i < blocks; ++i)
            word[i] = symbol(packed + i * width, width, column);
        for (size_t i = 0; i < parity_count; ++i)
            word[blocks + i] = read_be16(parity + 2 * i);
        size_t before = *corrected;
        if (!correct_column(word, length, parity_count, erasures, erased, d, corrected)) {
            ok = false;
            break;
        }
        if (*corrected != before)
            for (size_t i = 0; i < blocks; ++i)
                write_symbol(packed + i * width, width, column, word[i]);
        parity += 2 * parity_count;
    }
    free(d.positions);
    free(workspace);
    free(word);
    return ok;
}
