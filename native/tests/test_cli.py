"""Interoperability and end-to-end tests for the optional C build."""

from hashlib import sha256
import gzip
import os
from pathlib import Path
from random import Random
import subprocess

import pytest

from chromosomeChunk import block_crc
from ecc_archive import encode_archive
from fasta import read_fasta
from utils import DNAToBytes, rev_seq


@pytest.fixture
def cli():
    binary = Path(os.environ.get("GENOMEECC_NATIVE_BIN", "build/native/genome-ecc-c"))
    if not binary.is_file():
        pytest.fail("Build genome-ecc-c or set GENOMEECC_NATIVE_BIN to the executable")

    def run(*args, ok=True):
        result = subprocess.run([binary.resolve(), *args], capture_output=True, text=True,
                                timeout=15)
        assert (result.returncode == 0) == ok, (result.stdout, result.stderr)
        return result

    return run


def bases(length, seed):
    return "".join(Random(seed).choices("ACGT", k=length))


@pytest.mark.parametrize("format", ("v2", "legacy-genome", "legacy-chromosome"))
def test_archive_compatible_in_both_directions(cli, tmp_path, format):
    reference = tmp_path / "reference.fna"
    reference.write_text(">ref|one| topology=circular\n" + bases(259, 1).lower() + "\n")
    if format != "legacy-chromosome":
        with reference.open("a") as file:
            file.write(">two a linear record\n" + bases(151, 2) + "\n")
    c_archive = tmp_path / "c.ecc"
    py_archive = tmp_path / "python.ecc"
    group_cli = ["--group-blocks", "7"] if format == "v2" else []
    group_py = {"group_blocks": 7} if format == "v2" else {}
    cli("encode", "-g", reference, "-o", c_archive, "--block-len", "20",
        "--chunk-size", "3", "--anchor-bytes", "8", "--redundancy", ".4",
        "--ecc-mode", "crc16", "--format", format, *group_cli)
    py_archive.write_bytes(encode_archive(read_fasta(reference), block_len=20, chunk_size=3,
                                         anchor=8, rate=.4, mode="crc16", format=format,
                                         **group_py))
    assert c_archive.read_bytes() == py_archive.read_bytes()
    assert format in cli("info", "-e", c_archive).stdout
    cli("verify", "-e", py_archive, "-g", reference, "--exact")


def test_unicode_v2_metadata_is_byte_exact(cli, tmp_path):
    reference = tmp_path / "reference.fna"
    reference.write_text(">样本\u3000描述 / 🧬 topology=circular\nccat\n", encoding="utf-8")
    archive = tmp_path / "native.ecc"
    cli("encode", "-g", reference, "-o", archive)
    assert archive.read_bytes() == encode_archive(read_fasta(reference))
    cli("verify", "-e", archive, "-g", reference, "--exact")


@pytest.mark.parametrize("linear", (True, False))
def test_gzipped_fastq_and_fasta_recover_reverse_blocks(cli, tmp_path, linear):
    sequence = bases(480, 908)
    topology = "linear" if linear else "circular"
    reference = tmp_path / "reference.fna"
    reference.write_text(f">test topology={topology}\n{sequence}\n")
    archive = tmp_path / "python.ecc"
    archive.write_bytes(encode_archive(read_fasta(reference), block_len=80, chunk_size=3,
                                       group_blocks=3, rate=.5))
    fastq = tmp_path / "reads.fq.gz"
    fasta = tmp_path / "reads.fna"
    first, second = ((sequence[:80], sequence[160:]) if linear
                     else (sequence[:240], sequence[320:] + sequence[:32]))
    with gzip.open(fastq, "wt") as file:
        for i in range(6):
            file.write(f"@first-{i}\n{first[:45]}\n{first[45:]}\n+\n{'I' * len(first)}\n")
    fasta.write_text("".join(f">second-{i}\n{rev_seq(second)}\n" for i in range(6)))
    output = tmp_path / "restored.fna"
    run = cli("recover", "-e", archive, "--reads", fastq, fasta, "-o", output,
              "--kmer-size", "21")
    assert "1 missing blocks" in run.stdout
    assert list(read_fasta(output)) == list(read_fasta(reference))


def test_32mer_assembly_from_anchor_spanning_blocks(cli, tmp_path):
    sequence = bases(143, 21)
    reference = tmp_path / "reference.fna"
    reference.write_text(f">tiny-blocks\n{sequence}\n")
    reads = tmp_path / "reads.fna"
    reads.write_text(f">read\n{sequence}\n")
    archive = tmp_path / "c.ecc"
    cli("encode", "-g", reference, "-o", archive, "--block-len", "12", "--chunk-size", "6",
        "--group-blocks", "6", "--redundancy", "0", "--ecc-mode", "crc16")
    output = tmp_path / "restored.fna"
    cli("recover", "-e", archive, "--reads", reads, "--kmer-size", "32",
        "--min-kmer-coverage", "1", "-o", output)
    assert list(read_fasta(output)) == list(read_fasta(reference))


def crc8(sequence):
    return block_crc(DNAToBytes(sequence), "crc8")


def test_recovery_corrects_crc_collision_with_erasures(cli, tmp_path):
    block_len = 16
    seq_blocks = [bases(block_len, seed) for seed in range(10)]
    reference = tmp_path / "reference.fna"
    reference.write_text(">one\n" + "".join(seq_blocks) + "\n")
    archive = tmp_path / "reference.ecc"
    archive.write_bytes(encode_archive(read_fasta(reference), block_len=block_len, chunk_size=5,
                                       anchor=4, rate=.4))
    collision = next(candidate for seed in range(1000, 10000)
                     if (candidate := bases(block_len, seed)) != seq_blocks[0]
                     and crc8(candidate) == crc8(seq_blocks[0]))
    rejected = next(candidate for seed in range(10000, 10010)
                    if crc8(candidate := bases(block_len, seed)) != crc8(seq_blocks[1]))
    blocks = tmp_path / "blocks.tsv"
    blocks.write_text("one\t0\t" + collision + "\none\t1\t" + rejected + "\none\t2\t-\n"
                      + "".join(f"one\t{i}\t{seq_blocks[i]}\n" for i in range(3, 10)))
    output = tmp_path / "restored.fna"
    run = cli("recover", "-e", archive, "--blocks", blocks, "-o", output)
    assert "1 missing blocks, 1 CRC-rejected blocks, 6 corrected RS symbols" in run.stdout
    assert list(read_fasta(output)) == list(read_fasta(reference))


def test_recovery_failure_preserves_existing_output(cli, tmp_path):
    reference = tmp_path / "reference.fna"
    reference.write_text(">one\nACGT\n>two\nTTCC\n")
    archive = tmp_path / "reference.ecc"
    cli("encode", "-g", reference, "-o", archive, "--redundancy", "0")
    blocks = tmp_path / "blocks.tsv"
    blocks.write_text("one\t0\tACGT\n")
    output = tmp_path / "restored.fna"
    output.write_text("existing\n")
    assert "Reed–Solomon recovery failed" in cli("recover", "-e", archive, "--blocks", blocks,
                                                 "-o", output, ok=False).stderr
    assert output.read_text() == "existing\n"
    assert not list(tmp_path.glob("restored.fna.tmp.*"))


@pytest.mark.parametrize(("key", "message"), [(b'"id":"wrong","id"', "duplicate"),
                                            (b'"id\\u0000alias"', "NUL")])
def test_archive_rejects_invalid_json_fields(cli, tmp_path, key, message):
    reference = tmp_path / "reference.fna"
    reference.write_text(">one another: word\nACGT\n")
    archive = tmp_path / "reference.ecc"
    cli("encode", "-g", reference, "-o", archive)
    blob = archive.read_bytes()
    end = 12 + int.from_bytes(blob[8:12], "big")
    metadata = blob[12:end].replace(b'"id"', key)
    bad = blob[:8] + len(metadata).to_bytes(4, "big") + metadata + blob[end:-32]
    archive.write_bytes(bad + sha256(bad).digest())
    assert message in cli("info", "-e", archive, ok=False).stderr
