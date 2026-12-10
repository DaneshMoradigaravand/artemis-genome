"""Write small, unindexed BAM files for tests (no pysam needed)."""

import random
import struct
import zlib

_CIG = "MIDNSHP=X"
_NT = "=ACMGRSVTWYHKDBN"


def _bgzf_block(data: bytes) -> bytes:
    comp = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = comp.compress(data) + comp.flush()
    bsize = len(cdata) + 25
    header = b"\x1f\x8b\x08\x04" + b"\0" * 4 + b"\0\xff" + struct.pack("<H", 6) + b"BC" + struct.pack("<HH", 2, bsize)
    return header + cdata + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


def write_bam(path, ref_name, ref_len, reads, header_extra=""):
    """``reads``: dicts with name, pos (1-based), cigar [(op, n)], seq, and
    optional flag, mapq, rg, qual, mate_pos, tlen."""
    text = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{ref_name}\tLN:{ref_len}\n{header_extra}".encode()
    out = b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", 1)
    name = ref_name.encode() + b"\0"
    out += struct.pack("<i", len(name)) + name + struct.pack("<i", ref_len)
    for r in sorted(reads, key=lambda r: r["pos"]):
        rn = r["name"].encode() + b"\0"
        seq = r["seq"].upper()
        cig = b"".join(struct.pack("<I", n << 4 | _CIG.index(op)) for op, n in r["cigar"])
        packed = bytearray()
        for i in range(0, len(seq), 2):
            hi = _NT.index(seq[i])
            lo = _NT.index(seq[i + 1]) if i + 1 < len(seq) else 0
            packed.append(hi << 4 | lo)
        qual = bytes(r.get("qual", [30] * len(seq)))
        aux = b""
        if r.get("rg"):
            aux += b"RGZ" + r["rg"].encode() + b"\0"
        aux += b"NMC" + bytes([r.get("nm", 0)])
        mate = r.get("mate_pos", 0)
        core = struct.pack("<iiBBHHHiiii", 0, r["pos"] - 1, len(rn), r.get("mapq", 60), 4680, len(r["cigar"]),
                           r.get("flag", 0), len(seq), 0 if mate else -1, mate - 1 if mate else -1, r.get("tlen", 0))
        rec = core + rn + cig + bytes(packed) + qual + aux
        out += struct.pack("<i", len(rec)) + rec
    with open(path, "wb") as fh:
        for i in range(0, len(out), 60000):
            fh.write(_bgzf_block(out[i : i + 60000]))
        fh.write(_bgzf_block(b""))


def snp_dataset(path, length=2000, snp_at=1000, seed=3):
    """A random genome and 50 bp reads tiling it; 80% of reads over
    ``snp_at`` carry a different base, one read has a 2 bp insertion, one a
    3 bp deletion, one is a duplicate and two read groups alternate."""
    rnd = random.Random(seed)
    genome = "".join(rnd.choice("ACGT") for _ in range(length))
    alt = {"A": "G", "C": "T", "G": "A", "T": "C"}[genome[snp_at - 1]]
    reads = []
    k = 0
    for start in range(1, length - 50, 7):
        seq = list(genome[start - 1 : start + 49])
        if start <= snp_at < start + 50 and k % 5 != 0:
            seq[snp_at - start] = alt
        k += 1
        reads.append({"name": f"r{k}", "pos": start, "cigar": [("M", 50)], "seq": "".join(seq),
                      "flag": 16 if k % 2 else 0, "mapq": 60 if k % 3 else 5, "rg": "lib1" if k % 2 else "lib2"})
    s = genome[299:349]
    reads.append({"name": "ins", "pos": 300, "cigar": [("M", 20), ("I", 2), ("M", 30)], "seq": s[:20] + "TT" + s[20:], "rg": "lib1"})
    reads.append({"name": "del", "pos": 400, "cigar": [("M", 20), ("D", 3), ("M", 30)], "seq": genome[399:419] + genome[422:452], "rg": "lib1"})
    reads.append({"name": "dup", "pos": 500, "cigar": [("M", 50)], "seq": genome[499:549], "flag": 1024, "rg": "lib1"})
    write_bam(path, "chr", length, reads, "@RG\tID:lib1\n@RG\tID:lib2\n")
    return genome, alt
