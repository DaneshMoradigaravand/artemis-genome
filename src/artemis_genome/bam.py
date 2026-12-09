"""A small, dependency-free BAM reader (BGZF + optional BAI index).

It decodes what a genome browser needs (position, CIGAR, flags, mapping
quality, sequence, mate and a few tags) and works on every platform,
including Windows where pysam is not available. CRAM is not supported.
"""

from __future__ import annotations

import os
import struct
import zlib
from collections import OrderedDict
from dataclasses import dataclass
from typing import Iterator

_SEQ = "=ACMGRSVTWYHKDBN"
_CIGAR = "MIDNSHP=X"
# CIGAR ops that consume the reference
_REF_OPS = set("MDN=X")


class BamError(ValueError):
    pass


class BgzfReader:
    """Random access to a BGZF file through virtual offsets."""

    def __init__(self, path: str | os.PathLike, cache_blocks: int = 256):
        self._fh = open(path, "rb")
        self._cache: OrderedDict[int, tuple[bytes, int]] = OrderedDict()
        self._cache_size = cache_blocks
        self._block_off = 0  # compressed offset of current block
        self._data = b""
        self._next = 0  # compressed offset of next block
        self._pos = 0  # position within current block's data
        self.seek(0)

    def close(self) -> None:
        self._fh.close()

    def _load(self, coffset: int) -> tuple[bytes, int]:
        hit = self._cache.get(coffset)
        if hit is not None:
            self._cache.move_to_end(coffset)
            return hit
        self._fh.seek(coffset)
        header = self._fh.read(18)
        if len(header) == 0:
            return b"", coffset
        if len(header) < 18 or header[:4] != b"\x1f\x8b\x08\x04":
            raise BamError(f"not a BGZF block at offset {coffset}")
        xlen = struct.unpack("<H", header[10:12])[0]
        # BSIZE lives in the 'BC' extra subfield; standard layout puts it at 16
        extra = header[12:18] + (self._fh.read(xlen - 6) if xlen > 6 else b"")
        bsize = None
        i = 0
        while i + 4 <= len(extra):
            si1, si2, slen = extra[i], extra[i + 1], struct.unpack("<H", extra[i + 2 : i + 4])[0]
            if si1 == 66 and si2 == 67:
                bsize = struct.unpack("<H", extra[i + 4 : i + 6])[0]
            i += 4 + slen
        if bsize is None:
            raise BamError("BGZF block without BSIZE")
        cdata = self._fh.read(bsize - xlen - 19)
        self._fh.read(8)  # CRC32 + ISIZE
        data = zlib.decompress(cdata, -15)
        result = (data, coffset + bsize + 1)
        self._cache[coffset] = result
        if len(self._cache) > self._cache_size:
            self._cache.popitem(last=False)
        return result

    def seek(self, virtual_offset: int) -> None:
        coffset, uoffset = virtual_offset >> 16, virtual_offset & 0xFFFF
        self._block_off = coffset
        self._data, self._next = self._load(coffset)
        self._pos = uoffset

    def tell(self) -> int:
        return (self._block_off << 16) | self._pos

    def read(self, n: int) -> bytes:
        out = []
        while n > 0:
            avail = len(self._data) - self._pos
            if avail <= 0:
                if not self._data and self._pos == 0 and self._next == self._block_off:
                    break
                self._block_off = self._next
                self._data, self._next = self._load(self._next)
                self._pos = 0
                if not self._data:
                    if self._next == self._block_off:  # EOF
                        break
                    continue
                continue
            take = min(avail, n)
            out.append(self._data[self._pos : self._pos + take])
            self._pos += take
            n -= take
        return b"".join(out)


@dataclass(slots=True)
class Alignment:
    name: str
    flag: int
    ref_id: int
    start: int  # 1-based leftmost aligned base
    mapq: int
    cigar: list[tuple[str, int]]
    seq: str
    mate_ref_id: int
    mate_start: int  # 1-based, 0 if none
    tlen: int

    @property
    def end(self) -> int:
        """1-based inclusive rightmost reference base."""
        return self.start + sum(n for op, n in self.cigar if op in _REF_OPS) - 1

    @property
    def is_reverse(self) -> bool:
        return bool(self.flag & 0x10)

    @property
    def is_unmapped(self) -> bool:
        return bool(self.flag & 0x4)

    @property
    def is_paired(self) -> bool:
        return bool(self.flag & 0x1)

    @property
    def is_duplicate(self) -> bool:
        return bool(self.flag & 0x400)

    @property
    def is_secondary(self) -> bool:
        return bool(self.flag & 0x100) or bool(self.flag & 0x800)

    @property
    def cigar_string(self) -> str:
        return "".join(f"{n}{op}" for op, n in self.cigar) or "*"

    def blocks(self) -> list[tuple[int, int]]:
        """Aligned reference blocks (1-based inclusive), split at N and D."""
        out = []
        pos = self.start
        for op, n in self.cigar:
            if op in "M=X":
                out.append((pos, pos + n - 1))
                pos += n
            elif op in "DN":
                pos += n
        return out

    def aligned_pairs(self) -> Iterator[tuple[int, str]]:
        """``(reference_position, read_base)`` for every M/=/X base."""
        rpos, qpos = self.start, 0
        for op, n in self.cigar:
            if op in "M=X":
                for i in range(n):
                    if qpos + i < len(self.seq):
                        yield rpos + i, self.seq[qpos + i]
                rpos += n
                qpos += n
            elif op in "IS":
                qpos += n
            elif op in "DN":
                rpos += n


def reg2bins(beg: int, end: int) -> list[int]:
    """Bins overlapping 0-based half-open [beg, end) (SAM spec)."""
    end -= 1
    bins = [0]
    for shift, offset in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        bins.extend(range(offset + (beg >> shift), offset + (end >> shift) + 1))
    return bins


class BamFile:
    """Open a BAM file; uses ``<file>.bai`` (or ``<file minus .bam>.bai``) when present."""

    def __init__(self, path: str | os.PathLike, index: str | os.PathLike | None = None):
        self.path = str(path)
        self._bgzf = BgzfReader(path)
        if self._bgzf.read(4) != b"BAM\x01":
            raise BamError(f"{path} is not a BAM file")
        l_text = struct.unpack("<i", self._bgzf.read(4))[0]
        self.header_text = self._bgzf.read(l_text).rstrip(b"\x00").decode("utf-8", "replace")
        n_ref = struct.unpack("<i", self._bgzf.read(4))[0]
        self.references: list[tuple[str, int]] = []
        for _ in range(n_ref):
            l_name = struct.unpack("<i", self._bgzf.read(4))[0]
            name = self._bgzf.read(l_name).rstrip(b"\x00").decode()
            length = struct.unpack("<i", self._bgzf.read(4))[0]
            self.references.append((name, length))
        self._first_record = self._bgzf.tell()
        self._ref_index = {name: i for i, (name, _) in enumerate(self.references)}
        self.index = None
        idx = index or next((p for p in (self.path + ".bai", os.path.splitext(self.path)[0] + ".bai") if os.path.exists(p)), None)
        if idx:
            self.index = _read_bai(idx)
        self._unindexed: dict[int, list[Alignment]] | None = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self) -> None:
        self._bgzf.close()

    @property
    def reference_names(self) -> list[str]:
        return [n for n, _ in self.references]

    @property
    def read_groups(self) -> list[str]:
        return [f.split(":", 1)[1] for line in self.header_text.splitlines() if line.startswith("@RG") for f in line.split("\t") if f.startswith("ID:")]

    def reference_id(self, name: str) -> int:
        if name not in self._ref_index:
            raise KeyError(f"reference {name!r} not in BAM; has {self.reference_names}")
        return self._ref_index[name]

    # ---- records --------------------------------------------------------
    def _read_record(self) -> Alignment | None:
        raw = self._bgzf.read(4)
        if len(raw) < 4:
            return None
        (block_size,) = struct.unpack("<i", raw)
        b = self._bgzf.read(block_size)
        if len(b) < block_size:
            return None
        ref_id, pos, l_name, mapq, _bin, n_cig, flag, l_seq, mref, mpos, tlen = struct.unpack_from("<iiBBHHHiiii", b, 0)
        o = 32
        name = b[o : o + l_name - 1].decode()
        o += l_name
        cig = struct.unpack_from(f"<{n_cig}I", b, o)
        o += 4 * n_cig
        cigar = [(_CIGAR[c & 0xF], c >> 4) for c in cig]
        packed = b[o : o + (l_seq + 1) // 2]
        seq = "".join(_SEQ[x >> 4] + _SEQ[x & 0xF] for x in packed)[:l_seq]
        return Alignment(name, flag, ref_id, pos + 1, mapq, cigar, seq, mref, mpos + 1 if mpos >= 0 else 0, tlen)

    def __iter__(self) -> Iterator[Alignment]:
        self._bgzf.seek(self._first_record)
        while (rec := self._read_record()) is not None:
            yield rec

    def fetch(self, reference: str, start: int = 1, end: int | None = None) -> Iterator[Alignment]:
        """Mapped alignments overlapping 1-based inclusive ``start..end``."""
        rid = self.reference_id(reference)
        end = end if end is not None else self.references[rid][1]
        if self.index is None:
            if self._unindexed is None:
                self._unindexed = {}
                for rec in self:
                    if rec.ref_id >= 0 and not rec.is_unmapped:
                        self._unindexed.setdefault(rec.ref_id, []).append(rec)
            for rec in self._unindexed.get(rid, []):
                if rec.start > end:
                    break
                if rec.end >= start:
                    yield rec
            return
        bins, linear = self.index[rid] if rid < len(self.index) else ({}, [])
        min_off = linear[min((start - 1) >> 14, len(linear) - 1)] if linear else 0
        chunks = sorted(c for bn in reg2bins(start - 1, end) for c in bins.get(bn, ()) if c[1] > min_off)
        merged: list[list[int]] = []
        for beg, stop in chunks:
            if merged and beg <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], stop)
            else:
                merged.append([max(beg, min_off), stop])
        for beg, stop in merged:
            self._bgzf.seek(beg)
            while self._bgzf.tell() < stop:
                rec = self._read_record()
                if rec is None or rec.ref_id != rid or rec.start > end:
                    break
                if not rec.is_unmapped and rec.end >= start:
                    yield rec

    def coverage(self, reference: str, start: int, end: int, bins: int | None = None, *, skip_duplicates: bool = True) -> list[float]:
        """Mean read depth in ``bins`` equal bins over ``start..end`` (per base if bins is None)."""
        n = end - start + 1
        depth = [0] * (n + 1)
        for rec in self.fetch(reference, start, end):
            if skip_duplicates and (rec.is_duplicate or rec.is_secondary):
                continue
            for a, b in rec.blocks():
                a, b = max(a, start), min(b, end)
                if a <= b:
                    depth[a - start] += 1
                    depth[b - start + 1] -= 1
        run, per_base = 0, []
        for d in depth[:-1]:
            run += d
            per_base.append(run)
        if bins is None or bins >= n:
            return [float(x) for x in per_base]
        size = n / bins
        return [sum(per_base[int(i * size) : max(int(i * size) + 1, int((i + 1) * size))]) / max(1, int((i + 1) * size) - int(i * size)) for i in range(bins)]


def _read_bai(path: str) -> list[tuple[dict[int, list[tuple[int, int]]], list[int]]]:
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:4] != b"BAI\x01":
        raise BamError(f"{path} is not a BAI index")
    (n_ref,) = struct.unpack_from("<i", data, 4)
    o = 8
    out = []
    for _ in range(n_ref):
        (n_bin,) = struct.unpack_from("<i", data, o)
        o += 4
        bins: dict[int, list[tuple[int, int]]] = {}
        for _ in range(n_bin):
            bn, n_chunk = struct.unpack_from("<Ii", data, o)
            o += 8
            chunks = [struct.unpack_from("<QQ", data, o + 16 * k) for k in range(n_chunk)]
            o += 16 * n_chunk
            if bn != 37450:  # pseudo-bin with mapping statistics
                bins[bn] = chunks
        (n_intv,) = struct.unpack_from("<i", data, o)
        o += 4
        linear = list(struct.unpack_from(f"<{n_intv}Q", data, o))
        o += 8 * n_intv
        out.append((bins, linear))
    return out
