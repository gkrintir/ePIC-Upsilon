#!/usr/bin/env python3
"""Fast uproot + C++17 full-kinematics Bethe–Heitler RNTuple reader.

Reads only the 38 required RNTuple columns over HTTPS byte-range requests (or
from a local cache directory), evaluates Yee dielectron reconstruction and all
kinematic/t-estimator observables in C++17 (sharing macros/ElectronFinder.C),
and writes both bh_template.py-compatible 1D mass templates (for proton-tagged
and inclusive selections simultaneously) and compact candidate caches.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import ctypes
import hashlib
import json
import multiprocessing
import os
import queue
import re
from shutil import copyfileobj
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any
from urllib.request import urlopen

import awkward as ak
import numpy as np
import uproot
import urllib3
import xxhash

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from inputs.list_bh_files import HELICITIES, SETTINGS, file_urls, sample_name
from production.bh_template import (
    EDGES,
    W_MAX,
    foam_weights,
    metadata_ids,
    selection_bins,
    verify_chunk_identity,
)

CALOS = ("EcalBarrel", "EcalEndcapN", "EcalEndcapP")


class YeeBHEventOut(ctypes.Structure):
    _fields_ = [
        ("valid", ctypes.c_int32),
        ("tagged", ctypes.c_int32),
        ("topology", ctypes.c_int32),
        ("ntracks_central", ctypes.c_int32),
        ("ntracks_tagger", ctypes.c_int32),
        ("mass", ctypes.c_double),
        ("pt", ctypes.c_double),
        ("y", ctypes.c_double),
        ("w", ctypes.c_double),
        ("q2", ctypes.c_double),
        ("epz", ctypes.c_double),
        ("proton_p", ctypes.c_double),
        ("eplus_pt", ctypes.c_double),
        ("eplus_eta", ctypes.c_double),
        ("eminus_pt", ctypes.c_double),
        ("eminus_eta", ctypes.c_double),
        ("scat_pt", ctypes.c_double),
        ("scat_eta", ctypes.c_double),
        ("scat_e", ctypes.c_double),
        ("t_ex", ctypes.c_double),
        ("t_babe", ctypes.c_double),
        ("t_exbabe", ctypes.c_double),
        ("t_proj", ctypes.c_double),
        ("proj_scale", ctypes.c_double),
    ]


EVENT_DTYPE = np.dtype(
    [
        ("valid", np.int32),
        ("tagged", np.int32),
        ("topology", np.int32),
        ("ntracks_central", np.int32),
        ("ntracks_tagger", np.int32),
        ("mass", np.float64),
        ("pt", np.float64),
        ("y", np.float64),
        ("w", np.float64),
        ("q2", np.float64),
        ("epz", np.float64),
        ("proton_p", np.float64),
        ("eplus_pt", np.float64),
        ("eplus_eta", np.float64),
        ("eminus_pt", np.float64),
        ("eminus_eta", np.float64),
        ("scat_pt", np.float64),
        ("scat_eta", np.float64),
        ("scat_e", np.float64),
        ("t_ex", np.float64),
        ("t_babe", np.float64),
        ("t_exbabe", np.float64),
        ("t_proj", np.float64),
        ("proj_scale", np.float64),
    ],
    align=True,
)

CANDIDATE_FIELDS = (
    "tagged",
    "topology",
    "ntracks_central",
    "ntracks_tagger",
    "mass",
    "pt",
    "y",
    "w",
    "q2",
    "epz",
    "proton_p",
    ("eplus_pt", "reco_ePlus_pT"),
    ("eplus_eta", "reco_ePlus_eta"),
    ("eminus_pt", "reco_decay_eMinus_pT"),
    ("eminus_eta", "reco_decay_eMinus_eta"),
    ("scat_pt", "reco_scat_eMinus_pT"),
    ("scat_eta", "reco_scat_eMinus_eta"),
    ("scat_e", "reco_scat_eMinus_E"),
    ("t_ex", "reco_t_eX"),
    ("t_babe", "reco_t_BABE"),
    ("t_exbabe", "reco_t_eXBABE"),
    ("t_proj", "reco_t_proj"),
    "proj_scale",
)

_LIB_CACHE = None


def load_cpp_kernel():
    """Compile production/bh_full_kinematics.cpp into the system temp directory."""
    global _LIB_CACHE
    if _LIB_CACHE is not None:
        return _LIB_CACHE
    if ctypes.sizeof(YeeBHEventOut) != EVENT_DTYPE.itemsize:
        raise RuntimeError(
            f"C/NumPy struct layout mismatch: {ctypes.sizeof(YeeBHEventOut)} vs {EVENT_DTYPE.itemsize}"
        )
    prod_dir = Path(__file__).resolve().parent
    cpp_src = prod_dir / "bh_full_kinematics.cpp"
    ele_src = prod_dir / "macros/ElectronFinder.C"
    digest = hashlib.sha256(cpp_src.read_bytes() + b"\0" + ele_src.read_bytes()).hexdigest()[:16]
    so_path = Path(tempfile.gettempdir()) / f"epic_upsilon_bh_full_{digest}.so"
    if not so_path.is_file():
        tmp_so = so_path.with_suffix(f".{os.getpid()}.tmp.so")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "-Wall",
                "-Wextra",
                f"-I{prod_dir}",
                str(cpp_src),
                "-o",
                str(tmp_so),
            ],
            check=True,
        )
        os.replace(tmp_so, so_path)
    lib = ctypes.CDLL(str(so_path))
    lib.yee_bh_reconstruct_chunk.restype = ctypes.c_int
    _LIB_CACHE = lib
    return lib


def _csr(arr, dtype):
    counts = np.asarray(ak.num(arr, axis=1), dtype=np.int64)
    offsets = np.empty(len(counts) + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(counts, out=offsets[1:])
    flat = np.ascontiguousarray(ak.to_numpy(ak.flatten(arr, axis=1)), dtype=dtype)
    if flat.shape != (int(offsets[-1]),):
        raise ValueError("CSR flatten length mismatch")
    # Supply a valid non-null pointer even when flat is empty.
    buf = flat if flat.size > 0 else np.zeros(1, dtype=dtype)
    return offsets, buf


def _ptr(arr, ctype):
    return arr.ctypes.data_as(ctypes.POINTER(ctype))


def https_url(xrootd_url: str) -> str:
    return xrootd_url.replace("root://", "https://", 1).replace(":8443//", ":8443/", 1)


_HTTP_POOL = None
_HTTP_POOL_PID = None
_HTTP_POOL_LOCK = threading.Lock()
_HEADER_CACHE: dict[int, object] = {}
_HEADER_LOCK = threading.Lock()

_CONTENT_RANGE_RE = re.compile(rb"content-range:\s*bytes\s+(\d+)-(\d+)/(\d+|\*)", re.IGNORECASE)
_BOUNDARY_RE = re.compile(r'boundary=(?:"([^"]+)"|([^\s;]+))', re.IGNORECASE)


def _get_http_pool(maxsize: int = 4) -> urllib3.PoolManager:
    global _HTTP_POOL, _HTTP_POOL_PID
    pid = os.getpid()
    if _HTTP_POOL is None or _HTTP_POOL_PID != pid:
        with _HTTP_POOL_LOCK:
            if _HTTP_POOL is None or _HTTP_POOL_PID != pid:
                _HTTP_POOL = urllib3.PoolManager(
                    num_pools=4,
                    maxsize=maxsize,
                    block=True,
                    retries=urllib3.Retry(
                        total=3,
                        backoff_factor=0.3,
                        status_forcelist=(500, 502, 503, 504),
                    ),
                )
                _HTTP_POOL_PID = pid
    return _HTTP_POOL


def _parse_range_response(
    status: int, headers, body: bytes
) -> tuple[list[tuple[int, int, bytes]], int | None]:
    """Parse RFC 7233 single-range or multipart/byteranges HTTP responses."""
    if status == 200:
        return [(0, len(body), body)], len(body)
    if status != 206:
        raise RuntimeError(f"Unexpected HTTP status {status} on byte-range GET")

    ctype = headers.get("Content-Type", "") or ""
    if "multipart/byteranges" not in ctype.lower():
        cr = headers.get("Content-Range", "") or ""
        m = _CONTENT_RANGE_RE.search(f"Content-Range: {cr}".encode("latin1"))
        if not m:
            raise RuntimeError(f"Missing Content-Range on 206 response: {cr!r}")
        start, end = int(m.group(1)), int(m.group(2))
        tot = None if m.group(3) == b"*" else int(m.group(3))
        expected_len = end - start + 1
        if len(body) < expected_len:
            raise RuntimeError(f"Truncated 206 body: got {len(body)} < {expected_len}")
        return [(start, end + 1, body[:expected_len])], tot

    bm = _BOUNDARY_RE.search(ctype)
    if not bm:
        raise RuntimeError(f"Missing multipart boundary in Content-Type: {ctype!r}")
    boundary = (bm.group(1) or bm.group(2)).encode("latin1")
    delim = b"--" + boundary

    parts: list[tuple[int, int, bytes]] = []
    total_bytes: int | None = None
    pos = 0
    n = len(body)
    while pos < n:
        idx = body.find(delim, pos)
        if idx < 0:
            break
        after_delim = idx + len(delim)
        if body[after_delim : after_delim + 2] == b"--":
            break
        hdr_end = body.find(b"\r\n\r\n", after_delim)
        sep_len = 4
        if hdr_end < 0:
            hdr_end = body.find(b"\n\n", after_delim)
            sep_len = 2
        if hdr_end < 0:
            raise RuntimeError("Malformed multipart/byteranges part header")
        hdr_bytes = body[after_delim:hdr_end]
        m = _CONTENT_RANGE_RE.search(hdr_bytes)
        if not m:
            raise RuntimeError(f"Multipart part missing Content-Range: {hdr_bytes!r}")
        start, end = int(m.group(1)), int(m.group(2))
        if m.group(3) != b"*":
            total_bytes = int(m.group(3))
        data_start = hdr_end + sep_len
        data_end = data_start + (end - start + 1)
        if data_end > n:
            raise RuntimeError(f"Truncated multipart payload: {data_end} > {n}")
        parts.append((start, end + 1, body[data_start:data_end]))
        pos = data_end

    if not parts:
        raise RuntimeError("No parts decoded from multipart/byteranges response")
    return parts, total_bytes


def _coalesce_ranges(
    ranges: list[tuple[int, int]], max_gap: int = 4096, max_merged: int = 524288
) -> list[tuple[int, int]]:
    if not ranges:
        return []
    ordered = sorted((int(s), int(e)) for s, e in ranges if e > s)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe + max_gap and (max(pe, e) - ps) <= max_merged:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


class MultipartKeepAliveHTTPSource(uproot.source.chunk.Source):
    """Keep-alive urllib3 HTTP source with head/tail prefetch and RFC 7233 multipart GET."""

    HEAD_BYTES = 98304
    TAIL_BYTES = 262144
    MAX_RANGES_PER_GET = 20

    def __init__(self, file_path: str, **options):
        super().__init__()
        self._file_path = file_path
        self._timeout = float(options.get("timeout") or 60.0)
        self._buffers: list[tuple[int, int, bytes]] = []
        self._closed = False
        self._prefetch_head_and_tail()

    def _request_ranges(self, range_spec: str) -> tuple[list[tuple[int, int, bytes]], int | None]:
        pool = _get_http_pool()
        resp = pool.request(
            "GET",
            self._file_path,
            headers={"Range": f"bytes={range_spec}"},
            timeout=self._timeout,
        )
        self._num_requests += 1
        parts, total = _parse_range_response(resp.status, resp.headers, resp.data)
        self._num_requested_bytes += sum(e - s for s, e, _ in parts)
        return parts, total

    def _prefetch_head_and_tail(self) -> None:
        parts, total = self._request_ranges(f"0-{self.HEAD_BYTES - 1}, -{self.TAIL_BYTES}")
        if total is None:
            # Fallback single-range probe if server omitted total length
            p0, total = self._request_ranges(f"0-{self.HEAD_BYTES - 1}")
            parts.extend(p0)
        if total is None:
            raise RuntimeError(f"Could not determine Content-Length for {self._file_path}")
        self._num_bytes = int(total)
        self._buffers.extend(parts)

    def _lookup(self, start: int, stop: int) -> bytes | None:
        for bs, be, bdata in self._buffers:
            if bs <= start and stop <= be:
                return bdata[start - bs : stop - bs]
        return None

    def chunk(self, start: int, stop: int) -> uproot.source.chunk.Chunk:
        start, stop = int(start), int(stop)
        self._num_requested_chunks += 1
        hit = self._lookup(start, stop)
        if hit is None:
            fetch_start = start
            fetch_stop = stop
            if (stop - start) < 16384 and self._num_bytes is not None:
                fetch_start = max(0, start - 4096)
                fetch_stop = min(self._num_bytes, max(stop, start + 16384))
            parts, _ = self._request_ranges(f"{fetch_start}-{fetch_stop - 1}")
            self._buffers.extend(parts)
            hit = self._lookup(start, stop)
            if hit is None:
                p_exact, _ = self._request_ranges(f"{start}-{stop - 1}")
                self._buffers.extend(p_exact)
                hit = self._lookup(start, stop)
        if hit is None:
            raise RuntimeError(f"Failed to satisfy byte range [{start}, {stop}) for {self._file_path}")
        return uproot.source.chunk.Chunk(
            self, start, stop, uproot.source.futures.TrivialFuture(hit)
        )

    def chunks(
        self, ranges: list[tuple[int, int]], notifications: queue.Queue
    ) -> list[uproot.source.chunk.Chunk]:
        if not ranges:
            return []
        self._num_requested_chunks += len(ranges)
        missing = [(int(s), int(e)) for s, e in ranges if self._lookup(int(s), int(e)) is None]
        if missing:
            coalesced = _coalesce_ranges(missing)
            for i in range(0, len(coalesced), self.MAX_RANGES_PER_GET):
                batch = coalesced[i : i + self.MAX_RANGES_PER_GET]
                spec = ", ".join(f"{s}-{e - 1}" for s, e in batch)
                parts, _ = self._request_ranges(spec)
                self._buffers.extend(parts)
        out_chunks = []
        for s, e in ranges:
            s_i, e_i = int(s), int(e)
            ch = self.chunk(s_i, e_i)
            notifications.put(ch)
            out_chunks.append(ch)
        return out_chunks

    @property
    def closed(self) -> bool:
        return self._closed

    def __enter__(self):
        return self

    def __exit__(self, exception_type, exception_value, traceback):
        self._closed = True
        self._buffers.clear()


REQUIRED_FIELD_PATHS: tuple[tuple[str, ...], ...] = (
    ("GPStringKeys",),
    ("GPStringValues",),
    ("CentralCKFTracks", "momentum", "x"),
    ("B0TrackerCKFTracks", "momentum", "x"),
    ("ReconstructedChargedParticles", "momentum", "x"),
    ("ReconstructedChargedParticles", "momentum", "y"),
    ("ReconstructedChargedParticles", "momentum", "z"),
    ("ReconstructedChargedParticles", "charge"),
    ("ReconstructedChargedParticles", "tracks_begin"),
    ("ReconstructedChargedParticles", "tracks_end"),
    ("_ReconstructedChargedParticles_tracks", "collectionID"),
    ("_ReconstructedChargedParticles_tracks", "index"),
    ("TaggerTrackerReconstructedParticles", "momentum", "x"),
    ("TaggerTrackerReconstructedParticles", "momentum", "y"),
    ("TaggerTrackerReconstructedParticles", "momentum", "z"),
    ("EcalBarrelClusters", "energy"),
    ("_EcalBarrelTrackClusterMatches_track", "collectionID"),
    ("_EcalBarrelTrackClusterMatches_track", "index"),
    ("_EcalBarrelTrackClusterMatches_cluster", "collectionID"),
    ("_EcalBarrelTrackClusterMatches_cluster", "index"),
    ("EcalEndcapNClusters", "energy"),
    ("_EcalEndcapNTrackClusterMatches_track", "collectionID"),
    ("_EcalEndcapNTrackClusterMatches_track", "index"),
    ("_EcalEndcapNTrackClusterMatches_cluster", "collectionID"),
    ("_EcalEndcapNTrackClusterMatches_cluster", "index"),
    ("EcalEndcapPClusters", "energy"),
    ("_EcalEndcapPTrackClusterMatches_track", "collectionID"),
    ("_EcalEndcapPTrackClusterMatches_track", "index"),
    ("_EcalEndcapPTrackClusterMatches_cluster", "collectionID"),
    ("_EcalEndcapPTrackClusterMatches_cluster", "index"),
    ("ForwardRomanPotRecParticles", "energy"),
    ("ForwardRomanPotRecParticles", "momentum", "x"),
    ("ForwardRomanPotRecParticles", "momentum", "y"),
    ("ForwardRomanPotRecParticles", "momentum", "z"),
    ("ForwardOffMRecParticles", "energy"),
    ("ForwardOffMRecParticles", "momentum", "x"),
    ("ForwardOffMRecParticles", "momentum", "y"),
    ("ForwardOffMRecParticles", "momentum", "z"),
)


class _SelectiveColumnListReader:
    """Skip unused ColumnPageListFrames in O(1) per column while parsing needed columns."""

    def __init__(self, keep_cols: set[int]):
        from uproot.models import RNTuple as mrnt

        self.keep_cols = keep_cols
        self.mrnt = mrnt
        self.col_reader = mrnt.ColumnPageListFrameReader()

    def read(self, chunk, cursor, context):
        mrnt = self.mrnt
        local_cursor = cursor.copy()
        num_bytes = local_cursor.field(chunk, mrnt._rntuple_frame_size_format, context)
        if num_bytes >= 0:
            raise RuntimeError(f"Expected negative RNTuple list frame size; got {num_bytes}")
        num_items = local_cursor.field(chunk, mrnt._rntuple_frame_num_items_format, context)
        cursor.skip(-num_bytes)
        out = [None] * num_items
        keep = self.keep_cols
        sz_fmt = mrnt._rntuple_frame_size_format
        sz_len = sz_fmt.size
        for col_i in range(num_items):
            if col_i in keep:
                out[col_i] = self.col_reader.read(chunk, local_cursor, context)
            else:
                nb = local_cursor.field(chunk, sz_fmt, context)
                if nb >= 0:
                    raise RuntimeError(f"Expected negative ColumnPageListFrame size; got {nb}")
                local_cursor.skip(-nb - sz_len)
        return out


class _SelectivePageLink:
    """RNTuple PageLink envelope reader restricted to the 38 YeeBH leaf columns."""

    def __init__(self, keep_cols: set[int]):
        from uproot.models import RNTuple as mrnt

        self.mrnt = mrnt
        self.list_cluster_summaries = mrnt.ListFrameReader(
            mrnt.RecordFrameReader(mrnt.ClusterSummaryReader())
        )
        self.nested_page_locations = mrnt.ListFrameReader(_SelectiveColumnListReader(keep_cols))

    def read(self, chunk, cursor, context, expected_header_checksum: int):
        mrnt = self.mrnt
        out = mrnt.MetaData("PageLink")
        out.env_header = mrnt._envelop_header(chunk, cursor, context)
        if out.env_header["env_type_id"] != uproot.const.RNTupleEnvelopeType.PAGELIST:
            raise RuntimeError(f"Unexpected RNTuple PAGELIST type: {out.env_header['env_type_id']}")
        out.header_checksum = cursor.field(chunk, mrnt._rntuple_checksum_format, context)
        if out.header_checksum != expected_header_checksum:
            raise RuntimeError("RNTuple PAGELIST header_checksum mismatch")
        out.cluster_summaries = self.list_cluster_summaries.read(chunk, cursor, context)
        out.pagelinklist = self.nested_page_locations.read(chunk, cursor, context)
        out.checksum = cursor.field(chunk, mrnt._rntuple_checksum_format, context)
        cs_size = mrnt._rntuple_checksum_format.size
        if out.checksum != xxhash.xxh3_64_intdigest(chunk.raw_data[:-cs_size]):
            raise RuntimeError("RNTuple PAGELIST xxh3_64 checksum mismatch")
        return out


class _PreloadedField:
    def __init__(self, arr):
        self._arr = arr

    def array(self):
        return self._arr


class _PreloadedEventsProxy:
    def __init__(self, num_entries: int, arrays_map: dict[tuple[str, ...], Any]):
        self.num_entries = num_entries
        self._map = arrays_map

    def __getitem__(self, key: str) -> _PreloadedField:
        return _PreloadedField(self._map[(key,)])


def _read_all_required_fields(rntuple_obj) -> dict[tuple[str, ...], Any]:
    """Read all 38 YeeBH leaf columns using an xxh3_64-verified schema plan."""
    from uproot.behaviors import RNTuple as brnt

    nt = rntuple_obj.ntuple
    if not nt._header_chunk_ready:
        nt._prepare_header_chunk()
    digest = xxhash.xxh3_64_intdigest(nt._header_chunk.raw_data[:-8])

    with _HEADER_LOCK:
        plan = _HEADER_CACHE.get(digest)
        if plan is None:
            hdr = nt.header
            if getattr(hdr, "checksum", None) != digest:
                raise RuntimeError("RNTuple header checksum mismatch")
            footer0 = nt.footer
            if footer0.extension_links.field_records or footer0.extension_links.column_records:
                plan = None
            else:
                _ = nt.column_records
                specs = {}
                target_col_indices: set[int] = set()
                needed_cols: set[int] = set()
                for fpath in REQUIRED_FIELD_PATHS:
                    sf = rntuple_obj
                    for part in fpath:
                        sf = sf[part]
                    form, field_path = sf.to_akform()
                    tcols: list[str] = []
                    brnt._recursive_find(form, tcols)
                    specs[fpath] = (form, field_path, sf.name, tuple(tcols))
                    for key in tcols:
                        if "column" in key:
                            c_idx = int(key.split("-")[1])
                            target_col_indices.add(c_idx)
                            needed_cols.add(c_idx)
                            fid = nt.column_records[c_idx].field_id
                            for cr in nt._column_records_dict[fid]:
                                needed_cols.add(cr.idx)
                                needed_cols.add(nt.get_field_metadata(cr.idx).ncol)
                plan = {
                    "digest": digest,
                    "header": hdr,
                    "field_records": list(nt.field_records),
                    "column_records": list(nt.column_records),
                    "column_records_dict": dict(nt._column_records_dict),
                    "field_metadata_cache": dict(nt._field_metadata_cache),
                    "specs": specs,
                    "target_col_indices": tuple(sorted(target_col_indices)),
                    "needed_cols": needed_cols,
                    "pagelink_reader": _SelectivePageLink(needed_cols),
                }
                _HEADER_CACHE[digest] = plan

    if plan is not None:
        nt._header = plan["header"]
        footer = nt.footer  # asserts footer.header_checksum == plan["header"].checksum
        if not footer.extension_links.field_records and not footer.extension_links.column_records:
            nt._field_records = plan["field_records"]
            nt._column_records = plan["column_records"]
            nt._column_records_dict_ = plan["column_records_dict"]
            nt._field_metadata_cache = dict(plan["field_metadata_cache"])
            if not nt._page_list_envelopes:
                envelopes = []
                ctx: dict[str, Any] = {}
                pl_reader = plan["pagelink_reader"]
                for record in footer.cluster_group_records:
                    link = record.page_list_link
                    decomp_chunk, cursor = nt.read_locator(link.locator, link.env_uncomp_size)
                    envelopes.append(pl_reader.read(decomp_chunk, cursor, ctx, digest))
                nt._page_list_envelopes = envelopes

            # Coalesce and prefetch all byte ranges for needed_cols in one burst.
            ranges = set()
            for linklist in nt.page_link_list:
                for col_idx in plan["target_col_indices"]:
                    c = col_idx
                    if c < len(linklist) and linklist[c] is not None and linklist[c].suppressed:
                        rel_crs = nt._column_records_dict[nt.column_records[c].field_id]
                        c = next(
                            cr.idx
                            for cr in rel_crs
                            if linklist[cr.idx] is not None and not linklist[cr.idx].suppressed
                        )
                    fm = nt.get_field_metadata(c)
                    if fm.ncol < len(linklist) and linklist[fm.ncol] is not None:
                        for page_desc in linklist[fm.ncol].pages:
                            loc = page_desc.locator
                            ranges.add((int(loc.offset), int(loc.offset + loc.num_bytes)))
            _prefetch_sorted_ranges(nt.file.source, sorted(ranges))

            clusters = nt.cluster_summaries
            n_clusters = len(clusters)
            total_entries = int(sum(c.num_entries for c in clusters))
            nt._num_entries = total_entries

            raw_cols = {}
            for c_idx in plan["target_col_indices"]:
                n_pad = max(nt.column_records[c_idx].first_element_index, 0)
                raw_cols[c_idx] = nt.read_cluster_range(
                    c_idx, 0, n_clusters, missing_element_padding=n_pad
                )

            out_arrays = {}
            for fpath, (form, field_path, leaf_name, tcols) in plan["specs"].items():
                container = {}
                for key in tcols:
                    if "column" in key:
                        c_idx = int(key.split("-")[1])
                        # Copy buffer view only when _fill_container_dict mutates or wraps
                        buf = raw_cols[c_idx]
                        brnt._fill_container_dict(
                            container,
                            buf.copy() if "cardinality" in key else buf,
                            key,
                            nt.column_records[c_idx].type,
                            None,
                        )
                arr = ak.from_buffers(form, total_entries, container, backend="cpu")
                if field_path is not None:
                    for part in field_path[:-1]:
                        arr = arr[part]
                out_arrays[fpath] = arr[leaf_name]
            return out_arrays

    # Fallback path when schema extensions are present.
    subfields = {}
    for fpath in REQUIRED_FIELD_PATHS:
        sf = rntuple_obj
        for part in fpath:
            sf = sf[part]
        subfields[fpath] = sf
    _prefetch_rntuple_fields_fallback(rntuple_obj, list(subfields.values()))
    return {fpath: sf.array() for fpath, sf in subfields.items()}


def _prefetch_sorted_ranges(src, sorted_ranges: list[tuple[int, int]]) -> None:
    if not sorted_ranges:
        return
    if isinstance(src, MultipartKeepAliveHTTPSource):
        src.chunks(sorted_ranges, notifications=queue.Queue())
        return
    if hasattr(src, "_fs") and hasattr(src._fs, "close"):
        src._fs.close = lambda *a, **k: None
    chunks = src.chunks(sorted_ranges, notifications=queue.Queue())
    cache = {}
    for ch in chunks:
        _ = ch.raw_data
        cache[(int(ch.start), int(ch.stop))] = ch
    orig_chunk = src.chunk

    def fast_chunk(start, stop):
        hit = cache.get((int(start), int(stop)))
        if hit is not None:
            return hit
        for (cs, ce), cobj in cache.items():
            if cs <= start and stop <= ce:
                sub = cobj.raw_data[start - cs : stop - cs]
                return uproot.source.chunk.Chunk(
                    src, start, stop, uproot.source.futures.TrivialFuture(sub)
                )
        return orig_chunk(start, stop)

    src.chunk = fast_chunk


def _prefetch_rntuple_fields_fallback(rntuple_obj, subfields):
    nt = rntuple_obj.ntuple
    col_indices = set()
    for sf in subfields:
        form, _ = sf.to_akform()
        for match in re.findall(r"column-(\d+)", form.to_json()):
            col_indices.add(int(match))
    ranges = set()
    for linklist in nt.page_link_list:
        for col_idx in col_indices:
            c = col_idx
            if c < len(linklist) and linklist[c].suppressed:
                rel_crs = nt._column_records_dict[nt.column_records[c].field_id]
                c = next(cr.idx for cr in rel_crs if not linklist[cr.idx].suppressed)
            fm = nt.get_field_metadata(c)
            if fm.ncol < len(linklist):
                for page_desc in linklist[fm.ncol].pages:
                    loc = page_desc.locator
                    ranges.add((int(loc.offset), int(loc.offset + loc.num_bytes)))
    _prefetch_sorted_ranges(nt.file.source, sorted(ranges))


def evaluate_open_root(root, url: str, setting: str):
    """Evaluate all 1,000 events of an open uproot RNTuple directory."""
    lib = load_cpp_kernel()
    events = root["events"]
    arrays_map = _read_all_required_fields(events)
    n = int(events.num_entries)
    if n != 1000:
        raise ValueError(f"Expected a complete 1,000-event RECO chunk; found {n} entries in {url}")
    verify_chunk_identity(root["runs"], url, n)
    ids = metadata_ids(root)

    weights = foam_weights(_PreloadedEventsProxy(n, arrays_map))

    central_counts = np.ascontiguousarray(
        ak.num(arrays_map[("CentralCKFTracks", "momentum", "x")], axis=1), dtype=np.int64
    )
    b0_counts = np.ascontiguousarray(
        ak.num(arrays_map[("B0TrackerCKFTracks", "momentum", "x")], axis=1), dtype=np.int64
    )
    rcp_off, rcp_px = _csr(arrays_map[("ReconstructedChargedParticles", "momentum", "x")], np.float32)
    o_py, rcp_py = _csr(arrays_map[("ReconstructedChargedParticles", "momentum", "y")], np.float32)
    o_pz, rcp_pz = _csr(arrays_map[("ReconstructedChargedParticles", "momentum", "z")], np.float32)
    o_q, rcp_q = _csr(arrays_map[("ReconstructedChargedParticles", "charge")], np.float32)
    o_tb, rcp_tb = _csr(arrays_map[("ReconstructedChargedParticles", "tracks_begin")], np.uint32)
    o_te, rcp_te = _csr(arrays_map[("ReconstructedChargedParticles", "tracks_end")], np.uint32)
    if not (
        np.array_equal(rcp_off, o_py)
        and np.array_equal(rcp_off, o_pz)
        and np.array_equal(rcp_off, o_q)
        and np.array_equal(rcp_off, o_tb)
        and np.array_equal(rcp_off, o_te)
    ):
        raise ValueError(f"Inconsistent ReconstructedChargedParticles offsets in {url}")

    rcptr_off, rcptr_cid = _csr(
        arrays_map[("_ReconstructedChargedParticles_tracks", "collectionID")], np.uint32
    )
    o_ridx, rcptr_idx = _csr(
        arrays_map[("_ReconstructedChargedParticles_tracks", "index")], np.int32
    )
    if not np.array_equal(rcptr_off, o_ridx):
        raise ValueError(f"Inconsistent particle-track relation offsets in {url}")

    calo_arrays = {}
    for prefix in CALOS:
        cl_off, cl_e = _csr(arrays_map[(f"{prefix}Clusters", "energy")], np.float32)
        m_off, tr_cid = _csr(
            arrays_map[(f"_{prefix}TrackClusterMatches_track", "collectionID")], np.uint32
        )
        o1, tr_idx = _csr(
            arrays_map[(f"_{prefix}TrackClusterMatches_track", "index")], np.int32
        )
        o2, c_cid = _csr(
            arrays_map[(f"_{prefix}TrackClusterMatches_cluster", "collectionID")], np.uint32
        )
        o3, c_idx = _csr(
            arrays_map[(f"_{prefix}TrackClusterMatches_cluster", "index")], np.int32
        )
        if not (np.array_equal(m_off, o1) and np.array_equal(m_off, o2) and np.array_equal(m_off, o3)):
            raise ValueError(f"Inconsistent {prefix} match offsets in {url}")
        calo_arrays[prefix] = (cl_off, cl_e, m_off, tr_cid, tr_idx, c_cid, c_idx)

    tag_off, tag_px = _csr(
        arrays_map[("TaggerTrackerReconstructedParticles", "momentum", "x")], np.float32
    )
    ot_y, tag_py = _csr(
        arrays_map[("TaggerTrackerReconstructedParticles", "momentum", "y")], np.float32
    )
    ot_z, tag_pz = _csr(
        arrays_map[("TaggerTrackerReconstructedParticles", "momentum", "z")], np.float32
    )
    if not (np.array_equal(tag_off, ot_y) and np.array_equal(tag_off, ot_z)):
        raise ValueError(f"Inconsistent tagger momentum offsets in {url}")

    fwd_arrays = {}
    for det in ("RomanPot", "OffM"):
        cname = f"Forward{det}RecParticles"
        f_off, f_px = _csr(arrays_map[(cname, "momentum", "x")], np.float32)
        of_y, f_py = _csr(arrays_map[(cname, "momentum", "y")], np.float32)
        of_z, f_pz = _csr(arrays_map[(cname, "momentum", "z")], np.float32)
        of_e, f_e = _csr(arrays_map[(cname, "energy")], np.float32)
        if not (np.array_equal(f_off, of_y) and np.array_equal(f_off, of_z) and np.array_equal(f_off, of_e)):
            raise ValueError(f"Inconsistent Forward{det} offsets in {url}")
        fwd_arrays[det] = (f_off, f_px, f_py, f_pz, f_e)

    out = np.zeros(n, dtype=EVENT_DTYPE)
    err_buf = ctypes.create_string_buffer(512)
    beam = 130.0 if setting == "9x130" else 275.0

    bar = calo_arrays["EcalBarrel"]
    endn = calo_arrays["EcalEndcapN"]
    endp = calo_arrays["EcalEndcapP"]
    rp = fwd_arrays["RomanPot"]
    om = fwd_arrays["OffM"]

    rc = lib.yee_bh_reconstruct_chunk(
        ctypes.c_int64(n),
        ctypes.c_double(beam),
        ctypes.c_uint32(ids["CentralCKFTracks"]),
        ctypes.c_uint32(ids["B0TrackerCKFTracks"]),
        ctypes.c_uint32(ids["EcalBarrelClusters"]),
        ctypes.c_uint32(ids["EcalEndcapNClusters"]),
        ctypes.c_uint32(ids["EcalEndcapPClusters"]),
        _ptr(central_counts, ctypes.c_int64),
        _ptr(b0_counts, ctypes.c_int64),
        _ptr(rcp_off, ctypes.c_int64),
        _ptr(rcp_px, ctypes.c_float),
        _ptr(rcp_py, ctypes.c_float),
        _ptr(rcp_pz, ctypes.c_float),
        _ptr(rcp_q, ctypes.c_float),
        _ptr(rcp_tb, ctypes.c_uint32),
        _ptr(rcp_te, ctypes.c_uint32),
        _ptr(rcptr_off, ctypes.c_int64),
        _ptr(rcptr_cid, ctypes.c_uint32),
        _ptr(rcptr_idx, ctypes.c_int32),
        _ptr(bar[0], ctypes.c_int64),
        _ptr(bar[1], ctypes.c_float),
        _ptr(bar[2], ctypes.c_int64),
        _ptr(bar[3], ctypes.c_uint32),
        _ptr(bar[4], ctypes.c_int32),
        _ptr(bar[5], ctypes.c_uint32),
        _ptr(bar[6], ctypes.c_int32),
        _ptr(endn[0], ctypes.c_int64),
        _ptr(endn[1], ctypes.c_float),
        _ptr(endn[2], ctypes.c_int64),
        _ptr(endn[3], ctypes.c_uint32),
        _ptr(endn[4], ctypes.c_int32),
        _ptr(endn[5], ctypes.c_uint32),
        _ptr(endn[6], ctypes.c_int32),
        _ptr(endp[0], ctypes.c_int64),
        _ptr(endp[1], ctypes.c_float),
        _ptr(endp[2], ctypes.c_int64),
        _ptr(endp[3], ctypes.c_uint32),
        _ptr(endp[4], ctypes.c_int32),
        _ptr(endp[5], ctypes.c_uint32),
        _ptr(endp[6], ctypes.c_int32),
        _ptr(tag_off, ctypes.c_int64),
        _ptr(tag_px, ctypes.c_float),
        _ptr(tag_py, ctypes.c_float),
        _ptr(tag_pz, ctypes.c_float),
        _ptr(rp[0], ctypes.c_int64),
        _ptr(rp[1], ctypes.c_float),
        _ptr(rp[2], ctypes.c_float),
        _ptr(rp[3], ctypes.c_float),
        _ptr(rp[4], ctypes.c_float),
        _ptr(om[0], ctypes.c_int64),
        _ptr(om[1], ctypes.c_float),
        _ptr(om[2], ctypes.c_float),
        _ptr(om[3], ctypes.c_float),
        _ptr(om[4], ctypes.c_float),
        out.ctypes.data_as(ctypes.POINTER(YeeBHEventOut)),
        err_buf,
        ctypes.c_size_t(len(err_buf)),
    )
    if rc != 0:
        raise RuntimeError(f"C++ YeeBH kernel error on {url}: {err_buf.value.decode('utf-8', 'replace')}")
    return out, weights


def process_one_chunk(
    chunk_index: int,
    url: str,
    setting: str,
    cache_dir: Path | None = None,
    chunk_cache_dir: Path | None = None,
):
    """Process one 1,000-event RECO chunk with per-chunk caching and retry."""
    if chunk_cache_dir is not None:
        cached_npz = chunk_cache_dir / f"chunk_{chunk_index:04d}.npz"
        if cached_npz.is_file():
            with np.load(cached_npz, allow_pickle=False) as data:
                meta = json.loads(str(data["meta"]))
                cands = {k: data[k] for k in data.files if k != "meta"}
                return chunk_index, meta, cands

    name = url.rsplit("/", 1)[1]
    remote = https_url(url)
    last_exc = None
    out = weights = None

    if cache_dir is not None and (cache_dir / name).is_file():
        with uproot.open(cache_dir / name) as root:
            out, weights = evaluate_open_root(root, url, setting)
    else:
        for attempt in range(5):
            try:
                if attempt < 3:
                    with uproot.open(
                        remote, handler=MultipartKeepAliveHTTPSource, timeout=90
                    ) as root:
                        out, weights = evaluate_open_root(root, url, setting)
                elif attempt == 3:
                    with uproot.open(remote, timeout=90) as root:
                        out, weights = evaluate_open_root(root, url, setting)
                else:
                    # Fallback on final attempt: full-file temporary download.
                    with tempfile.NamedTemporaryFile(suffix=".root") as tmp:
                        with urlopen(remote, timeout=240) as src:
                            copyfileobj(src, tmp)
                        tmp.flush()
                        with uproot.open(tmp.name) as root:
                            out, weights = evaluate_open_root(root, url, setting)
                break
            except Exception as exc:  # noqa: BLE001
                last_exc = exc
                time.sleep(min(1.0 * (2**attempt), 12.0))
        if out is None or weights is None:
            raise RuntimeError(f"Failed to read {url} after 5 attempts: {last_exc}") from last_exc

    n_bins = len(EDGES) - 1
    hists = {}
    for sel in ("proton-tagged", "inclusive"):
        bins = selection_bins(
            out["mass"], out["w"], out["epz"], out["tagged"].astype(bool), setting, sel
        )
        keep = bins >= 0
        hists[sel] = {
            "counts": np.bincount(bins[keep], minlength=n_bins).astype(np.int64).tolist(),
            "sumw": np.bincount(bins[keep], weights=weights[keep], minlength=n_bins).tolist(),
            "sumw2": np.bincount(bins[keep], weights=weights[keep] ** 2, minlength=n_bins).tolist(),
        }

    # Retain all valid candidates in [8, 12] GeV with W >= 0 so any downstream
    # mass window (±2σ, ±3σ, 8–12 GeV), exclusivity cut, and observable binning
    # can be evaluated exactly without re-reading the remote RNTuple.
    broad = (
        (out["valid"] == 1)
        & np.isfinite(out["mass"])
        & (out["mass"] >= 8.0)
        & (out["mass"] <= 12.0)
        & np.isfinite(out["w"])
        & (out["w"] >= 0.0)
    )
    cands = {
        "chunk_index": np.full(int(broad.sum()), chunk_index, dtype=np.int32),
        "foam_weight": np.asarray(weights[broad], dtype=np.float64),
        "tagged": out["tagged"][broad].astype(np.int8),
        "reco_topology": out["topology"][broad].astype(np.int8),
        "reco_nTracks_Central": out["ntracks_central"][broad].astype(np.int16),
        "reco_nTracks_Tagger": out["ntracks_tagger"][broad].astype(np.int16),
        "reco_mass": out["mass"][broad].astype(np.float64),
        "reco_pT": out["pt"][broad].astype(np.float64),
        "reco_y": out["y"][broad].astype(np.float64),
        "reco_W": out["w"][broad].astype(np.float64),
        "reco_Q2": out["q2"][broad].astype(np.float64),
        "sigma_epz": out["epz"][broad].astype(np.float64),
        "reco_tagged_proton_p": out["proton_p"][broad].astype(np.float64),
        "reco_ePlus_pT": out["eplus_pt"][broad].astype(np.float32),
        "reco_ePlus_eta": out["eplus_eta"][broad].astype(np.float32),
        "reco_decay_eMinus_pT": out["eminus_pt"][broad].astype(np.float32),
        "reco_decay_eMinus_eta": out["eminus_eta"][broad].astype(np.float32),
        "reco_scat_eMinus_pT": out["scat_pt"][broad].astype(np.float32),
        "reco_scat_eMinus_eta": out["scat_eta"][broad].astype(np.float32),
        "reco_scat_eMinus_E": out["scat_e"][broad].astype(np.float32),
        "reco_t_eX": out["t_ex"][broad].astype(np.float64),
        "reco_t_BABE": out["t_babe"][broad].astype(np.float64),
        "reco_t_eXBABE": out["t_exbabe"][broad].astype(np.float64),
        "reco_t_proj": out["t_proj"][broad].astype(np.float64),
        "proj_scale": out["proj_scale"][broad].astype(np.float32),
    }
    meta = {
        "file": url,
        "n_generated": int(len(weights)),
        "generated_sumw": float(weights.sum()),
        "generated_sumw2": float(np.dot(weights, weights)),
        "hists": hists,
    }

    if chunk_cache_dir is not None:
        chunk_cache_dir.mkdir(parents=True, exist_ok=True)
        tmp_npz = (
            chunk_cache_dir
            / f"chunk_{chunk_index:04d}.{os.getpid()}.{threading.get_ident()}.tmp.npz"
        )
        np.savez_compressed(tmp_npz, meta=np.array(json.dumps(meta)), **cands)
        os.replace(tmp_npz, chunk_cache_dir / f"chunk_{chunk_index:04d}.npz")

    return chunk_index, meta, cands


def _process_chunk_batch(
    items: list[tuple[int, str]],
    setting: str,
    cache_dir: Path | None,
    chunk_cache_dir: Path | None,
    threads_per_proc: int = 4,
):
    """Process a batch of chunks inside one worker process using persistent keep-alive sockets."""
    _get_http_pool(maxsize=max(1, int(threads_per_proc)))
    if threads_per_proc <= 1 or len(items) <= 1:
        return [
            process_one_chunk(idx, url, setting, cache_dir, chunk_cache_dir)
            for idx, url in items
        ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=int(threads_per_proc)) as tpool:
        futs = [
            tpool.submit(process_one_chunk, idx, url, setting, cache_dir, chunk_cache_dir)
            for idx, url in items
        ]
        return [f.result() for f in futs]


def scan_sample(
    setting: str,
    helicity: str,
    max_files: int | None = None,
    workers: int = 8,
    cache_dir: Path | None = None,
    chunk_cache_root: Path | None = None,
    candidates_npz: Path | None = None,
    progress_every: int = 50,
):
    """Scan up to 1,000 RECO chunks and return both selections' templates + candidate arrays."""
    load_cpp_kernel()
    urls = file_urls(setting, helicity, max_files)
    sample = sample_name(setting, helicity)
    chunk_cache_dir = (chunk_cache_root / sample) if chunk_cache_root is not None else None

    t0 = time.time()
    results = [None] * len(urls)
    done = 0
    total_workers = max(1, int(workers))
    if total_workers == 1 or len(urls) <= 4:
        for idx, url in enumerate(urls):
            _, meta, cands = process_one_chunk(idx, url, setting, cache_dir, chunk_cache_dir)
            results[idx] = (meta, cands)
            done += 1
            if progress_every and (done % progress_every == 0 or done == len(urls)):
                elapsed = time.time() - t0
                print(
                    f"[{sample}] {done}/{len(urls)} chunks ({done / max(elapsed, 1e-6):.1f} files/s, {elapsed:.1f}s)",
                    file=sys.stderr,
                    flush=True,
                )
    else:
        n_procs = min(max(1, os.cpu_count() or 2), 2, total_workers)
        threads_per_proc = max(1, min(6, (total_workers + n_procs - 1) // n_procs))
        batch_size = 25
        all_items = list(enumerate(urls))
        batches = [all_items[i : i + batch_size] for i in range(0, len(all_items), batch_size)]
        ctx = multiprocessing.get_context("spawn")
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_procs, mp_context=ctx) as pool:
            futures = [
                pool.submit(
                    _process_chunk_batch,
                    batch,
                    setting,
                    cache_dir,
                    chunk_cache_dir,
                    threads_per_proc,
                )
                for batch in batches
            ]
            for future in concurrent.futures.as_completed(futures):
                batch_out = future.result()
                for idx, meta, cands in batch_out:
                    results[idx] = (meta, cands)
                done += len(batch_out)
                elapsed = time.time() - t0
                rate = done / max(elapsed, 1e-6)
                print(
                    f"[{sample}] {done}/{len(urls)} chunks ({rate:.1f} files/s, {elapsed:.1f}s)",
                    file=sys.stderr,
                    flush=True,
                )

    n_bins = len(EDGES) - 1
    templates = {}
    chunks_record = [
        {
            "file": meta["file"],
            "n_generated": meta["n_generated"],
            "generated_sumw": meta["generated_sumw"],
            "generated_sumw2": meta["generated_sumw2"],
        }
        for meta, _ in results
    ]
    gen_sumw = float(sum(c["generated_sumw"] for c in chunks_record))
    gen_sumw2 = float(sum(c["generated_sumw2"] for c in chunks_record))
    n_gen = int(sum(c["n_generated"] for c in chunks_record))

    for sel in ("proton-tagged", "inclusive"):
        counts = np.zeros(n_bins, dtype=np.int64)
        sumw = np.zeros(n_bins, dtype=np.float64)
        sumw2 = np.zeros(n_bins, dtype=np.float64)
        for meta, _ in results:
            h = meta["hists"][sel]
            counts += np.asarray(h["counts"], dtype=np.int64)
            sumw += np.asarray(h["sumw"], dtype=np.float64)
            sumw2 += np.asarray(h["sumw2"], dtype=np.float64)
        templates[sel] = {
            "sample": sample,
            "setting": setting,
            "helicity": helicity,
            "selection": sel,
            "generated_sumw": gen_sumw,
            "generated_sumw2": gen_sumw2,
            "sumw_bins": sumw.tolist(),
            "sumw2_bins": sumw2.tolist(),
            "n_generated": n_gen,
            "counts": counts.tolist(),
            "mass_edges_GeV": EDGES.tolist(),
            "w_range_GeV": [20.0, W_MAX[setting]],
            "sigma_epz_range_GeV": [16.2, 19.8],
            "chunks": chunks_record,
        }

    keys = list(results[0][1].keys())
    merged_candidates = {k: np.concatenate([c[k] for _, c in results], axis=0) for k in keys}
    if candidates_npz is not None:
        candidates_npz.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            candidates_npz,
            generated_sumw=np.array(gen_sumw, dtype=np.float64),
            generated_sumw2=np.array(gen_sumw2, dtype=np.float64),
            n_generated=np.array(n_gen, dtype=np.int64),
            **merged_candidates,
        )

    return templates, merged_candidates


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--setting", choices=SETTINGS, required=True)
    p.add_argument("--helicity", choices=HELICITIES, required=True)
    p.add_argument("--max-files", type=int)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--cache-dir", type=Path)
    p.add_argument("--chunk-cache-root", type=Path, default=REPO / "work/bh_chunks")
    p.add_argument("--tagged-output", type=Path)
    p.add_argument("--inclusive-output", type=Path)
    p.add_argument("--candidates-npz", type=Path)
    args = p.parse_args(argv)

    templates, _ = scan_sample(
        args.setting,
        args.helicity,
        max_files=args.max_files,
        workers=args.workers,
        cache_dir=args.cache_dir,
        chunk_cache_root=args.chunk_cache_root,
        candidates_npz=args.candidates_npz,
    )
    for sel, dest in (("proton-tagged", args.tagged_output), ("inclusive", args.inclusive_output)):
        if dest is not None:
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(json.dumps(templates[sel], allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
