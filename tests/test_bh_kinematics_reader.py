"""Unit tests for the C++17 YeeBH kinematics kernel and RFC 7233 multipart HTTP reader."""
from __future__ import annotations

import ctypes
import numpy as np

from production.bh_kinematics import (
    EVENT_DTYPE,
    YeeBHEventOut,
    _coalesce_ranges,
    _parse_range_response,
    _ptr,
    load_cpp_kernel,
)


def _run_single_event_kernel(
    *,
    beam_p: float,
    rcp_px: list[float],
    rcp_py: list[float],
    rcp_pz: list[float],
    rcp_q: list[float],
    ecal_energies: list[float],
    tag_px: list[float],
    tag_py: list[float],
    tag_pz: list[float],
    rp_px: list[float] = (),
    rp_py: list[float] = (),
    rp_pz: list[float] = (),
    rp_e: list[float] = (),
):
    lib = load_cpp_kernel()
    n_rcp = len(rcp_px)
    central_cid = 10
    barrel_cid = 20

    central_counts = np.array([n_rcp], dtype=np.int64)
    b0_counts = np.array([0], dtype=np.int64)
    rcp_off = np.array([0, n_rcp], dtype=np.int64)
    px = np.array(rcp_px, dtype=np.float32)
    py = np.array(rcp_py, dtype=np.float32)
    pz = np.array(rcp_pz, dtype=np.float32)
    q = np.array(rcp_q, dtype=np.float32)
    tb = np.arange(n_rcp, dtype=np.uint32)
    te = np.arange(1, n_rcp + 1, dtype=np.uint32)

    rcptr_off = np.array([0, n_rcp], dtype=np.int64)
    rcptr_cid = np.full(n_rcp, central_cid, dtype=np.uint32)
    rcptr_idx = np.arange(n_rcp, dtype=np.int32)

    # 1-to-1 barrel cluster match for each central track
    cl_off = np.array([0, n_rcp], dtype=np.int64)
    cl_e = np.array(ecal_energies, dtype=np.float32)
    m_off = np.array([0, n_rcp], dtype=np.int64)
    tr_cid = np.full(n_rcp, central_cid, dtype=np.uint32)
    tr_idx = np.arange(n_rcp, dtype=np.int32)
    c_cid = np.full(n_rcp, barrel_cid, dtype=np.uint32)
    c_idx = np.arange(n_rcp, dtype=np.int32)

    empty_off = np.array([0, 0], dtype=np.int64)
    empty_f = np.zeros(1, dtype=np.float32)
    empty_u = np.zeros(1, dtype=np.uint32)
    empty_i = np.zeros(1, dtype=np.int32)

    tag_off = np.array([0, len(tag_px)], dtype=np.int64)
    t_px = np.array(tag_px or [0.0], dtype=np.float32)
    t_py = np.array(tag_py or [0.0], dtype=np.float32)
    t_pz = np.array(tag_pz or [0.0], dtype=np.float32)

    rp_off = np.array([0, len(rp_px)], dtype=np.int64)
    r_px = np.array(rp_px or [0.0], dtype=np.float32)
    r_py = np.array(rp_py or [0.0], dtype=np.float32)
    r_pz = np.array(rp_pz or [0.0], dtype=np.float32)
    r_e = np.array(rp_e or [0.0], dtype=np.float32)

    out = np.zeros(1, dtype=EVENT_DTYPE)
    err_buf = ctypes.create_string_buffer(512)
    rc = lib.yee_bh_reconstruct_chunk(
        ctypes.c_int64(1),
        ctypes.c_double(beam_p),
        ctypes.c_uint32(central_cid),
        ctypes.c_uint32(11),
        ctypes.c_uint32(barrel_cid),
        ctypes.c_uint32(21),
        ctypes.c_uint32(22),
        _ptr(central_counts, ctypes.c_int64),
        _ptr(b0_counts, ctypes.c_int64),
        _ptr(rcp_off, ctypes.c_int64),
        _ptr(px, ctypes.c_float),
        _ptr(py, ctypes.c_float),
        _ptr(pz, ctypes.c_float),
        _ptr(q, ctypes.c_float),
        _ptr(tb, ctypes.c_uint32),
        _ptr(te, ctypes.c_uint32),
        _ptr(rcptr_off, ctypes.c_int64),
        _ptr(rcptr_cid, ctypes.c_uint32),
        _ptr(rcptr_idx, ctypes.c_int32),
        _ptr(cl_off, ctypes.c_int64),
        _ptr(cl_e, ctypes.c_float),
        _ptr(m_off, ctypes.c_int64),
        _ptr(tr_cid, ctypes.c_uint32),
        _ptr(tr_idx, ctypes.c_int32),
        _ptr(c_cid, ctypes.c_uint32),
        _ptr(c_idx, ctypes.c_int32),
        _ptr(empty_off, ctypes.c_int64),
        _ptr(empty_f, ctypes.c_float),
        _ptr(empty_off, ctypes.c_int64),
        _ptr(empty_u, ctypes.c_uint32),
        _ptr(empty_i, ctypes.c_int32),
        _ptr(empty_u, ctypes.c_uint32),
        _ptr(empty_i, ctypes.c_int32),
        _ptr(empty_off, ctypes.c_int64),
        _ptr(empty_f, ctypes.c_float),
        _ptr(empty_off, ctypes.c_int64),
        _ptr(empty_u, ctypes.c_uint32),
        _ptr(empty_i, ctypes.c_int32),
        _ptr(empty_u, ctypes.c_uint32),
        _ptr(empty_i, ctypes.c_int32),
        _ptr(tag_off, ctypes.c_int64),
        _ptr(t_px, ctypes.c_float),
        _ptr(t_py, ctypes.c_float),
        _ptr(t_pz, ctypes.c_float),
        _ptr(rp_off, ctypes.c_int64),
        _ptr(r_px, ctypes.c_float),
        _ptr(r_py, ctypes.c_float),
        _ptr(r_pz, ctypes.c_float),
        _ptr(r_e, ctypes.c_float),
        _ptr(empty_off, ctypes.c_int64),
        _ptr(empty_f, ctypes.c_float),
        _ptr(empty_f, ctypes.c_float),
        _ptr(empty_f, ctypes.c_float),
        _ptr(empty_f, ctypes.c_float),
        out.ctypes.data_as(ctypes.POINTER(YeeBHEventOut)),
        err_buf,
        ctypes.c_size_t(len(err_buf)),
    )
    assert rc == 0, err_buf.value.decode("utf-8", "replace")
    return out[0]


def test_cpp17_yee_bh_kernel_reconstructs_kinematics_and_rejects_invalid():
    # Valid central e+ e- pair (mass = 9.5 GeV) + low-Q^2 tagger e- (eta < -4) + RomanPot recoil proton
    ev = _run_single_event_kernel(
        beam_p=130.0,
        rcp_px=[4.75, -4.70],
        rcp_py=[0.0, 0.15],
        rcp_pz=[0.0, 0.0],
        rcp_q=[1.0, -1.0],
        ecal_energies=[4.75, 4.71],
        tag_px=[-0.005],
        tag_py=[-0.015],
        tag_pz=[-4.2],
        rp_px=[0.0],
        rp_py=[0.0],
        rp_pz=[125.0],
        rp_e=[125.004],
    )
    assert ev["valid"] == 1
    assert ev["tagged"] == 1
    assert ev["topology"] == 2
    assert 9.4 < ev["mass"] < 9.6
    assert 16.2 < ev["epz"] < 19.8
    assert 20.0 < ev["w"] < 70.0
    assert ev["t_ex"] >= 0.0
    assert ev["t_babe"] >= 0.0

    # Without tagger scattered electron (only 2 central leptons), Yee reconstruction must reject
    no_tag = _run_single_event_kernel(
        beam_p=130.0,
        rcp_px=[4.75, -4.75],
        rcp_py=[0.0, 0.0],
        rcp_pz=[0.0, 0.0],
        rcp_q=[1.0, -1.0],
        ecal_energies=[4.75, 4.75],
        tag_px=[],
        tag_py=[],
        tag_pz=[],
    )
    assert no_tag["valid"] == 0

    # With failed ECAL E/p ID on e-, Yee reconstruction must reject
    failed_id = _run_single_event_kernel(
        beam_p=130.0,
        rcp_px=[4.75, -4.75],
        rcp_py=[0.0, 0.0],
        rcp_pz=[0.0, 0.0],
        rcp_q=[1.0, -1.0],
        ecal_energies=[4.75, 0.1],
        tag_px=[0.001],
        tag_py=[0.001],
        tag_pz=[-4.2],
    )
    assert failed_id["valid"] == 0


def test_multipart_byteranges_parser_is_binary_safe():
    # Binary payload intentionally embeds '--123456' inside the byte range to verify length-exact slicing
    p1 = b"AB--123456CD"  # 12 bytes: 0..11
    p2 = b"\x00\xff\r\n--123456\r\nXYZ"  # 17 bytes: 100..116
    body = (
        b"\r\n--123456\r\n"
        b"Content-type: application/octet-stream\r\n"
        b"Content-range: bytes 0-11/5000\r\n\r\n"
        + p1
        + b"\r\n--123456\r\n"
        b"Content-range: bytes 100-116/5000\r\n\r\n"
        + p2
        + b"\r\n--123456--\r\n"
    )
    parts, total = _parse_range_response(
        206, {"Content-Type": "multipart/byteranges; boundary=123456"}, body
    )
    assert total == 5000
    assert parts == [(0, 12, p1), (100, 117, p2)]

    merged = _coalesce_ranges([(100, 200), (210, 350), (10000, 10200)], max_gap=100)
    assert merged == [(100, 350), (10000, 10200)]
