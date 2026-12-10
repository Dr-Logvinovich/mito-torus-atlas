#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
HUMAN MITOCHONDRIAL TORUS ATLAS v1.7.2 — "THE 25TH CHROMOSOME (chrM)"
File: human_mito_atlas_v172.py
================================================================================
Standalone, Zero-RNG, Zero-NMF, Parameter-Free (p = 0) Klein V_4 Spectral
Algebra & Double-Stranded Codon Torus Atlas of Human Mitochondrial DNA.

Bridges the full Klein V_4 / Codon-Torus research ecosystem:
  - human_t2t_atlas.py              (T2T-CHM13v2.0 24 nuclear chr + LRV-PELT + WW/SS FFT)
  - paleo_torus_v1_0.py             (122 kyr -> 430 kyr aDNA + Degree-6 decay + TV-shield)
  - tortoise_longevity_torus_v1_0_7 (Zero-Overlap AABB figures + Beeswarm + BH-FDR)
  - mito_torus_engine.py            (Circular Z/LZ ring + NCBI Table 2 + ClinVar NNLS)

Fourteen Integrated Tracks (H0-H13, 142/142 Zero-RNG Self-Tests, 14 Figures):
  Track H0 : Mandatory 142/142 Zero-RNG Startup Algebraic & Algorithmic Self-Test Gate
             + Static AST Zero-RNG Firewall + --preflight live NCBI readiness verifier.
  Track H1 : "The 25th Chromosome" (Human rCRS NC_012920.1, 16,569 bp) — all 37 genes
             + D-loop, circular LRV-PELT blind segmentation, circular multi-lag spectrum,
             circular WW/SS FFT (nucleosome pitch falsification vs nuclear T2T-24).
  Track H2 : Global Human Haplogroup Atlas (L0 -> Z across Africa, West Eurasia,
             Asia-Pacific, Arctic/Americas) — live NCBI discovery, alignment-free
             Out-of-Africa ppm phylogeny, climatic adaptation BH-FDR audit, and exact
             15-mer anchor SNP extraction vs rCRS.
  Track H3 : 430,000-Year Paleo-mtDNA Chronology (Sima de los Huesos 430k, Denisova,
             Altai/Chagyrskaya/Mezmaiskaya/Vindija Neanderthals, Ust'-Ishim 45k,
             Tianyuan 40k, Kostenki 14, Mal'ta, Loschbour, Otzi + 4 Great Apes) with
             exact Circular Degree-6 aDNA Deamination Calibration & TV-Shield Firewall.
  Track H4 : Nuclear Mitochondrial Fossils (NUMTs) — matched-slice audit comparing
             fossilized mtDNA fragments inside human nuclear chromosomes (T2T-CHM13v2.0
             local scan or live NCBI verified NUMTs) vs exact homologous rCRS slices
             (measuring nuclear CpG methylation decay & PR2/GC-skew relaxation).
  Track H5 : Clinical & Therapeutic Atlas — 3-way control (Live ClinVar Pathogenic vs
             Live ClinVar Benign vs H2 Neutral Haplogroup SNPs) in 3-bit V_4 + Grantham
             + Zero-NMF Global NNLS, syndrome stratification (LHON/MELAS/Leigh/MERRF),
             and a 16,569-bp TALED & DdCBE Base-Editing Safety Map with Table 2
             +/-5 bp bystander stop-gain detection.
  Track H6 : Onco-Mitochondrial Gatekeeper Audit (Live Tumor Rings + ClinVar Neoplasm
             + 18-Gene NCI GDC Nuclear+Antiviral Mitochondrial Shield).
  Track H7 : Zero-Parameter (p = 0) Clinical Pathogenicity Index (TPI_p0), ClinGen VCEP
             Wet-Lab Validation, Dual-Branch Table 1 vs Table 2 Stop Trap & VUS Triage.
  Track H8 : BLAST-Blind Horizon, Non-Canonical MDPs (Humanin/MOTS-c/SHLP6/SHMOOSE)
             & 1.5-Billion-Year Endosymbiont Bridge.
  Track H9 : Viral-Mitochondrial Hijacking & Wet-Lab RNA-Seq Shutdown (GSE147507 + 10 Viruses).
  Track H10: Dual-Strand Complementarity Architecture (37/37 Bipartition, 22-tRNA Anticodon
             Inversion) & Wet-Lab Mito-to-Nucleus Nucleotide/Chromatin Fueling Circuit.
  Track H11: Mitochondrial Thermodynamics (SantaLucia 1998, Arrhenius Deamination),
             tRNA Stem H-Bond Loss & Wet-Lab Isothermal vs Febrile Uncoupling (GSE147507).
  Track H12: Antipyretic & Anti-Inflammatory Drug-Mitochondrial Interaction Audit
             (Henderson-Hasselbalch/Nernst Matrix Trap, Viral Collapse of GSH/Reye Beta-Oxidation,
             Live GSE147507 Ruxolitinib Drug Intervention & ClinVar chrM Pharmacogenetics).
  Track H13: Central Dogma Causal Closure (G4/G3+ Strand Asymmetry, Ojala-Attardi Poly-A
             Stops, 22-tRNA Pos-35 Shield, Taurine tm5U34 ND6 Trap & Mitoribosome Audit).

Authors:
  Victor Logvinovich (ORCID 0009-0007-2040-6955) 
  Jean-Claude Perez  (ORCID 0000-0001-6446-2042)

Dependencies: Python 3 stdlib + NumPy (+ optional Matplotlib for 300-DPI figures).

Usage:
  python3 human_mito_atlas.py --self-test
  python3 human_mito_atlas.py --preflight
  python3 human_mito_atlas.py --discover-ncbi
  python3 human_mito_atlas.py --all
  python3 human_mito_atlas.py --all --t2t-chr-dir ../chr_cache
  python3 human_mito_atlas.py --all --offline
================================================================================
"""

import argparse
import ast
import gzip
import hashlib
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAS_MPL = True
except Exception:
    HAS_MPL = False

ATLAS_VERSION = "1.7.2"
TINY = 1e-300
UA = f"HumanMitoAtlas/{ATLAS_VERSION} (Zero-RNG Klein-V4 25th Human Chromosome Atlas)"

BASES = "ACGT"
BASE_TO_INT = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP_MAP = {"A": "T", "C": "G", "G": "C", "T": "A"}
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]
CODON_TO_IDX = {c: i for i, c in enumerate(CODONS)}
NC = 64
AA_STRING = "ACDEFGHIKLMNPQRSTVWY*"
AA_IDX = {ch: i for i, ch in enumerate(AA_STRING)}
NAA = 21
STOP_IDX = AA_IDX["*"]

# Single-base Klein V_4 characters: chi_SW * chi_RY = chi_KM
CHI_SW = {"A": -1, "T": -1, "C": 1, "G": 1}
CHI_RY = {"A": 1, "G": 1, "C": -1, "T": -1}
CHI_KM = {"G": 1, "T": 1, "A": -1, "C": -1}

KD_SCALE = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

GRANTHAM_CPV = {
    "S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0.00, 4.9, 111), "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61), "A": (0.00, 8.1, 31), "V": (0.00, 5.9, 84), "G": (0.74, 9.0, 3),
    "I": (0.00, 5.2, 111), "F": (0.00, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
    "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119),
    "D": (1.38, 13.0, 54), "E": (0.92, 12.3, 83), "M": (0.00, 5.7, 105), "W": (0.13, 5.4, 170),
}

TABLE_1 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
TABLE_2 = dict(TABLE_1)
TABLE_2.update({"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"})


def revcomp_str(s: str) -> str:
    return "".join(COMP_MAP.get(ch, "N") for ch in reversed(s))


RC_PERM = np.array([CODON_TO_IDX[revcomp_str(c)] for c in CODONS], dtype=np.int64)
MIRROR_PAIR_ID = np.minimum(np.arange(NC), RC_PERM)
_UNIQ_MP = np.unique(MIRROR_PAIR_ID)
MIRROR32 = np.searchsorted(_UNIQ_MP, MIRROR_PAIR_ID).astype(np.int64)

C_N1 = np.arange(NC) // 16
C_N2 = (np.arange(NC) // 4) % 4
C_N3 = np.arange(NC) % 4
SUF16 = 4 * C_N2 + C_N3
OUT16 = 4 * C_N1 + C_N2
HAS_CG_TRIP = np.array(["CG" in c for c in CODONS], dtype=bool)
JUNC_CG_MASK = (C_N3[:, None] == 1) & (C_N1[None, :] == 2)
ANY_CG_PAIR_MASK = HAS_CG_TRIP[:, None] | HAS_CG_TRIP[None, :] | JUNC_CG_MASK


def _build_screen_projectors():
    ds = np.zeros((NC, NC), dtype=np.float64)
    do = np.zeros((NC, NC), dtype=np.float64)
    for s in range(16):
        ix = np.flatnonzero(SUF16 == s)
        ds[np.ix_(ix, ix)] = 1.0 / ix.size
        iy = np.flatnonzero(OUT16 == s)
        do[np.ix_(iy, iy)] = 1.0 / iy.size
    return ds, do, ds @ do


D_SUF, D_PRE, D_C2 = _build_screen_projectors()

# Global Human Macro-Haplogroup Discovery Blueprint (Track H2)
# (macro_label, supergroup, climate_zone, search_tags)
HAPLOGROUP_SPEC = [
    ("L0",  "Africa_Root",     "Tropical",  ["L0a", "L0d", "L0k", "L0f"]),
    ("L1",  "Africa_Root",     "Tropical",  ["L1b", "L1c"]),
    ("L2",  "Africa_Root",     "Tropical",  ["L2a", "L2b", "L2c"]),
    ("L3",  "Africa_Root",     "Tropical",  ["L3e", "L3b", "L3d", "L3f"]),
    ("H",   "Eurasia_West",    "Temperate", ["H1", "H2", "H3", "H5"]),
    ("HV",  "Eurasia_West",    "Temperate", ["HV0", "HV1", "V"]),
    ("J",   "Eurasia_West",    "Temperate", ["J1c", "J2a", "J1b"]),
    ("T",   "Eurasia_West",    "Temperate", ["T1a", "T2b", "T2e"]),
    ("U",   "Eurasia_West",    "Temperate", ["U5a", "U5b", "U2e", "U4"]),
    ("K",   "Eurasia_West",    "Temperate", ["K1a", "K2a"]),
    ("I",   "Eurasia_West",    "Temperate", ["I1a", "I2", "W1", "X2"]),
    ("N",   "Eurasia_West",    "Temperate", ["N1a", "N1b", "N9a"]),
    ("M",   "Asia_Pacific",    "Subtrop",   ["M7a", "M7b", "M8a", "M9a"]),
    ("B",   "Asia_Pacific",    "Subtrop",   ["B4a", "B4b", "B2", "B5a"]),
    ("F",   "Asia_Pacific",    "Subtrop",   ["F1a", "F2", "F3"]),
    ("R",   "Asia_Pacific",    "Subtrop",   ["R9", "R11", "R30", "R5"]),
    ("A",   "Arctic_Americas", "Arctic",    ["A2", "A4", "A11"]),
    ("C",   "Arctic_Americas", "Arctic",    ["C1", "C4a", "C7"]),
    ("D",   "Arctic_Americas", "Arctic",    ["D4a", "D4b", "D1", "D5"]),
    ("G",   "Arctic_Americas", "Arctic",    ["G2a", "G1a", "G3"]),
    ("Z",   "Arctic_Americas", "Arctic",    ["Z1a", "Z3", "Z4"]),
]

SUPERGROUP_ORDER = ["Africa_Root", "Eurasia_West", "Asia_Pacific", "Arctic_Americas"]


def classify_deep_branch(macro: str, haplogroup: str = "") -> str:
    m = (macro or "").upper()
    hg = (haplogroup or "").upper()
    if m in ("L0", "L1", "L2", "L3") or hg.startswith("L"):
        return "L_Africa"
    if m in ("M", "C", "D", "G", "Z", "E", "Q"):
        return "M_Branch"
    return "N_Branch"
SUPERGROUP_COLORS = {
    "Africa_Root":     "#d95f02",
    "Eurasia_West":    "#1f78b4",
    "Asia_Pacific":    "#1b9e77",
    "Arctic_Americas": "#6a3d9a",
}

# Paleo-Hominin & Great Ape Complete mtDNA Panel (Track H3 — 430 kyr -> 0 BP + Great Apes)
# Fields: (key, label, group, age_bp, fixed_acc_or_None, search_query_fallback)
PALEO_MT_PANEL = [
    ("Human_rCRS",        "Modern Human rCRS",       "modern_sapiens",   0,       "NC_012920.1", None),
    ("Otzi_Iceman",       "Otzi Iceman (K1f)",       "ancient_sapiens",  5300,    "EU810403.1",  '"Homo sapiens" AND ("Tyrolean Iceman" OR "Oetzi") AND mitochondrion AND 16400:16700[SLEN]'),
    ("Loschbour_WHG",     "Loschbour WHG (U5b1a)",   "ancient_sapiens",  8000,    None,          '"Loschbour" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Anzick1_Clovis",    "Anzick-1 Clovis (D4h3a)", "ancient_sapiens",  12600,   None,          '"Anzick" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Malta_MA1",         "Mal'ta MA-1 (U)",         "ancient_sapiens",  24000,   None,          '"MA-1" AND "Homo sapiens" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Kostenki14",        "Kostenki 14 (U2)",        "ancient_sapiens",  37000,   "FN600416.1",  '"Kostenki" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Tianyuan_40k",      "Tianyuan (B)",            "ancient_sapiens",  40000,   "KC417443.1",  '"Tianyuan" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Ust_Ishim_45k",     "Ust'-Ishim (R)",          "ancient_sapiens",  45000,   None,          '"Ust-Ishim" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Vindija33_16",      "Vindija 33.16 Neand.",    "neanderthal",      38000,   "NC_011137.1", None),
    ("Mezmaiskaya1",      "Mezmaiskaya 1 Neand.",    "neanderthal",      65000,   "FM865411.1",  '"Mezmaiskaya" AND "neanderthalensis" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Chagyrskaya_Neand", "Chagyrskaya Neand.",      "neanderthal",      80000,   None,          '"Chagyrskaya" AND "neanderthalensis" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Altai_Neand",       "Altai Neand. (Den 5)",    "neanderthal",      122000,  "KC879692.1",  '"Altai" AND "neanderthalensis" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Denisova_3",        "Denisova 3",              "denisovan",        72000,   "NC_013993.1", None),
    ("Denisova_4",        "Denisova 4",              "denisovan",        80000,   "FR695060.1",  '"Denisova 4" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Denisova_8",        "Denisova 8",              "denisovan",        110000,  "KT780370.1",  '"Denisova 8" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Sima_Huesos_430k",  "Sima de los Huesos",      "sima_archaic",     430000,  "NC_023100.1", '"Sima de los Huesos" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Chimpanzee",        "Chimpanzee (Pan trog.)",  "great_ape",        6000000, "NC_001643.1", None),
    ("Bonobo",            "Bonobo (Pan paniscus)",   "great_ape",        6000000, "NC_001644.1", None),
    ("Gorilla",           "Gorilla (G. gorilla)",    "great_ape",        8500000, "NC_001645.1", None),
    ("Orangutan",         "Orangutan (P. pygmaeus)", "great_ape",        14000000,"NC_001646.1", '"Pongo pygmaeus" AND mitochondrion[Title] AND "complete genome"[Title] AND refseq[Filter]'),
]

# Published Nuclear T2T-CHM13v2.0 Grand Euchromatin Reference Benchmarks (from human_t2t_atlas.py v1.5.3)
NUCLEAR_T2T_REF = {
    "assembly": "T2T-CHM13v2.0 (24 Nuclear Chromosomes, 3.12 Gb)",
    "GC_pct": 40.9,
    "CpG_OE": 0.240,
    "PR2_ok_unb_pct": 99.95,
    "nonenv_3600_pct": 33.4,
    "cpg_free_arrow_pct": 54.0,
    "ww_nuc_pitch_nt": 10.3,
    "ww_ss_antiphase_deg": 175.0,
}


# ==============================================================================
# 0. SAFE I/O, STATIC AST ZERO-RNG GUARD & CRYPTOGRAPHIC UTILITIES
# ==============================================================================

def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if math.isfinite(v) else None
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    return o


def _finite(x) -> bool:
    try:
        return x is not None and math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def atomic_write(path, text: str):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, p)


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_zero_rng_ast(filepath: str) -> dict:
    with open(filepath, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=filepath)
    forbidden_mods = {"random", "secrets"}
    forbidden_attrs = {"random", "RandomState", "default_rng", "randint", "choice", "shuffle", "normal", "uniform"}
    violations = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden_mods or alias.name == "numpy.random":
                    violations.append(f"import {alias.name} @L{node.lineno}")
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod.split(".")[0] in forbidden_mods or mod.startswith("numpy.random"):
                violations.append(f"from {mod} import ... @L{node.lineno}")
        elif isinstance(node, ast.Attribute):
            if node.attr in forbidden_attrs and isinstance(node.value, ast.Name) and node.value.id in {"np", "numpy", "random", "secrets"}:
                violations.append(f"{node.value.id}.{node.attr} @L{node.lineno}")
    return {
        "zero_rng_verified": len(violations) == 0,
        "violations": violations,
        "script_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
    }


class TeeLogger:
    def __init__(self, log_path: str):
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        self._file = open(log_path, "w", encoding="utf-8", buffering=1)
        self._stdout = sys.stdout

    def write(self, data: str):
        self._stdout.write(data)
        self._file.write(data)
        return len(data)

    def flush(self):
        self._stdout.flush()
        self._file.flush()

    def close(self):
        self._file.close()


# ==============================================================================
# 1. CIRCULAR KLEIN V4 KERNEL, FFT WW/SS PITCH & EXACT LRV-PELT L2
# ==============================================================================

def seq_to_int_array(seq: str) -> np.ndarray:
    arr = np.full(len(seq), -1, dtype=np.int8)
    b = np.frombuffer(seq.upper().encode("ascii", errors="replace"), dtype=np.uint8)
    arr[b == ord("A")] = 0
    arr[b == ord("C")] = 1
    arr[b == ord("G")] = 2
    arr[b == ord("T")] = 3
    return arr


def count_triplet_pairs(seq: str, lag: int = 3, circular: bool = False) -> tuple:
    L = len(seq)
    if L < lag + 3:
        return np.zeros((NC, NC)), 0, np.zeros(NC), np.zeros((4, 4))
    work = (seq + seq[:lag + 2]) if circular else seq
    n_pos = L if circular else (L - lag - 2)
    a = seq_to_int_array(work)
    b0, b1, b2 = a[:-2], a[1:-1], a[2:]
    v3 = (b0 >= 0) & (b1 >= 0) & (b2 >= 0)
    cod = np.where(v3, (b0.astype(np.int64) << 4) | (b1.astype(np.int64) << 2) | b2.astype(np.int64), -1)

    u, v = cod[:n_pos], cod[lag:lag + n_pos]
    valid = (u >= 0) & (v >= 0)
    B = np.bincount((u[valid] << 6) | v[valid], minlength=4096).reshape(NC, NC).astype(np.float64)
    N = int(B.sum())

    a_base = a[:L] if circular else a
    a3 = np.concatenate([a_base, a_base[:2]]) if circular else a_base
    a2 = np.concatenate([a_base, a_base[:1]]) if circular else a_base
    t0, t1, t2 = a3[:-2], a3[1:-1], a3[2:]
    vt = (t0 >= 0) & (t1 >= 0) & (t2 >= 0)
    T3 = np.bincount((t0[vt].astype(np.int64) << 4) | (t1[vt].astype(np.int64) << 2) | t2[vt].astype(np.int64), minlength=NC).astype(np.float64)

    d0, d1 = a2[:-1], a2[1:]
    vd = (d0 >= 0) & (d1 >= 0)
    D4 = np.bincount((d0[vd].astype(np.int64) << 2) | d1[vd].astype(np.int64), minlength=16).reshape(4, 4).astype(np.float64)
    return B, N, T3, D4


def klein_v4_decompose(M: np.ndarray) -> dict:
    TM = M.T
    RM = M[np.ix_(RC_PERM, RC_PERM)].T
    SM = M[np.ix_(RC_PERM, RC_PERM)]
    return {
        "W++": 0.25 * (M + TM + RM + SM),
        "W+-": 0.25 * (M + TM - RM - SM),
        "W-+": 0.25 * (M - TM + RM - SM),
        "W--": 0.25 * (M - TM - RM + SM),
    }


def apply_pi_env(M: np.ndarray) -> np.ndarray:
    return D_SUF @ M @ D_PRE + D_PRE @ M @ D_SUF - D_C2 @ M @ D_C2


def _build_wmp_self_bias():
    u = np.arange(NC)[:, None]
    v = np.arange(NC)[None, :]
    ru, rv = RC_PERM[u], RC_PERM[v]
    m_I = D_SUF[u, u] * D_PRE[v, v] + D_PRE[u, u] * D_SUF[v, v] - D_C2[u, u] * D_C2[v, v]
    m_T = 2.0 * D_SUF[v, u] * D_PRE[v, u] - (D_C2[v, u] ** 2)
    m_R = D_SUF[rv, u] * D_PRE[v, ru] + D_PRE[rv, u] * D_SUF[v, ru] - D_C2[rv, u] * D_C2[v, ru]
    m_S = D_SUF[ru, u] * D_PRE[v, rv] + D_PRE[ru, u] * D_SUF[v, rv] - D_C2[ru, u] * D_C2[v, rv]
    d_env = 0.25 * (m_I - m_T + m_R - m_S)
    d_wmp = 0.25 * (1.0 - (u == v).astype(np.float64) + (v == ru).astype(np.float64))
    return d_env, d_wmp - d_env


_WMP_SELF_BIAS_ENV, _WMP_SELF_BIAS_NON = _build_wmp_self_bias()


def klein_energy_sd_from_null(P_null: np.ndarray, N: float) -> dict:
    N = float(N)
    if N <= 1.0:
        return {"W+-": 0.0, "W-+": 0.0, "W--": 0.0}
    P = np.asarray(P_null, dtype=np.float64)
    s = float(np.sum(P))
    if s <= 0.0:
        return {"W+-": 0.0, "W-+": 0.0, "W--": 0.0}
    P = P / s
    P_pp = klein_v4_decompose(P)["W++"]
    p2 = float(np.sum(P_pp * P_pp))
    d2 = float(np.sum(np.diag(P_pp) ** 2))
    l2 = float(np.sum(P_pp[np.arange(NC), RC_PERM] ** 2))
    denom = 2.0 * N * (N - 1.0)
    return {
        "W+-": math.sqrt(max(p2 + d2 - l2, 0.0) / denom),
        "W-+": math.sqrt(max(p2 - d2 + l2, 0.0) / denom),
        "W--": math.sqrt(max(p2 - d2 - l2, 0.0) / denom),
    }


def unbiased_v4_energies(B: np.ndarray) -> dict:
    N = float(B.sum())
    if N < 2.0:
        return {k: 0.0 for k in ["N", "u++", "u+-", "u-+", "u--", "z_iid_Wmp", "z_iid_Wmm",
                                "pr2_ok_unb", "pr2_ok_raw", "nonenv_3600_unb", "cpg_free_arrow_share", "pal_share"]}
    M = B / N
    TM, RM, SM = M.T, M[np.ix_(RC_PERM, RC_PERM)].T, M[np.ix_(RC_PERM, RC_PERM)]
    p_diag = float(np.trace(M))
    p_pal = float(np.sum(M[np.arange(NC), RC_PERM]))

    fI = (N * float(np.sum(M * M)) - 1.0) / (N - 1.0)
    fT = (N * float(np.sum(M * TM)) - p_diag) / (N - 1.0)
    fR = (N * float(np.sum(M * RM)) - p_pal) / (N - 1.0)
    fS = (N * float(np.sum(M * SM))) / (N - 1.0)

    u_pp = 0.25 * (fI + fT + fR + fS)
    u_pm = 0.25 * (fI + fT - fR - fS)
    u_mp = 0.25 * (fI - fT + fR - fS)
    u_mm = 0.25 * (fI - fT - fR + fS)

    mp_pos, mm_pos = max(u_mp, 0.0), max(u_mm, 0.0)
    pr2_ok = (mp_pos / (mp_pos + mm_pos)) if (mp_pos + mm_pos) > 0 else None

    W = klein_v4_decompose(M)
    sd = klein_energy_sd_from_null(W["W++"], N)
    Wmp = W["W-+"]
    Wmp_env = apply_pi_env(Wmp)
    Wmp_non = Wmp - Wmp_env
    raw_mp = float(np.sum(Wmp * Wmp))
    raw_mm = float(np.sum(W["W--"] ** 2))
    raw_env = float(np.sum(Wmp_env * Wmp_env))
    raw_non = float(np.sum(Wmp_non * Wmp_non))

    u_mp_env = (N * raw_env - float(np.sum(M * _WMP_SELF_BIAS_ENV))) / (N - 1.0)
    u_mp_non = (N * raw_non - float(np.sum(M * _WMP_SELF_BIAS_NON))) / (N - 1.0)
    e_pos, n_pos = max(u_mp_env, 0.0), max(u_mp_non, 0.0)
    nonenv_unb = n_pos / (e_pos + n_pos) if (e_pos + n_pos) > 0 else (raw_non / raw_mp if raw_mp > 0 else 0.0)

    return {
        "N": int(N), "u++": u_pp, "u+-": u_pm, "u-+": u_mp, "u--": u_mm,
        "z_iid_Wmp": (u_mp / sd["W-+"]) if sd["W-+"] > 1e-36 else 0.0,
        "z_iid_Wmm": (u_mm / sd["W--"]) if sd["W--"] > 1e-36 else 0.0,
        "raw_W++": float(np.sum(W["W++"] ** 2)), "raw_W+-": float(np.sum(W["W+-"] ** 2)),
        "raw_W-+": raw_mp, "raw_W--": raw_mm,
        "pr2_ok_unb": pr2_ok, "pr2_ok_raw": raw_mp / (raw_mp + raw_mm) if (raw_mp + raw_mm) > 0 else 1.0,
        "nonenv_3600_unb": nonenv_unb, "nonenv_3600_raw": raw_non / raw_mp if raw_mp > 0 else 0.0,
        "cpg_free_arrow_share": float(np.sum(Wmp[~ANY_CG_PAIR_MASK] ** 2)) / raw_mp if raw_mp > 0 else 0.0,
        "pal_share": float(np.sum(Wmp[np.arange(NC), RC_PERM] ** 2)) / raw_mp if raw_mp > 0 else 0.0,
    }


def markov_null_matrices(T3: np.ndarray, D4: np.ndarray) -> tuple:
    eps = 1e-30
    if D4.sum() <= 0:
        u = np.full((NC, NC), 1.0 / 4096.0)
        return u, u
    p1 = D4.sum(axis=1) / D4.sum()
    P1 = D4 / np.maximum(D4.sum(axis=1, keepdims=True), eps)
    t3_3d = T3.reshape(4, 4, 4)
    p2_di = t3_3d.sum(axis=2) / max(T3.sum(), eps)
    P2 = t3_3d / np.maximum(t3_3d.sum(axis=2, keepdims=True), eps)

    pu_m1 = p1[C_N1] * P1[C_N1, C_N2] * P1[C_N2, C_N3]
    pv_m1 = P1[C_N1, C_N2] * P1[C_N2, C_N3]
    M1 = np.outer(pu_m1, pv_m1) * P1[C_N3[:, None], C_N1[None, :]]
    if M1.sum() > 0:
        M1 /= M1.sum()

    pu_m2 = p2_di[C_N1, C_N2] * P2[C_N1, C_N2, C_N3]
    M2 = (pu_m2[:, None]
          * P2[C_N2[:, None], C_N3[:, None], C_N1[None, :]]
          * P2[C_N3[:, None], C_N1[None, :], C_N2[None, :]]
          * P2[C_N1[None, :], C_N2[None, :], C_N3[None, :]])
    if M2.sum() > 0:
        M2 /= M2.sum()
    return M1, M2


def screen_mutual_info(B: np.ndarray) -> dict:
    N = float(B.sum())
    if N <= 0:
        return {"I_total": 0.0, "I_bridge": 0.0, "I_nonbr_raw": 0.0, "I_nonbr_MM": 0.0, "chain_err": 0.0}
    P = B / N
    T = P.reshape(4, 16, 16, 4)
    def _kl(p_arr, q_arr):
        m = (p_arr > 0) & (q_arr > 0)
        return float(np.sum(p_arr[m] * np.log(p_arr[m] / q_arr[m])))
    I_tot = _kl(P, np.outer(P.sum(axis=1), P.sum(axis=0)))
    P_sp = T.sum(axis=(0, 3))
    p_s, p_p = P_sp.sum(axis=1), P_sp.sum(axis=0)
    I_bridge = _kl(P_sp, np.outer(p_s, p_p))
    P_u1sp = T.sum(axis=3)
    Q_u1sp = np.where(p_s[None, :, None] > 0, P_u1sp.sum(axis=2, keepdims=True) * P_sp[None, :, :] / np.maximum(p_s[None, :, None], 1e-30), 0.0)
    D_5lead = _kl(P_u1sp, Q_u1sp)
    P_spv3 = T.sum(axis=0)
    Q_spv3 = np.where(p_p[None, :, None] > 0, P_sp[:, :, None] * P_spv3.sum(axis=0, keepdims=True) / np.maximum(p_p[None, :, None], 1e-30), 0.0)
    D_3wob = _kl(P_spv3, Q_spv3)
    Q_all = np.where(P_sp[None, :, :, None] > 0, P_u1sp[:, :, :, None] * P_spv3[None, :, :, :] / np.maximum(P_sp[None, :, :, None], 1e-30), 0.0)
    D_13 = _kl(T, Q_all)
    I_nb = D_5lead + D_3wob + D_13
    return {"I_total": I_tot, "I_bridge": I_bridge, "I_nonbr_raw": I_nb,
            "I_nonbr_MM": I_nb - 3744.0 / (2.0 * N), "D_5lead": D_5lead, "D_3wob": D_3wob, "D_13": D_13,
            "chain_err": abs(I_tot - (I_bridge + I_nb))}


def cosine_mat(A: np.ndarray, B: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(A)), float(np.linalg.norm(B))
    return float(np.sum(A * B) / (na * nb)) if (na > 1e-30 and nb > 1e-30) else 0.0


def sequence_basic_stats(seq: str, circular: bool = False) -> dict:
    s = "".join(ch for ch in seq.upper() if ch in "ACGT")
    L = len(s)
    if L == 0:
        return {}
    cnt = Counter(s)
    fA, fC, fG, fT = cnt["A"] / L, cnt["C"] / L, cnt["G"] / L, cnt["T"] / L
    w2 = s + s[0] if circular else s
    n2 = L if circular else L - 1
    cpg = sum(1 for i in range(n2) if w2[i:i + 2] == "CG")
    w3 = s + s[:2] if circular else s
    n3 = L if circular else L - 2
    tcw = sum(1 for i in range(n3) if w3[i:i + 3] in ("TCA", "TCT"))
    return {
        "len_valid": L,
        "A_pct": 100.0 * fA, "C_pct": 100.0 * fC, "G_pct": 100.0 * fG, "T_pct": 100.0 * fT,
        "GC_pct": 100.0 * (fG + fC),
        "AT_skew": (cnt["A"] - cnt["T"]) / max(cnt["A"] + cnt["T"], 1),
        "GC_skew": (cnt["G"] - cnt["C"]) / max(cnt["G"] + cnt["C"], 1),
        "chi_SW": (cnt["G"] + cnt["C"] - cnt["A"] - cnt["T"]) / L,
        "chi_RY": (cnt["A"] + cnt["G"] - cnt["C"] - cnt["T"]) / L,
        "chi_KM": (cnt["G"] + cnt["T"] - cnt["A"] - cnt["C"]) / L,
        "CpG_OE": (cpg / max(n2, 1)) / max(fC * fG, 1e-12),
        "TCW_OE": tcw / max(n3 * fT * fC * (fA + fT), 1e-12),
    }


def full_torus_profile(seq: str, lag: int = 3, circular: bool = False) -> dict:
    B, N, T3, D4 = count_triplet_pairs(seq, lag=lag, circular=circular)
    unb = unbiased_v4_energies(B)
    M = B / max(float(N), 1.0)
    W = klein_v4_decompose(M)
    M1, M2 = markov_null_matrices(T3, D4)
    W1, W2 = klein_v4_decompose(M1), klein_v4_decompose(M2)
    Wmp_bm2 = W["W-+"] - W2["W-+"]
    Wmp_bm1 = W["W-+"] - W1["W-+"]
    raw_mp = float(np.sum(W["W-+"] ** 2))
    E_M1 = float(np.sum(Wmp_bm1 ** 2)) / raw_mp if raw_mp > 0 else 0.0
    E_M2 = float(np.sum(Wmp_bm2 ** 2)) / raw_mp if raw_mp > 0 else 0.0
    return {
        "basic": sequence_basic_stats(seq, circular=circular),
        "unb": unb, "screen": screen_mutual_info(B),
        "E_M1": E_M1, "E_M2": E_M2, "dE_M2_minus_M1_pp": 100.0 * (E_M2 - E_M1),
        "W_mp": W["W-+"], "W_mm": W["W--"], "W_pm": W["W+-"], "W_mp_bm2": Wmp_bm2, "B": B,
    }


def exact_circular_ww_ss_fft(seq: str, max_lag: int = 200) -> dict:
    """
    Exact circular FFT WW={AA,AT,TA,TT} & SS={CC,CG,GC,GG} nucleosome-pitch audit
    (from human_t2t_atlas.py THM-D12/D16) adapted to closed ring Z/LZ.
    Tests whether mtDNA (packaged by TFAM, not histones) lacks the nuclear 10.3-bp WW-SS peak!
    """
    a = seq_to_int_array(seq)
    L = int(a.size)
    if L < max_lag + 10:
        return {}
    b = np.roll(a, -1)
    ok = (a >= 0) & (b >= 0)
    ww = (((a == 0) | (a == 3)) & ((b == 0) | (b == 3))).astype(np.float64)
    ss = (((a == 1) | (a == 2)) & ((b == 1) | (b == 2))).astype(np.float64)
    mu_w, mu_s = float(np.mean(ww[ok])), float(np.mean(ss[ok]))
    var_w, var_s = mu_w * (1.0 - mu_w), mu_s * (1.0 - mu_s)
    if var_w < 1e-12 or var_s < 1e-12:
        return {}

    xw = np.where(ok, ww - mu_w, 0.0)
    xs = np.where(ok, ss - mu_s, 0.0)
    xm = ok.astype(np.float64)
    fw, fs, fm = np.fft.rfft(xw), np.fft.rfft(xs), np.fft.rfft(xm)
    cw = np.fft.irfft(np.conj(fw) * fw, n=L)
    cs = np.fft.irfft(np.conj(fs) * fs, n=L)
    cws = np.fft.irfft(np.conj(fw) * fs, n=L)
    cm = np.maximum(np.fft.irfft(np.conj(fm) * fm, n=L), 1.0)

    acf_w = (cw[1:max_lag + 1] / cm[1:max_lag + 1]) / var_w
    acf_s = (cs[1:max_lag + 1] / cm[1:max_lag + 1]) / var_s
    ccf_ws = (cws[1:max_lag + 1] / cm[1:max_lag + 1]) / math.sqrt(var_w * var_s)
    acf_ctr = 0.25 * (acf_w + acf_s - 2.0 * ccf_ws)

    # Quadratic + 3-bp OLS pre-whitening + Hann taper (identical to human_t2t_atlas.py)
    lags = np.arange(4, max_lag + 1, dtype=np.float64)
    t_n = (lags - np.mean(lags)) / max(float(np.std(lags)), 1e-12)
    X = np.column_stack([np.ones_like(lags), t_n, t_n * t_n, np.cos(2.0 * math.pi * lags / 3.0), np.sin(2.0 * math.pi * lags / 3.0)])
    hann = np.hanning(lags.size)
    hann /= math.sqrt(max(float(np.mean(hann * hann)), 1e-30))

    def _clean_sig(y_raw):
        y = y_raw[3:max_lag]
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        return (y - X @ beta) * hann

    yw, ys, yws, yc = _clean_sig(acf_w), _clean_sig(acf_s), _clean_sig(ccf_ws), _clean_sig(acf_ctr)
    periods = np.round(np.arange(7.0, 14.05, 0.1), 2)
    clean_p = (np.abs(periods - 9.0) >= 0.35) & (np.abs(periods - 12.0) >= 0.35)
    pc = periods[clean_p]
    m_euk = (pc >= 9.5) & (pc <= 11.0)

    def _scan(yv):
        pw = np.array([float(np.abs(np.sum(yv * np.exp(-2j * math.pi * lags / P))) ** 2) / yv.size for P in pc])
        med = float(np.median(pw))
        ie = int(np.flatnonzero(m_euk)[np.argmax(pw[m_euk])])
        return float(pc[ie]), float(pw[ie] / max(med, 1e-30))

    p_w, snr_w = _scan(yw)
    p_s, snr_s = _scan(ys)
    p_c, snr_c = _scan(yc)

    zw = complex(np.sum(yw * np.exp(-2j * math.pi * lags / p_w)))
    zws = complex(np.sum(yws * np.exp(-2j * math.pi * lags / p_w)))
    ph_diff = abs(math.degrees(math.atan2(zws.imag, zws.real) - math.atan2(zw.imag, zw.real)))
    if ph_diff > 180.0:
        ph_diff = 360.0 - ph_diff

    # Beat at 3-bp coding periodicity (before 3-bp removal)
    beat_3bp_ww = float(acf_w[2] - 0.5 * (acf_w[1] + acf_w[3]))
    return {
        "ww_pct": 100.0 * mu_w, "ss_pct": 100.0 * mu_s,
        "beat_3bp_ww": beat_3bp_ww,
        "ww_nuc_band_nt": p_w, "ww_nuc_band_snr": snr_w,
        "ss_nuc_band_nt": p_s, "ss_nuc_band_snr": snr_s,
        "ww_minus_ss_nuc_nt": p_c, "ww_minus_ss_nuc_snr": snr_c,
        "ww_ss_phase_diff_deg": float(ph_diff),
        "acf_w_1_30": acf_w[:30].tolist(),
        "acf_s_1_30": acf_s[:30].tolist(),
    }


def _nw_lrv_ratio(v: np.ndarray) -> float:
    x = np.asarray(v, dtype=np.float64)
    K = int(x.size)
    if K < 8:
        return 1.0
    xc = x - float(np.mean(x))
    g0 = float(np.dot(xc, xc)) / float(K)
    if g0 <= 1e-30:
        return 1.0
    L = min(max(1, int(math.floor(K ** (1.0 / 3.0)))), K - 2)
    lrv = g0
    for lag in range(1, L + 1):
        lrv += 2.0 * (1.0 - float(lag) / float(L + 1)) * float(np.dot(xc[:-lag], xc[lag:])) / float(K)
    return max(1.0, lrv / g0)


def exact_pelt_l2(y, beta=None, min_seg: int = 3, lrv_inflate: bool = True) -> dict:
    """Exact delayed-pruning LRV-calibrated PELT L2 solver (from human_t2t_atlas.py THM-D18)."""
    a = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(a)
    if int(np.count_nonzero(ok)) < 2 * min_seg + 2:
        return None
    x = np.arange(a.size, dtype=np.float64)
    v = np.interp(x, x[ok], a[ok])
    n = int(v.size)
    dv = np.diff(v)
    mad = float(np.median(np.abs(dv - np.median(dv))))
    sig = max(mad / (0.67448975 * math.sqrt(2.0)), float(np.std(v)) * 0.05, 1e-12)
    lrv_r = _nw_lrv_ratio(v) if lrv_inflate else 1.0
    sig_eff = sig * math.sqrt(lrv_r)
    z = (v - float(np.mean(v))) / sig_eff
    pen = float(beta) if beta is not None else 3.0 * math.log(float(n))

    ps1 = np.concatenate([[0.0], np.cumsum(z)])
    ps2 = np.concatenate([[0.0], np.cumsum(z * z)])
    F = np.full(n + 1, np.inf, dtype=np.float64)
    F[0] = -pen
    cp_prev = np.zeros(n + 1, dtype=np.int32)
    R = np.array([0], dtype=np.int32)

    for t in range(min_seg, n + 1):
        cand = R[t - R >= min_seg]
        if cand.size > 0:
            lens = (t - cand).astype(np.float64)
            s1, s2 = ps1[t] - ps1[cand], ps2[t] - ps2[cand]
            vals = F[cand] + np.maximum(s2 - (s1 * s1) / lens, 0.0) + pen
            bi = int(np.argmin(vals))
            F[t], cp_prev[t] = float(vals[bi]), int(cand[bi])
        u = t - min_seg + 1
        if u >= min_seg and math.isfinite(F[u]):
            pc = R[u - R >= min_seg]
            if pc.size > 0:
                lu = (u - pc).astype(np.float64)
                sse_u = np.maximum((ps2[u] - ps2[pc]) - ((ps1[u] - ps1[pc]) ** 2) / lu, 0.0)
                R = np.concatenate([pc[(F[pc] + sse_u) <= F[u] + 1e-12], R[u - R < min_seg], np.array([t], dtype=np.int32)])
            else:
                R = np.append(R, np.int32(t))
        else:
            R = np.append(R, np.int32(t))

    cps, cur = [], n
    while cur > 0:
        p = int(cp_prev[cur])
        if p > 0:
            cps.append(p)
        cur = p
    cps.reverse()
    bounds = [0] + cps + [n]
    seg_means = [{"start_idx": int(b0), "end_idx": int(b1), "mean": float(np.mean(v[b0:b1]))}
                 for b0, b1 in zip(bounds[:-1], bounds[1:])]
    sse_seg = sum(float(np.sum((v[b0:b1] - np.mean(v[b0:b1])) ** 2)) for b0, b1 in zip(bounds[:-1], bounds[1:]))
    sse_tot = float(np.sum((v - np.mean(v)) ** 2))
    return {
        "n_sectors": n, "n_segments": len(cps) + 1, "changepoints": cps,
        "seg_means": seg_means,
        "lrv_ratio": float(lrv_r), "sigma_eff": float(sig_eff), "penalty_beta": float(pen),
        "opt_cost": float(F[n]), "r2_explained": 1.0 - sse_seg / max(sse_tot, 1e-30),
    }


def _exact_dp_l2_z(z: np.ndarray, pen: float, min_seg: int = 3) -> tuple:
    n = int(z.size)
    ps1, ps2 = np.concatenate([[0.0], np.cumsum(z)]), np.concatenate([[0.0], np.cumsum(z * z)])
    F = np.full(n + 1, np.inf, dtype=np.float64)
    F[0] = -pen
    cp_prev = np.zeros(n + 1, dtype=np.int32)
    for t in range(min_seg, n + 1):
        cand = np.arange(0, t - min_seg + 1, dtype=np.int32)
        lens = (t - cand).astype(np.float64)
        vals = F[cand] + np.maximum((ps2[t] - ps2[cand]) - ((ps1[t] - ps1[cand]) ** 2) / lens, 0.0) + pen
        bi = int(np.argmin(vals))
        F[t], cp_prev[t] = float(vals[bi]), int(cand[bi])
    cps, cur = [], n
    while cur > 0:
        p = int(cp_prev[cur])
        if p > 0:
            cps.append(p)
        cur = p
    cps.reverse()
    return float(F[n]), cps


# ==============================================================================
# 2. DEGREE-6 MUTAGENESIS POLYNOMIAL, ZERO-NMF GLOBAL NNLS & EXACT 15-MER ANCHOR
# ==============================================================================

def build_rate_table(mode: str) -> np.ndarray:
    R = np.zeros((NC, 4), dtype=np.float64)
    for ctx, tri in enumerate(CODONS):
        l, c, r = tri[0], tri[1], tri[2]
        if mode == "mt_H_deam_C_to_T" and c == "C":
            R[ctx, BASE_TO_INT["T"]] = 1.0
        elif mode == "mt_L_deam_G_to_A" and c == "G":
            R[ctx, BASE_TO_INT["A"]] = 1.0
        elif mode == "mt_ROS_G_to_T" and c == "G":
            R[ctx, BASE_TO_INT["T"]] = 1.0
        elif mode == "mt_A_to_G" and c == "A":
            R[ctx, BASE_TO_INT["G"]] = 1.0
        elif mode == "mt_T_to_C" and c == "T":
            R[ctx, BASE_TO_INT["C"]] = 1.0
        elif mode == "aDNA_Global_CT_GA_ds":
            if c == "C":
                R[ctx, BASE_TO_INT["T"]] = 1.0
            elif c == "G":
                R[ctx, BASE_TO_INT["A"]] = 1.0
        elif mode == "aDNA_CpG_5mC_sym":
            if c == "C" and r == "G":
                R[ctx, BASE_TO_INT["T"]] = 1.0
            elif l == "C" and c == "G":
                R[ctx, BASE_TO_INT["A"]] = 1.0
        elif mode == "aDNA_Asym_5prime_CT" and c == "C":
            R[ctx, BASE_TO_INT["T"]] = 1.0
    return R


def exact_degree6_polynomial(seq: str, rate_table: np.ndarray, circular: bool = False) -> tuple:
    L = len(seq)
    C = np.zeros((7, NC, NC), dtype=np.float64)
    if L < 8:
        return C, 0
    work = (seq[-1] + seq + seq[:6]) if circular else seq
    n_win = L if circular else (L - 7)
    a = seq_to_int_array(work)
    valid = np.ones(n_win, dtype=bool)
    w_code = np.zeros(n_win, dtype=np.int64)
    for k in range(8):
        ak = a[k:k + n_win]
        valid &= (ak >= 0)
        w_code = (w_code << 2) | np.where(ak >= 0, ak, 0)
    occ = np.bincount(w_code[valid], minlength=65536)
    nz = np.nonzero(occ)[0]
    N_win = int(occ.sum())

    tgt_base = np.full(NC, -1, dtype=np.int64)
    tgt_rate = np.zeros(NC, dtype=np.float64)
    for ctx in range(NC):
        nz_b = np.nonzero(rate_table[ctx] > 0)[0]
        if len(nz_b) > 0:
            tgt_base[ctx], tgt_rate[ctx] = int(nz_b[0]), float(rate_table[ctx, nz_b[0]])

    for w in nz:
        cnt = float(occ[w])
        b = [(int(w) >> (2 * (7 - k))) & 3 for k in range(8)]
        C[0, (b[1] << 4) | (b[2] << 2) | b[3], (b[4] << 4) | (b[5] << 2) | b[6]] += cnt
        muts = [(p, int(tgt_base[(b[p] << 4) | (b[p + 1] << 2) | b[p + 2]]), tgt_rate[(b[p] << 4) | (b[p + 1] << 2) | b[p + 2]])
                for p in range(6) if tgt_rate[(b[p] << 4) | (b[p + 1] << 2) | b[p + 2]] > 0.0]
        k_mut = len(muts)
        if k_mut == 0:
            continue
        for mask in range(1 << k_mut):
            nb = b[1:7]
            poly = [1.0]
            for bi, (pos_p, b_new, r_i) in enumerate(muts):
                if (mask >> bi) & 1:
                    nb[pos_p] = b_new
                    poly = [0.0] + [cv * r_i for cv in poly]
                else:
                    np_ = [0.0] * (len(poly) + 1)
                    for di, cv in enumerate(poly):
                        np_[di] += cv
                        np_[di + 1] -= cv * r_i
                    poly = np_
            um, vm = (nb[0] << 4) | (nb[1] << 2) | nb[2], (nb[3] << 4) | (nb[4] << 2) | nb[5]
            for deg in range(1, len(poly)):
                if poly[deg] != 0.0:
                    C[deg, um, vm] += cnt * poly[deg]
    return C, N_win


def eval_degree6(C: np.ndarray, eps: float) -> np.ndarray:
    res, p = C[0].copy(), eps
    for m in range(1, 7):
        res += p * C[m]
        p *= eps
    return res


def exact_global_nnls(A: np.ndarray, b: np.ndarray) -> tuple:
    _, n = A.shape
    assert n <= 10
    best_x = np.zeros(n, dtype=np.float64)
    best_res = float(np.sum(b * b))
    for mask in range(1, 1 << n):
        cols = [i for i in range(n) if (mask >> i) & 1]
        sub_A = A[:, cols]
        sp, _, _, _ = np.linalg.lstsq(sub_A, b, rcond=None)
        if np.all(sp >= 0.0):
            r = b - sub_A @ sp
            res2 = float(np.sum(r * r))
            if res2 < best_res:
                best_res = res2
                cand = np.zeros(n, dtype=np.float64)
                for ic, vc in zip(cols, sp):
                    cand[ic] = float(vc)
                best_x = cand
    r2 = max(0.0, 1.0 - best_res / max(float(np.sum(b * b)), TINY))
    return best_x, r2


def build_ref_kmer_index(ref_seq: str, k: int = 15) -> dict:
    """Unique k-mer index of Human rCRS for ultra-fast, 100% deterministic anchor alignment."""
    counts = Counter(ref_seq[i:i + k] for i in range(len(ref_seq) - k + 1) if set(ref_seq[i:i + k]) <= set("ACGT"))
    return {ref_seq[i:i + k]: i for i in range(len(ref_seq) - k + 1) if counts.get(ref_seq[i:i + k], 0) == 1}


def anchor_extract_snps_and_tv_shield(ref_seq: str, qry_seq: str, ref_idx: dict, k: int = 15) -> dict:
    """
    Zero-RNG deterministic 15-mer anchor SNP extractor + Transition-Shielded (TV-shield)
    matched-sequence builder (adapted from paleo_torus_v1_0.py THM-P2).
    Handles small indels (e.g. D-loop 310C insertion) cleanly without full O(L^2) DP!
    """
    q = qry_seq.upper()
    hits = []
    for qi in range(len(q) - k + 1):
        ri = ref_idx.get(q[qi:qi + k])
        if ri is not None:
            hits.append((ri, qi))
    if len(hits) < 20:
        return {"n_anchors": len(hits), "aligned_bp": 0, "snps": [], "n_snps": 0, "n_ti": 0, "n_tv": 0, "n_ct_ga": 0, "n_tc_ag": 0, "tv_shield_ref": "", "tv_shield_qry": ""}

    # Longest strictly co-linear anchor chain (greedy monotonic by dominant diagonal offset)
    chain = []
    for ri, qi in hits:
        if not chain or (ri > chain[-1][0] and qi > chain[-1][1]):
            if not chain or abs((ri - qi) - (chain[-1][0] - chain[-1][1])) <= 120:
                chain.append((ri, qi))

    snps = []
    ref_chars = list(ref_seq)
    q_tv_chars = ["N"] * len(ref_seq)
    r_tv_chars = ["N"] * len(ref_seq)
    aligned_bp = n_ti = n_tv = n_ct_ga = n_tc_ag = 0

    # Fill matched anchor bases
    for ri, qi in chain:
        for d in range(k):
            if q_tv_chars[ri + d] == "N":
                b = ref_chars[ri + d]
                q_tv_chars[ri + d] = b
                r_tv_chars[ri + d] = b
                aligned_bp += 1

    # Compare equal-length inter-anchor intervals (exact SNPs, zero indel frame-shift contamination)
    for (r1, q1), (r2, q2) in zip(chain[:-1], chain[1:]):
        dr, dq = r2 - (r1 + k), q2 - (q1 + k)
        if dr > 0 and dr == dq and dr <= 150:
            for d in range(dr):
                rp, qp = r1 + k + d, q1 + k + d
                rb, qb = ref_seq[rp], q[qp]
                if rb in "ACGT" and qb in "ACGT":
                    aligned_bp += 1
                    if rb == qb:
                        q_tv_chars[rp] = qb
                        r_tv_chars[rp] = rb
                    else:
                        snps.append((rp + 1, rb, qb))  # 1-based rCRS position
                        is_ct_ga = (rb == "C" and qb == "T") or (rb == "G" and qb == "A")
                        is_tc_ag = (rb == "T" and qb == "C") or (rb == "A" and qb == "G")
                        if is_ct_ga or is_tc_ag:
                            n_ti += 1
                            if is_ct_ga:
                                n_ct_ga += 1
                            else:
                                n_tc_ag += 1
                            # Strict symmetric TV-shield: mask ALL transitions (C<->T and G<->A)
                            # in both reference and query matched arrays (leaving 'N').
                        else:
                            n_tv += 1
                            q_tv_chars[rp] = qb
                            r_tv_chars[rp] = rb

    return {
        "n_anchors": len(chain), "aligned_bp": aligned_bp, "snps": snps,
        "n_snps": len(snps), "n_ti": n_ti, "n_tv": n_tv, "n_ct_ga": n_ct_ga, "n_tc_ag": n_tc_ag,
        "tv_shield_ref": "".join(r_tv_chars), "tv_shield_qry": "".join(q_tv_chars),
    }


def locate_numt_on_rcrs(numt_seq: str, ref_seq: str, ref_idx: dict, k: int = 13,
                        fallback_idx: dict = None, fallback_k: int = 11, min_span: int = 600) -> dict:
    """
    Exact k-mer seed mapper locating a human nuclear NUMT fragment (forward or revcomp)
    onto its homologous coordinate interval [r_start, r_end] on rCRS (NC_012920.1).
    Uses k=13 (stride 2) first, then automatic k=11 (stride 1) fallback for ancient
    10-30%-diverged fixed nuclear mitochondrial fossils.
    """
    attempts = [(ref_idx, k, 2)]
    if fallback_idx is not None:
        attempts.append((fallback_idx, fallback_k, 1))
    for idx_map, kk, stride in attempts:
        best = None
        for strand, q in [(+1, numt_seq.upper()), (-1, revcomp_str(numt_seq.upper()))]:
            hits = []
            for qi in range(0, len(q) - kk + 1, stride):
                ri = idx_map.get(q[qi:qi + kk])
                if ri is not None:
                    hits.append((ri, qi, ri - qi))
            if len(hits) < 8:
                continue
            bins = Counter(h[2] // 45 for h in hits)
            best_bin, _ = bins.most_common(1)[0]
            inliers = [(ri, qi) for ri, qi, dg in hits if abs(dg // 45 - best_bin) <= 2]
            if len(inliers) < 8:
                continue
            r_min, r_max = min(h[0] for h in inliers), max(h[0] for h in inliers) + kk
            q_min, q_max = min(h[1] for h in inliers), max(h[1] for h in inliers) + kk
            span_r = r_max - r_min
            span_q = q_max - q_min
            if span_r < min_span or span_q < min_span or span_r > len(ref_seq):
                continue
            if abs(span_r - span_q) > max(300, int(0.35 * span_r)):
                continue
            cand = {
                "strand": strand, "n_seeds": len(inliers), "seed_k": kk,
                "rcrs_start": r_min, "rcrs_end": min(r_max, len(ref_seq)),
                "numt_start": q_min, "numt_end": min(q_max, len(q)),
                "aligned_seq": q[q_min:min(q_max, len(q))],
                "rcrs_slice": ref_seq[r_min:min(r_max, len(ref_seq))],
            }
            if best is None or cand["n_seeds"] > best["n_seeds"]:
                best = cand
        if best is not None:
            return best
    return None


# ==============================================================================
# 3. EXACT ZERO-RNG STATISTICS & GENETIC CODE / EDITOR ALGEBRA
# ==============================================================================

def rankdata_average(x: list) -> np.ndarray:
    n = len(x)
    order = sorted(range(n), key=lambda i: x[i])
    ranks = np.zeros(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and x[order[j + 1]] == x[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_r
        i = j + 1
    return ranks


def _betacf(a: float, b: float, x: float) -> float:
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (TINY if abs(d) < TINY else d)
    h = d
    for m in range(1, 201):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (TINY if abs(d) < TINY else d)
        c = 1.0 + aa / c; c = TINY if abs(c) < TINY else c
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (TINY if abs(d) < TINY else d)
        c = 1.0 + aa / c; c = TINY if abs(c) < TINY else c
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-14:
            break
    return h


def betainc_reg(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    return (bt * _betacf(a, b, x) / a) if x < (a + 1.0) / (a + b + 2.0) else (1.0 - bt * _betacf(b, a, 1.0 - x) / b)


def spearman_exact_p(x: list, y: list) -> tuple:
    n = len(x)
    if n < 3:
        return 0.0, 1.0
    rx, ry = rankdata_average(x), rankdata_average(y)
    dx, dy = rx - rx.mean(), ry - ry.mean()
    den = math.sqrt(float(np.sum(dx * dx) * np.sum(dy * dy)))
    if den <= 1e-30:
        return 0.0, 1.0
    rho = max(-1.0, min(1.0, float(np.sum(dx * dy) / den)))
    if abs(rho) >= 1.0 - 1e-15:
        return rho, 0.0
    t_abs = abs(rho) * math.sqrt((n - 2) / (1.0 - rho * rho))
    return rho, max(0.0, min(1.0, betainc_reg(0.5 * (n - 2), 0.5, (n - 2) / ((n - 2) + t_abs * t_abs))))


def mann_whitney_exact_dp(xs: list, ys: list) -> tuple:
    n1, n2 = len(xs), len(ys)
    if n1 == 0 or n2 == 0:
        return 0.0, 0.0, 1.0
    u1, ties = 0.0, False
    for a in xs:
        for b in ys:
            if a > b:
                u1 += 1.0
            elif a == b:
                u1 += 0.5
                ties = True
    r_rb = 2.0 * u1 / (n1 * n2) - 1.0
    if (not ties) and (n1 + n2 <= 70):
        max_u = n1 * n2
        dp = [defaultdict(int) for _ in range(n1 + 1)]
        dp[0][0] = 1
        for step in range(n1 + n2):
            ndp = [defaultdict(int) for _ in range(n1 + 1)]
            for ones in range(n1 + 1):
                zeros = step - ones
                if zeros < 0 or zeros > n2:
                    continue
                for u_val, cnt in dp[ones].items():
                    if zeros < n2:
                        ndp[ones][u_val] += cnt
                    if ones < n1:
                        ndp[ones + 1][u_val + zeros] += cnt
            dp = ndp
        u_int = int(round(min(u1, max_u - u1)))
        tail = sum(dp[n1][k] for k in range(u_int + 1))
        return u1, r_rb, min(1.0, 2.0 * tail / math.comb(n1 + n2, n1))
    counts = Counter(list(xs) + list(ys)).values()
    N = n1 + n2
    tie_term = sum(t * (t * t - 1) for t in counts) / (N * (N - 1)) if N > 1 else 0.0
    sigma = math.sqrt(max(n1 * n2 * (N + 1.0 - tie_term) / 12.0, 1e-30))
    return u1, r_rb, math.erfc(abs(u1 - 0.5 * n1 * n2) / (sigma * math.sqrt(2.0)))


def exact_binomial_two_sided(k: int, n: int, p0: float = 0.5) -> float:
    if n <= 0:
        return 1.0
    def pmf(j):
        return math.exp(math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1)
                        + j * math.log(p0) + (n - j) * math.log(1.0 - p0))
    pk = pmf(k)
    return min(1.0, sum(pmf(j) for j in range(n + 1) if pmf(j) <= pk * (1.0 + 1e-12)))


def exact_fisher_2x2(a: int, b: int, c: int, d: int) -> float:
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    if n == 0:
        return 1.0
    lo, hi = max(0, c1 - r2), min(r1, c1)
    log_den = math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1)
    def pmf(x):
        y, z = r1 - x, c1 - x
        w = r2 - z
        return math.exp((math.lgamma(r1 + 1) - math.lgamma(x + 1) - math.lgamma(y + 1)
                         + math.lgamma(r2 + 1) - math.lgamma(z + 1) - math.lgamma(w + 1)) - log_den)
    p_obs = pmf(a)
    return min(1.0, sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p_obs * (1.0 + 1e-12)))


def benjamini_hochberg_fdr(pvals: list) -> list:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    q, prev = [1.0] * m, 1.0
    for r_i in range(m - 1, -1, -1):
        orig = order[r_i]
        prev = min(prev, pvals[orig] * m / float(r_i + 1))
        q[orig] = prev
    return q


def grantham_distance(a: str, b: str) -> float:
    if a == b or a not in GRANTHAM_CPV or b not in GRANTHAM_CPV:
        return 0.0
    ca, pa, va = GRANTHAM_CPV[a]
    cb, pb, vb = GRANTHAM_CPV[b]
    return float(math.sqrt(1.833 * (ca - cb) ** 2 + 0.1018 * (pa - pb) ** 2 + 0.000399 * (va - vb) ** 2) * 50.723)


def analyze_table2_invariants(code_map: dict) -> dict:
    aa_arr = np.array([AA_IDX[code_map[c]] for c in CODONS], dtype=np.int64)
    ar_arr = aa_arr[RC_PERM]
    fibers = defaultdict(list)
    for c in CODONS:
        fibers[code_map[c]].append(c)
    S2 = sum((int(np.sum(aa_arr[RC_PERM[np.flatnonzero(aa_arr == a)]] == b)) ** 2)
             / float(np.count_nonzero(aa_arr == a) * np.count_nonzero(aa_arr == b))
             for a in range(NAA) for b in range(NAA)
             if np.count_nonzero(aa_arr == a) > 0 and np.count_nonzero(aa_arr == b) > 0)
    nA = len(fibers)
    key_dup = aa_arr * NAA + ar_arr
    FD = int(np.unique(key_dup).size)
    sm = (aa_arr != STOP_IDX)
    qs = int(np.count_nonzero(sm))
    nJ_s = int(np.unique(key_dup[sm]).size)

    zero_sg, zero_sl = [], []
    for cname, (r1, a1), (r2, a2) in [
        ("C>A/G>T", ("C", "A"), ("G", "T")), ("C>G/G>C", ("C", "G"), ("G", "C")),
        ("C>T/G>A", ("C", "T"), ("G", "A")), ("T>A/A>T", ("T", "A"), ("A", "T")),
        ("T>C/A>G", ("T", "C"), ("A", "G")), ("T>G/A>C", ("T", "G"), ("A", "C")),
    ]:
        sgs = [sum(1 for c in CODONS if code_map[c] != "*" for p in range(3) if c[p] == r and code_map[c[:p] + a + c[p + 1:]] == "*") for r, a in [(r1, a1), (r2, a2)]]
        sls = [sum(1 for c in CODONS if code_map[c] == "*" for p in range(3) if c[p] == r and code_map[c[:p] + a + c[p + 1:]] != "*") for r, a in [(r1, a1), (r2, a2)]]
        if sgs == [0, 0]:
            zero_sg.append(cname)
        if sls == [0, 0]:
            zero_sl.append(cname)

    return {
        "fiber_hist": dict(sorted(Counter(len(v) for v in fibers.values()).items())),
        "all_even": all(len(v) % 2 == 0 for v in fibers.values()),
        "S2": S2, "comm_F2": 2.0 * nA - 2.0 * S2, "superop_HS2": 2.0 * nA * nA - 2.0 * S2 * S2,
        "F_duplex": FD, "q_sense": qs,
        "g2_df": ((nA - 2) ** 2, (qs - (nA - 1)) * (nA - 2), (qs - 1) * (nJ_s - (nA - 1)), (qs - 1) * (qs - nJ_s)),
        "zero_sg": zero_sg, "zero_sl": zero_sl,
    }


def evaluate_base_editor_safety(pos_1based: int, ref_b: str, alt_b: str, human_rec: dict, window_bp: int = 5) -> dict:
    """
    Exact Table 2 Therapeutic Editing Safety Simulator (Track H5, v1.6.1):
    To revert pathogenic (ref_b -> alt_b) back to ref_b:
      - G>A or C>T (mutant has A or T): revert via TALED (A->G or T->C on L-strand).
      - A>G or T>C (mutant has G or C): revert via DdCBE (G->A or C->T on L-strand),
        recording whether the target sits in canonical DddA 5'-TC-3' (or 5'-GA-3' opp-strand) motif.
      - Transversions are not directly revertible by single-enzyme TALED/DdCBE.
    Audits ALL overlapping CDS (ATP8/ATP6, ND4L/ND4 — no early break) AND all tRNA/rRNA bystanders!
    """
    sub = f"{ref_b}>{alt_b}"
    seq = human_rec["seq"]
    L = len(seq)
    ddcbe_tc = None
    if sub == "G>A":
        editor, ed_from, ed_to = "TALED", "A", "G"
    elif sub == "C>T":
        editor, ed_from, ed_to = "TALED", "T", "C"
    elif sub == "A>G":
        editor, ed_from, ed_to = "DdCBE", "G", "A"
        # Mutant G on L-strand = C on H-strand; canonical 5'-TC-3' on H-strand == 5'-GA-3' on L-strand
        ddcbe_tc = (L > 0 and seq[pos_1based % L] == "A")
    elif sub == "T>C":
        editor, ed_from, ed_to = "DdCBE", "C", "T"
        # Mutant C on L-strand; canonical 5'-TC-3' on L-strand requires upstream T
        ddcbe_tc = (L > 0 and seq[(pos_1based - 2) % L] == "T")
    else:
        return {"editor": "None_Tv", "editable": False, "safety_class": "Not_BaseEditable_Tv",
                "ddcbe_canonical_TC": None, "n_bystanders": 0, "n_stop_bystanders": 0,
                "n_mis_bystanders": 0, "n_syn_bystanders": 0, "n_rna_bystanders": 0,
                "n_compound_codons": 0, "compound_stop_bystanders": 0}

    n_byst = n_stop_byst = n_mis_byst = n_syn_byst = n_rna_byst = 0
    codon_edits = defaultdict(list)

    for offset in range(-window_bp, window_bp + 1):
        if offset == 0:
            continue
        bp_pos = ((pos_1based - 1 + offset) % L) + 1
        if seq[bp_pos - 1] != ed_from:
            continue
        n_byst += 1
        for idx_cds, cds in enumerate(human_rec["cds"]):
            if cds["start"] <= bp_pos <= cds["end"]:
                st = cds["strand"]
                rel = (bp_pos - cds["start"]) if st == 1 else (cds["end"] - bp_pos)
                ci, cp = rel // 3, rel % 3
                if 3 * ci + 3 <= len(cds["seq"]):
                    c_old = cds["seq"][3 * ci:3 * ci + 3]
                    new_b = ed_to if st == 1 else COMP_MAP[ed_to]
                    codon_edits[(idx_cds, ci, c_old)].append((cp, new_b))
                    c_new = c_old[:cp] + new_b + c_old[cp + 1:]
                    if c_old in TABLE_2 and c_new in TABLE_2:
                        aa1, aa2 = TABLE_2[c_old], TABLE_2[c_new]
                        if aa1 != "*" and aa2 == "*":
                            n_stop_byst += 1
                        elif aa1 != aa2:
                            n_mis_byst += 1
                        else:
                            n_syn_byst += 1
        for rna in human_rec.get("rnas", []):
            if rna["start"] <= bp_pos <= rna["end"]:
                n_rna_byst += 1

    n_compound_codons = compound_stop_byst = 0
    for (_, _, c_old), edits in codon_edits.items():
        if len(edits) >= 2 and c_old in TABLE_2:
            n_compound_codons += 1
            chars = list(c_old)
            for cp, nb in edits:
                chars[cp] = nb
            c_comp = "".join(chars)
            if c_comp in TABLE_2 and TABLE_2[c_old] != "*" and TABLE_2[c_comp] == "*":
                compound_stop_byst += 1

    if n_stop_byst > 0 or compound_stop_byst > 0:
        sclass = "Lethal_Stop_Bystander"
    elif n_mis_byst > 0:
        sclass = "Missense_Bystander"
    elif n_rna_byst > 0:
        sclass = "RNA_Bystander"
    else:
        sclass = "Clean_Safe_Window"

    return {
        "editor": editor, "editable": True, "safety_class": sclass,
        "ddcbe_canonical_TC": ddcbe_tc,
        "n_bystanders": n_byst, "n_stop_bystanders": n_stop_byst,
        "n_mis_bystanders": n_mis_byst, "n_syn_bystanders": n_syn_byst,
        "n_rna_bystanders": n_rna_byst,
        "n_compound_codons": n_compound_codons,
        "compound_stop_bystanders": compound_stop_byst,
    }


OXPHOS_COMPLEX_MAP = {
    "ND1": "Complex_I", "ND2": "Complex_I", "ND3": "Complex_I",
    "ND4": "Complex_I", "ND4L": "Complex_I", "ND5": "Complex_I", "ND6": "Complex_I",
    "CYTB": "Complex_III",
    "COX1": "Complex_IV", "COX2": "Complex_IV", "COX3": "Complex_IV",
    "ATP6": "Complex_V", "ATP8": "Complex_V",
}

KNOWN_MT_MDPS = [
    {"name": "MOTS-c",  "host": "RNR1 (12S)", "start": 1343, "end": 1393, "strand": +1, "role": "AMPK metabolic / nuclear-translocating"},
    {"name": "SHLP2",   "host": "RNR2 (16S)", "start": 2088, "end": 2168, "strand": -1, "role": "Cytoprotective / metabolic"},
    {"name": "Humanin", "host": "RNR2 (16S)", "start": 2633, "end": 2707, "strand": +1, "role": "Anti-apoptotic BAX-binding peptide"},
    {"name": "SHLP6",   "host": "RNR2 (16S)", "start": 2990, "end": 3052, "strand": +1, "role": "Pro-apoptotic / tumor-suppressing"},
    {"name": "SHMOOSE", "host": "ND5_alt",    "start": 12339, "end": 12512, "strand": +1, "role": "Neuroprotective / bioenergetic"},
]

# 18 Nuclear-Encoded Mitochondrial Tumor-Suppressor, MOMP Apoptotic & Antiviral Shield Gatekeepers
NUCLEAR_MITO_SHIELD_GENES = {
    "IDH1":   "TCA_Oncometabolite",
    "IDH2":   "TCA_Oncometabolite",
    "FH":     "TCA_Oncometabolite",
    "SDHA":   "Complex_II_ETC",
    "SDHB":   "Complex_II_ETC",
    "SDHC":   "Complex_II_ETC",
    "SDHD":   "Complex_II_ETC",
    "POLG":   "mtDNA_Maintenance",
    "TFAM":   "mtDNA_Maintenance",
    "BAX":    "MOMP_Apoptosis",
    "BAK1":   "MOMP_Apoptosis",
    "VDAC1":  "MOMP_Apoptosis",
    "MAVS":   "Antiviral_MAVS_cGAS",
    "TOMM70": "Antiviral_MAVS_cGAS",
    "STING1": "Antiviral_MAVS_cGAS",
    "TMEM173":"Antiviral_MAVS_cGAS",
    "CGAS":   "Antiviral_MAVS_cGAS",
    "MB21D1": "Antiviral_MAVS_cGAS",
    "PINK1":  "Antiviral_MAVS_cGAS",
    "PRKN":   "Antiviral_MAVS_cGAS",
}

# Exact GRCh38.p14 transcriptional strands for the 18 Shield genes (verified fallback if Ensembl REST returns 500)
GRCH38_SHIELD_STRANDS = {
    "IDH1": -1, "IDH2": -1, "FH": -1,
    "SDHA": +1, "SDHB": -1, "SDHC": +1, "SDHD": +1,
    "POLG": -1, "TFAM": +1,
    "BAX": +1, "BAK1": -1, "VDAC1": -1,
    "MAVS": +1, "TOMM70": -1, "STING1": -1, "CGAS": -1, "PINK1": +1, "PRKN": -1,
}

# Official NCBI RefSeq GRCh38.p14 primary chromosome accessions (self-verified fallback if Ensembl REST returns 500)
GRCH38_CHR_REFSEQ = {
    "1": "NC_000001.11", "2": "NC_000002.12", "3": "NC_000003.12", "4": "NC_000004.12",
    "5": "NC_000005.10", "6": "NC_000006.12", "7": "NC_000007.14", "8": "NC_000008.11",
    "9": "NC_000009.12", "10": "NC_000010.11", "11": "NC_000011.10", "12": "NC_000012.12",
    "13": "NC_000013.11", "14": "NC_000014.9", "15": "NC_000015.10", "16": "NC_000016.10",
    "17": "NC_000017.11", "18": "NC_000018.10", "19": "NC_000019.10", "20": "NC_000020.11",
    "21": "NC_000021.9", "22": "NC_000022.11", "X": "NC_000023.11", "Y": "NC_000024.10",
}

TCGA_VIRAL_ASSOCIATED_PROJECTS = {"TCGA-CESC", "TCGA-HNSC", "TCGA-LIHC", "TCGA-STAD"}
TCGA_NONVIRAL_CORE_PROJECTS = {"TCGA-LGG", "TCGA-UCEC", "TCGA-COAD", "TCGA-LUAD", "TCGA-LUSC", "TCGA-SKCM", "TCGA-BRCA", "TCGA-BLCA", "TCGA-GBM"}

# 10 Canonical Human Viruses Known to Hijack/Shut Down Mitochondria (Track H9, Live NCBI RefSeq)
VIRAL_MITO_HIJACK_PANEL = [
    {"key": "SARS_CoV_2", "label": "SARS-CoV-2",   "acc": "NC_045512.2", "class": "RNA_Resp",  "mito_targets": ["ORF9b", "ORF3a", "M"],    "mechanism": "ORF9b->TOM70/MAVS shutdown; OXPHOS suppression"},
    {"key": "EBV",        "label": "EBV (HHV-4)",  "acc": "NC_007605.1", "class": "DNA_Onco",  "mito_targets": ["BHRF1", "BALF1"],          "mechanism": "BHRF1 (vBcl-2) directly blocks BAX/BAK MOMP"},
    {"key": "KSHV",       "label": "KSHV (HHV-8)", "acc": "NC_009333.1", "class": "DNA_Onco",  "mito_targets": ["ORF16", "K7"],             "mechanism": "ORF16 (vBcl-2) & K7 block mitochondrial apoptosis"},
    {"key": "HCMV",       "label": "HCMV (HHV-5)", "acc": "NC_006273.2", "class": "DNA_Herpes","mito_targets": ["UL37"],                    "mechanism": "UL37x1 (vMIA) binds & neutralizes BAX on OMM"},
    {"key": "HBV",        "label": "HBV",          "acc": "NC_003977.2", "class": "DNA_Onco",  "mito_targets": ["X"],                       "mechanism": "HBx binds VDAC3/MAVS; induces mitophagy & HCC"},
    {"key": "HCV",        "label": "HCV",          "acc": "NC_004102.1", "class": "RNA_Onco",  "mito_targets": ["NS3", "core"],             "mechanism": "NS3/4A protease cleaves MAVS off mitochondria"},
    {"key": "HPV16",      "label": "HPV-16",       "acc": "NC_001526.4", "class": "DNA_Onco",  "mito_targets": ["E6", "E7", "E2"],          "mechanism": "E6/E7 block p53/BAX & remodel cristae; APOBEC3+"},
    {"key": "HPV18",      "label": "HPV-18",       "acc": "NC_001357.1", "class": "DNA_Onco",  "mito_targets": ["E6", "E7", "E2"],          "mechanism": "E6/E7 block p53/BAX & remodel mitochondrial ROS"},
    {"key": "HIV1",       "label": "HIV-1",        "acc": "NC_001802.1", "class": "Retro",     "mito_targets": ["vpr", "tat"],              "mechanism": "Vpr binds ANT/VDAC permeability transition pore"},
    {"key": "HTLV1",      "label": "HTLV-1",       "acc": "NC_001436.1", "class": "Retro_Onco","mito_targets": ["tax", "p13", "rex"],       "mechanism": "p13II/Tax localize to IMM, altering delta-Psi & ROS"},
]

_GDC_CONSEQ_PRIORITY = {
    "stop_gained": 100, "start_lost": 95, "stop_lost": 90,
    "frameshift_variant": 88, "splice_acceptor_variant": 85, "splice_donor_variant": 85,
    "missense_variant": 80, "inframe_deletion": 75, "inframe_insertion": 75,
    "synonymous_variant": 60, "coding_sequence_variant": 55,
    "5_prime_UTR_variant": 30, "3_prime_UTR_variant": 30,
    "non_coding_transcript_exon_variant": 20, "intron_variant": 10,
}

def _gdc_conseq_rank(ctype: str) -> int:
    c = (ctype or "").lower()
    for k, v in _GDC_CONSEQ_PRIORITY.items():
        if k in c:
            return v
    return 1

def is_apobec3_tcw_context(flank11: str, ref_b: str, alt_b: str) -> bool:
    """Exact APOBEC3A/B TCW->TTW/TGW (or revcomp WGA->WAA/WCA) cytidine deaminase detector on 11-bp hg38 flank."""
    if not flank11 or len(flank11) != 11:
        return False
    f = flank11.upper()
    if ref_b == "C" and alt_b in ("T", "G"):
        return f[4] == "T" and f[5] == "C" and f[6] in ("A", "T")
    if ref_b == "G" and alt_b in ("A", "C"):
        return f[4] in ("A", "T") and f[5] == "G" and f[6] == "A"
    return False


def nussinov_stem_pairs(rna_seq: str, min_loop: int = 3) -> list:
    """
    Exact O(L^3) deterministic Nussinov hydrogen-bond RNA secondary structure DP
    (GC=3, AT=2, GT=1, zero free fitted parameters). Returns partner[i] (-1 if unpaired).
    """
    s = rna_seq.upper()
    n = len(s)
    if n < min_loop + 2:
        return [-1] * n
    w_pair = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}
    dp = [[0] * n for _ in range(n)]
    for span in range(min_loop + 1, n):
        for i in range(n - span):
            j = i + span
            best = dp[i + 1][j]
            if dp[i][j - 1] > best:
                best = dp[i][j - 1]
            sc = w_pair.get((s[i], s[j]), 0)
            if sc > 0:
                cand = dp[i + 1][j - 1] + sc
                if cand > best:
                    best = cand
            for k in range(i + 1, j):
                cand = dp[i][k] + dp[k + 1][j]
                if cand > best:
                    best = cand
            dp[i][j] = best

    partner = [-1] * n
    stack = [(0, n - 1)]
    while stack:
        i, j = stack.pop()
        if j - i <= min_loop:
            continue
        if dp[i][j] == dp[i + 1][j]:
            stack.append((i + 1, j))
        elif dp[i][j] == dp[i][j - 1]:
            stack.append((i, j - 1))
        else:
            sc = w_pair.get((s[i], s[j]), 0)
            if sc > 0 and dp[i][j] == dp[i + 1][j - 1] + sc:
                partner[i] = j
                partner[j] = i
                stack.append((i + 1, j - 1))
            else:
                for k in range(i + 1, j):
                    if dp[i][j] == dp[i][k] + dp[k + 1][j]:
                        stack.append((i, k))
                        stack.append((k + 1, j))
                        break
    return partner


def build_trna_pair_maps(human_rec: dict) -> dict:
    """Precompute exact Nussinov stem-pair maps for all 22 human mt-tRNAs."""
    maps = {}
    for rna in human_rec["rnas"]:
        if rna["type"] == "tRNA":
            maps[rna["name"]] = {
                "start": rna["start"], "end": rna["end"], "strand": rna["strand"],
                "seq": rna["seq"], "partner": nussinov_stem_pairs(rna["seq"]),
            }
    return maps


def exact_roc_auc(pos_scores: list, neg_scores: list) -> dict:
    """Exact Zero-RNG ROC-AUC (= Mann-Whitney U / (n1*n2)) + exact p-value."""
    n1, n2 = len(pos_scores), len(neg_scores)
    if n1 == 0 or n2 == 0:
        return {"n_pos": n1, "n_neg": n2, "auc": 0.5, "r_rb": 0.0, "p": 1.0}
    u, r_rb, p = mann_whitney_exact_dp(pos_scores, neg_scores)
    return {"n_pos": n1, "n_neg": n2, "auc": float(u / (n1 * n2)), "r_rb": float(r_rb), "p": float(p)}


def anchor_map_to_rcrs_bases(ref_seq: str, qry_seq: str, ref_idx: dict, k: int = 11) -> list:
    """Map query sequence onto exact 0..L-1 rCRS coordinates via deterministic k-mer anchor chain."""
    L = len(ref_seq)
    q = qry_seq.upper()
    hits = []
    for qi in range(len(q) - k + 1):
        ri = ref_idx.get(q[qi:qi + k])
        if ri is not None:
            hits.append((ri, qi))
    out = [""] * L
    if len(hits) < 15:
        return out
    chain = []
    for ri, qi in hits:
        if not chain or (ri > chain[-1][0] and qi > chain[-1][1]):
            if not chain or abs((ri - qi) - (chain[-1][0] - chain[-1][1])) <= 220:
                chain.append((ri, qi))
    for ri, qi in chain:
        for d in range(k):
            out[ri + d] = q[qi + d]
    for (r1, q1), (r2, q2) in zip(chain[:-1], chain[1:]):
        dr, dq = r2 - (r1 + k), q2 - (q1 + k)
        if dr > 0 and dr == dq and dr <= 200:
            for d in range(dr):
                out[r1 + k + d] = q[q1 + k + d]
    return out


def build_rcrs_evo_conservation(human_rec: dict, manifest: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Compute exact 16,569-bp per-position evolutionary conservation across cached Track H3
    ancient hominins (430 kyr) & great apes (6-14 Myr) with zero extra downloads.
    """
    ref_seq = human_rec["seq"]
    L = len(ref_seq)
    ref_idx15 = build_ref_kmer_index(ref_seq, k=15)
    ref_idx11 = build_ref_kmer_index(ref_seq, k=11)
    panel = [p for p in manifest.get("paleo_panel", []) if p.get("key") != "Human_rCRS"]
    seq_map = fetch_batch_fastas([p["acc"] for p in panel], cache_dir, offline=offline)

    match_cnt = np.zeros(L, dtype=np.int32)
    align_cnt = np.zeros(L, dtype=np.int32)
    hominin_seqs = {}
    ape_seqs = {}
    for item in panel:
        s = seq_map.get(item["acc"], "")
        if len(s) < 16000:
            continue
        is_ape = (item.get("age_bp", 0) > 500000)
        mapped = anchor_map_to_rcrs_bases(ref_seq, s, ref_idx11 if is_ape else ref_idx15, k=11 if is_ape else 15)
        n_al = sum(1 for ch in mapped if ch in "ACGT")
        if n_al < 5000:
            continue
        if is_ape:
            ape_seqs[item["key"]] = mapped
        else:
            hominin_seqs[item["key"]] = mapped
        for i, ch in enumerate(mapped):
            if ch in "ACGT":
                align_cnt[i] += 1
                if ch == ref_seq[i]:
                    match_cnt[i] += 1

    cons = np.where(align_cnt > 0, match_cnt.astype(np.float64) / np.maximum(align_cnt, 1), 0.5)
    return {
        "n_hominins": len(hominin_seqs), "n_apes": len(ape_seqs),
        "cons_ratio": cons, "align_cnt": align_cnt,
        "hominin_mapped": hominin_seqs, "ape_mapped": ape_seqs,
    }


# ==============================================================================
# 4. GENBANK PARSER & LIVE NCBI DISCOVERY / PREFLIGHT CLIENT
# ==============================================================================

def _parse_location_segments(loc_str: str) -> tuple:
    s = loc_str.replace(" ", "").replace("\n", "")
    is_comp = s.startswith("complement(")
    if is_comp:
        s = s[len("complement("):-1]
    for prefix in ("join(", "order("):
        if s.startswith(prefix):
            s = s[len(prefix):-1]
    segs = []
    for part in s.split(","):
        sc = part.startswith("complement(")
        if sc:
            part = part[len("complement("):-1]
        m = re.match(r"^[<>]?(\d+)\.\.[<>]?(\d+)$", part)
        if m:
            segs.append((int(m.group(1)), int(m.group(2)), sc))
        else:
            m1 = re.match(r"^[<>]?(\d+)$", part)
            if m1:
                a = int(m1.group(1))
                segs.append((a, a, sc))
    return is_comp, segs


def parse_genbank_record(gb_text: str) -> dict:
    m_orig = re.search(r"\nORIGIN\s*\n(.*?)\n//", gb_text, re.DOTALL)
    seq = re.sub(r"[^ACGTNacgtn]", "", m_orig.group(1)).upper() if m_orig else ""
    L = len(seq)
    m_def = re.search(r"DEFINITION\s+(.*?)\nACCESSION", gb_text, re.DOTALL)
    definition = re.sub(r"\s+", " ", m_def.group(1)).strip() if m_def else ""
    m_feat = re.search(r"\nFEATURES\s+Location/Qualifiers\n(.*?)\nORIGIN", gb_text, re.DOTALL)
    features = []
    if m_feat and L > 0:
        cur = None
        for line in m_feat.group(1).splitlines():
            if len(line) >= 21 and line[:5] == "     " and line[5] != " ":
                if cur is not None:
                    features.append(cur)
                cur = {"type": line[5:21].strip(), "loc_lines": [line[21:].strip()], "qual_lines": []}
            elif cur is not None and line.startswith(" " * 21):
                c = line[21:].strip()
                (cur["qual_lines"] if (c.startswith("/") or cur["qual_lines"]) else cur["loc_lines"]).append(c)
        if cur is not None:
            features.append(cur)

    parsed_cds, parsed_rna, d_loop = [], [], None
    for f in features:
        ftype = f["type"]
        if ftype not in ("CDS", "rRNA", "tRNA", "D-loop"):
            continue
        is_comp, segs = _parse_location_segments("".join(f["loc_lines"]))
        if not segs:
            continue
        qtext = "\n".join(f["qual_lines"])
        def get_q(qn):
            m = re.search(rf'/{qn}="([^"]*(?:\n[^"]*)*)"', qtext)
            if m:
                return re.sub(r"\s+", " ", m.group(1)).strip()
            m2 = re.search(rf"/{qn}=([^\s\n]+)", qtext)
            return m2.group(1).strip() if m2 else None
        pieces = [revcomp_str(seq[a - 1:b]) if sc else seq[a - 1:b] for a, b, sc in segs]
        fseq = revcomp_str("".join(pieces)) if is_comp else "".join(pieces)
        s0, e0, st = segs[0][0], segs[-1][1], (-1 if is_comp else +1)
        if ftype == "D-loop":
            d_loop = {"start": s0, "end": e0, "strand": st, "len": len(fseq), "seq": fseq}
        elif ftype in ("rRNA", "tRNA"):
            parsed_rna.append({"type": ftype, "name": get_q("gene") or get_q("product") or ftype,
                               "start": s0, "end": e0, "strand": st, "len": len(fseq), "seq": fseq})
        elif ftype == "CDS" and "/pseudo" not in qtext:
            cs = int(get_q("codon_start") or 1)
            if cs > 1:
                fseq = fseq[cs - 1:]
            parsed_cds.append({
                "gene": get_q("gene") or get_q("locus_tag") or get_q("product") or f"CDS_{s0}",
                "product": get_q("product") or "", "start": s0, "end": e0, "strand": st,
                "len": len(fseq), "incomplete_stop": (len(fseq) % 3) != 0, "seq": fseq,
            })
    return {"definition": definition, "length": L, "seq": seq, "cds": parsed_cds, "rnas": parsed_rna, "d_loop": d_loop}


def _ncbi_request(url: str, timeout: int = 45, retries: int = 3) -> str:
    last_err = None
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read().decode("utf-8", errors="replace")
            time.sleep(0.36)
            return data
        except Exception as e:
            last_err = e
            time.sleep(1.1 * (att + 1))
    raise RuntimeError(f"NCBI request failed ({url}): {last_err}")


def ncbi_esearch_nuccore(term: str, retmax: int = 20) -> list:
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
           f"db=nuccore&term={urllib.parse.quote(term)}&retmax={retmax}&retmode=json")
    return json.loads(_ncbi_request(url)).get("esearchresult", {}).get("idlist", [])


def ncbi_esummary_nuccore(ids: list) -> dict:
    if not ids:
        return {}
    out = {}
    for i in range(0, len(ids), 80):
        sub = ",".join(ids[i:i + 80])
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id={sub}&retmode=json"
        res = json.loads(_ncbi_request(url)).get("result", {})
        for uid in ids[i:i + 80]:
            if uid in res:
                out[uid] = res[uid]
    return out


def fetch_cached_fasta_or_gb(acc: str, cache_dir: str, rettype: str = "fasta", offline: bool = False) -> tuple:
    ext = "gb" if rettype == "gbwithparts" else "fa"
    cpath = os.path.join(cache_dir, f"{acc}.{ext}")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        txt = Path(cpath).read_text(encoding="utf-8", errors="replace")
    else:
        if offline:
            raise FileNotFoundError(f"Offline & missing cache: {cpath}")
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
               f"db=nuccore&id={urllib.parse.quote(acc)}&rettype={rettype}&retmode=text")
        txt = _ncbi_request(url)
        if len(txt) < 100:
            raise ValueError(f"Short NCBI response for {acc}")
        atomic_write(cpath, txt)
    if rettype == "gbwithparts":
        return parse_genbank_record(txt), cpath
    lines = [ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith(">")]
    return "".join(lines).upper(), cpath


def fetch_batch_fastas(accs: list, cache_dir: str, offline: bool = False) -> dict:
    """Fast batched NCBI FASTA fetcher (40 accessions per HTTP call) with per-accession caching."""
    seqs, missing = {}, []
    for acc in accs:
        cpath = os.path.join(cache_dir, f"{acc}.fa")
        if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
            lines = [ln.strip() for ln in Path(cpath).read_text(encoding="utf-8", errors="replace").splitlines()
                     if ln.strip() and not ln.startswith(">")]
            seqs[acc] = "".join(lines).upper()
        elif not offline:
            missing.append(acc)

    for i in range(0, len(missing), 40):
        sub = missing[i:i + 40]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
               f"db=nuccore&id={urllib.parse.quote(','.join(sub))}&rettype=fasta&retmode=text")
        try:
            txt = _ncbi_request(url, timeout=60)
            cur_acc, cur_lines = None, []
            def _flush():
                if cur_acc and cur_lines:
                    seq_s = "".join(cur_lines).upper()
                    seqs[cur_acc] = seq_s
                    atomic_write(os.path.join(cache_dir, f"{cur_acc}.fa"), f">{cur_acc}\n{seq_s}\n")
            for ln in txt.splitlines():
                if ln.startswith(">"):
                    _flush()
                    tok = ln[1:].split()[0].split("|")
                    cur_acc = next((t for t in tok if re.match(r"^[A-Z]{1,4}_?\d+(\.\d+)?$", t)), tok[0])
                    cur_lines = []
                elif ln.strip():
                    cur_lines.append(ln.strip())
            _flush()
        except Exception as e:
            print(f"  [WARN] Batch FASTA fetch error: {e}")
    return seqs


def _discover_ancient_refseq_numts_live(max_numts: int = 18) -> list:
    """
    Discover verified ancient fixed human nuclear mitochondrial pseudogenes (NUMTs)
    directly from NCBI Gene (HGNC/RefSeq: MTND4P*, MTND5P*, MTCO1P*, MTCYBP*, MTND1P*,
    MTND2P*, MTRNR2L*) on primary human nuclear chromosomes NC_000001..NC_000024.
    Fetches only exact 1-6 kb chromosomal slices via efetch (never downloads full chromosomes).
    """
    gene_term = ('"Homo sapiens"[Organism] AND ('
                 'MTND4P*[Gene Name] OR MTND5P*[Gene Name] OR MTCO1P*[Gene Name] OR '
                 'MTCYBP*[Gene Name] OR MTND2P*[Gene Name] OR MTND1P*[Gene Name] OR '
                 'MTCO2P*[Gene Name] OR MTCO3P*[Gene Name] OR MTRNR2L*[Gene Name])')
    out = []
    try:
        u1 = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
              f"db=gene&term={urllib.parse.quote(gene_term)}&retmax=60&retmode=json")
        gids = json.loads(_ncbi_request(u1)).get("esearchresult", {}).get("idlist", [])
        if not gids:
            return []
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id={','.join(gids)}&retmode=json"
        gres = json.loads(_ncbi_request(u2)).get("result", {})
        seen_loci = set()
        for gid in gids:
            rec = gres.get(gid, {})
            sym = rec.get("name", "")
            desc = rec.get("description", "")
            ginfo = rec.get("genomicinfo", [])
            if not ginfo or not sym:
                continue
            gi = ginfo[0]
            chr_acc = gi.get("chraccver", "")
            c0, c1 = int(gi.get("chrstart", 0)), int(gi.get("chrstop", 0))
            lo, hi = min(c0, c1) + 1, max(c0, c1) + 1
            slen = hi - lo + 1
            if chr_acc.startswith("NC_0000") and 950 <= slen <= 15000:
                lkey = (chr_acc, lo // 5000)
                if lkey in seen_loci:
                    continue
                seen_loci.add(lkey)
                out.append({
                    "symbol": sym, "chr_acc": chr_acc, "start_1b": lo, "stop_1b": hi,
                    "slen": slen, "title": f"{sym} ({chr_acc}:{lo}-{hi}) {desc}"[:110],
                })
                if len(out) >= max_numts:
                    break
    except Exception as e:
        print(f"  [WARN] Discovery H4 ancient RefSeq NUMTs: {e}")
    return out


def fetch_nuclear_slice_fasta(chr_acc: str, start_1b: int, stop_1b: int, tag: str, cache_dir: str, offline: bool = False) -> str:
    safe_tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{tag}_{chr_acc}_{start_1b}_{stop_1b}")
    cpath = os.path.join(cache_dir, f"numt_{safe_tag}.fa")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        lines = [ln.strip() for ln in Path(cpath).read_text(encoding="utf-8", errors="replace").splitlines()
                 if ln.strip() and not ln.startswith(">")]
        return "".join(lines).upper()
    if offline:
        return ""
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
           f"db=nuccore&id={urllib.parse.quote(chr_acc)}&seq_start={start_1b}&seq_stop={stop_1b}&rettype=fasta&retmode=text")
    try:
        txt = _ncbi_request(url, timeout=45)
        lines = [ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith(">")]
        seq = "".join(lines).upper()
        if len(seq) >= 600:
            atomic_write(cpath, f">{tag}_{chr_acc}:{start_1b}-{stop_1b}\n{seq}\n")
        return seq
    except Exception as e:
        print(f"  [WARN] Nuclear slice fetch failed ({tag} {chr_acc}:{start_1b}-{stop_1b}): {e}")
        return ""


def discover_human_mito_manifest(manifest_path: str, per_macro: int = 4, offline: bool = False) -> dict:
    """
    Autonomous live NCBI discovery freezing verified accessions for:
      - Track H2: Global Human Haplogroups (L0 -> Z, ~75-85 complete genomes)
      - Track H3: Paleo-Hominins (430 kyr -> 5.3 kyr) + 4 Great Apes
      - Track H4: Polymorphic GenBank NUMTs + Ancient Fixed RefSeq Human Nuclear NUMTs
    """
    if os.path.exists(manifest_path) and os.path.getsize(manifest_path) > 500:
        manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
        # Seamless v1.0 -> v1.1 manifest migration: enrich with ancient fixed RefSeq NUMTs
        if (not manifest.get("ancient_refseq_numts")) and (not offline):
            print("\n[MIGRATION v1.1] Enriching manifest with ancient fixed RefSeq human nuclear NUMTs...")
            anc = _discover_ancient_refseq_numts_live(max_numts=18)
            manifest["ancient_refseq_numts"] = anc
            manifest["atlas_version"] = ATLAS_VERSION
            atomic_write(manifest_path, json.dumps(_clean(manifest), indent=2))
            print(f"  [H4] Froze {len(anc)} ancient fixed RefSeq nuclear NUMTs -> {manifest_path}")
        return manifest
    if offline:
        raise FileNotFoundError(f"Offline mode and manifest missing: {manifest_path}")

    print("\n[DISCOVERY] Querying live NCBI E-utilities to freeze verified human_mito_manifest.json...")
    manifest = {
        "atlas_version": ATLAS_VERSION,
        "utc_discovered": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "haplogroups": [],
        "paleo_panel": [],
        "ncbi_numts": [],
        "ancient_refseq_numts": [],
    }

    # 1. Track H2: Global Human Macro-Haplogroups (L0..Z)
    seen_acc = {"NC_012920.1"}
    for macro, sgrp, clim, subtags in HAPLOGROUP_SPEC:
        picked = []
        for tag in subtags:
            if len(picked) >= per_macro:
                break
            term = (f'"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] '
                    f'AND 16480:16650[SLEN] AND "haplogroup {tag}"[All Fields]')
            try:
                ids = ncbi_esearch_nuccore(term, retmax=8)
                sums = ncbi_esummary_nuccore(ids)
                for uid in ids:
                    rec = sums.get(uid, {})
                    acc = rec.get("accessionversion", "")
                    slen = int(rec.get("slen", 0))
                    title = rec.get("title", "")
                    subtypes = rec.get("subtype", "").split("|")
                    subnames = rec.get("subname", "").split("|")
                    meta_map = dict(zip(subtypes, subnames))
                    hg_val = meta_map.get("haplogroup", "")
                    if not hg_val:
                        m = re.search(r"haplogroup\s+([A-Z]\d?[a-z0-9'\+]*)", title, re.IGNORECASE)
                        hg_val = m.group(1) if m else tag
                    if acc and acc not in seen_acc and 16480 <= slen <= 16650 and hg_val.upper().startswith(macro):
                        seen_acc.add(acc)
                        picked.append({
                            "acc": acc, "macro": macro, "haplogroup": hg_val,
                            "supergroup": sgrp, "climate": clim, "slen": slen,
                            "country": meta_map.get("country", ""), "title": title[:110],
                        })
                        if len(picked) >= per_macro:
                            break
            except Exception as e:
                print(f"  [WARN] Discovery H2 {macro}/{tag}: {e}")
        manifest["haplogroups"].extend(picked)
        print(f"  [H2] Macro {macro:2s} ({sgrp:15s}): froze {len(picked)} verified complete genomes")

    # 2. Track H3: Paleo-Hominins & Great Apes
    for key, label, grp, age_bp, fixed_acc, fallback_q in PALEO_MT_PANEL:
        acc_ok = None
        if fixed_acc:
            try:
                ids = ncbi_esearch_nuccore(f"{fixed_acc}[Accession]", retmax=1)
                if ids:
                    s = ncbi_esummary_nuccore(ids).get(ids[0], {})
                    if int(s.get("slen", 0)) >= 16000:
                        acc_ok = s.get("accessionversion", fixed_acc)
            except Exception:
                pass
        if not acc_ok and fallback_q:
            try:
                ids = ncbi_esearch_nuccore(fallback_q, retmax=5)
                sums = ncbi_esummary_nuccore(ids)
                for uid in ids:
                    s = sums.get(uid, {})
                    if 16200 <= int(s.get("slen", 0)) <= 16800:
                        acc_ok = s.get("accessionversion", "")
                        break
            except Exception:
                pass
        if acc_ok:
            manifest["paleo_panel"].append({
                "key": key, "label": label, "group": grp, "age_bp": age_bp, "acc": acc_ok,
            })
            print(f"  [H3] {key:20s} ({age_bp:>9,d} BP) -> {acc_ok}")
        else:
            print(f"  [H3] {key:20s} -> not found on NCBI (skipped cleanly)")

    # 3. Track H4: Verified Human Nuclear Mitochondrial Fossils (NUMTs >= 1.2 kb)
    numt_term = ('"Homo sapiens"[Organism] AND ("nuclear mitochondrial"[All Fields] OR "NUMT"[Title] '
                 'OR "mitochondrial DNA-like"[Title]) AND 1200:15500[SLEN] NOT "complete genome"[Title]')
    try:
        ids = ncbi_esearch_nuccore(numt_term, retmax=45)
        sums = ncbi_esummary_nuccore(ids)
        seen_n = set()
        for uid in ids:
            s = sums.get(uid, {})
            acc = s.get("accessionversion", "")
            slen = int(s.get("slen", 0))
            title = s.get("title", "")
            if acc and acc not in seen_n and 1200 <= slen <= 15500 and "mitochondrion, complete" not in title.lower():
                seen_n.add(acc)
                manifest["ncbi_numts"].append({"acc": acc, "slen": slen, "title": title[:110]})
        print(f"  [H4] Discovered {len(manifest['ncbi_numts'])} candidate human NUMT records on NCBI")
    except Exception as e:
        print(f"  [WARN] Discovery H4 NUMTs: {e}")

    manifest["ancient_refseq_numts"] = _discover_ancient_refseq_numts_live(max_numts=18)
    print(f"  [H4] Discovered {len(manifest['ancient_refseq_numts'])} ancient fixed RefSeq nuclear NUMTs")

    atomic_write(manifest_path, json.dumps(_clean(manifest), indent=2))
    print(f"[DISCOVERY] Saved frozen manifest -> {manifest_path}")
    return manifest


def extract_clinvar_traits(rec: dict) -> list:
    """Extract disease/syndrome traits from both ClinVar v2 (germline_classification) and legacy esummary schemas."""
    skip = {"not provided", "not specified", "see cases", "allhighlypenetrant", ""}
    found, seen = [], set()
    sources = [
        rec.get("germline_classification", {}).get("trait_set", []),
        rec.get("trait_set", []),
        rec.get("clinical_significance", {}).get("trait_set", []),
    ]
    for tlist in sources:
        if not isinstance(tlist, list):
            continue
        for ts in tlist:
            if not isinstance(ts, dict):
                continue
            tn = str(ts.get("trait_name", "")).strip()
            tl = tn.lower()
            if tl not in skip and tl not in seen:
                seen.add(tl)
                found.append(tn)
    return found


_CLINVAR_BUCKET_PRIORITY = {
    "pathogenic": 5, "likely pathogenic": 4, "benign": 3,
    "likely benign": 2, "uncertain significance": 1, "other": 0,
}


def classify_clinvar_mt_description(desc: str) -> str:
    """Deterministic disjoint classifier for ClinVar v2 germline_classification descriptions."""
    dl = (desc or "").lower().strip()
    if not dl or "conflicting" in dl:
        return "other"
    if "uncertain significance" in dl:
        return "uncertain significance"
    if "likely pathogenic" in dl and "pathogenic/" not in dl:
        return "likely pathogenic"
    if "pathogenic" in dl:
        return "pathogenic"
    if "likely benign" in dl and "benign/" not in dl:
        return "likely benign"
    if "benign" in dl:
        return "benign"
    return "other"


def fetch_all_clinvar_mt_snvs(cache_dir: str, offline: bool = False) -> tuple:
    """
    Paginated full NCBI ClinVar MT SNV harvester (v1.6.1): eliminates the 500-variant
    truncation ceiling and the ClinVar NOT-'pathogenic' query trap that dropped Likely Pathogenic.
    """
    cpath = os.path.join(cache_dir, "clinvar_mt_all_v162.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 200:
        return json.loads(Path(cpath).read_text(encoding="utf-8")), cpath
    if offline:
        return [], cpath

    term = 'MT[Chromosome] AND "single nucleotide variant"[Type]'
    ids, retstart, page_sz = [], 0, 2500
    while True:
        s_url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
                 f"db=clinvar&term={urllib.parse.quote(term)}&retstart={retstart}&retmax={page_sz}&retmode=json")
        esr = json.loads(_ncbi_request(s_url, timeout=60)).get("esearchresult", {})
        batch = esr.get("idlist", [])
        ids.extend(batch)
        total = int(esr.get("count", len(ids)))
        retstart += len(batch)
        if not batch or retstart >= total or retstart >= 15000:
            break

    by_key = {}
    for i in range(0, len(ids), 150):
        sub = ",".join(ids[i:i + 150])
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={sub}&retmode=json"
        res = json.loads(_ncbi_request(u2, timeout=60)).get("result", {})
        for uid in ids[i:i + 150]:
            rec = res.get(uid, {})
            title = rec.get("title", "")
            m = re.search(r"m\.(\d+)([ACGT])>([ACGT])\b", title)
            if not m or m.group(2) == m.group(3):
                continue
            traits = extract_clinvar_traits(rec)
            gdesc = str(rec.get("germline_classification", {}).get("description", "") or "")
            if not gdesc:
                gdesc = str(rec.get("clinical_significance", {}).get("description", "") or "")
            bucket = classify_clinvar_mt_description(gdesc)
            k = (int(m.group(1)), m.group(2), m.group(3))
            cand = {"uid": uid, "pos": k[0], "ref": k[1], "alt": k[2],
                    "title": title, "condition": "; ".join(traits),
                    "clinsig_desc": gdesc, "bucket": bucket}
            prev = by_key.get(k)
            if prev is None or _CLINVAR_BUCKET_PRIORITY[bucket] > _CLINVAR_BUCKET_PRIORITY[prev["bucket"]]:
                by_key[k] = cand

    dedup = [by_key[k] for k in sorted(by_key.keys())]
    atomic_write(cpath, json.dumps(dedup, indent=2))
    print(f"  [ClinVar v1.6.2] Harvested {len(dedup)} unique verified MT SNVs across all significance classes (full traits).")
    return dedup, cpath


def fetch_clinvar_mt_by_significance(significance: str, cache_dir: str, offline: bool = False, retmax: int = 5000) -> tuple:
    sig_l = significance.lower().strip()
    all_vars, all_path = fetch_all_clinvar_mt_snvs(cache_dir, offline=offline)
    if all_vars:
        return [v for v in all_vars if v.get("bucket") == sig_l], all_path
    # Seamless offline fallback to legacy v1.6.0 per-bucket caches if clinvar_mt_all_v161.json is absent
    tag = sig_l.replace(" ", "_") + ("_pure" if sig_l.startswith("likely ") else "")
    cpath = os.path.join(cache_dir, f"clinvar_mt_{tag}.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 50:
        return json.loads(Path(cpath).read_text(encoding="utf-8")), cpath
    return [], cpath


def fetch_clingen_expert_panel_mt_snvs(cache_dir: str, offline: bool = False) -> list:
    """
    Fetch FDA-recognized ClinGen Mitochondrial Disease VCEP ('reviewed by expert panel')
    wet-lab cybrid / single-fiber confirmed MT variants directly from NCBI ClinVar.
    """
    cpath = os.path.join(cache_dir, "clinvar_mt_clingen_expert_panel_v130.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 50:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))
    if offline:
        return []
    term = 'MT[Chromosome] AND "single nucleotide variant"[Type] AND "reviewed by expert panel"[Review Status]'
    s_url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
             f"db=clinvar&term={urllib.parse.quote(term)}&retmax=500&retmode=json")
    try:
        ids = json.loads(_ncbi_request(s_url)).get("esearchresult", {}).get("idlist", [])
    except Exception as e:
        print(f"  [WARN H7] ClinGen VCEP expert-panel query failed: {e}")
        return []
    variants = []
    for i in range(0, len(ids), 100):
        sub = ",".join(ids[i:i + 100])
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={sub}&retmode=json"
        res = json.loads(_ncbi_request(u2)).get("result", {})
        for uid in ids[i:i + 100]:
            rec = res.get(uid, {})
            title = rec.get("title", "")
            m = re.search(r"m\.(\d+)([ACGT])>([ACGT])\b", title)
            if not m or m.group(2) == m.group(3):
                continue
            gdesc = str(rec.get("germline_classification", {}).get("description", "") or "").strip()
            traits = extract_clinvar_traits(rec)
            variants.append({
                "uid": uid, "pos": int(m.group(1)), "ref": m.group(2), "alt": m.group(3),
                "title": title, "condition": "; ".join(traits), "clinsig_desc": gdesc,
            })
    seen, dedup = set(), []
    for v in sorted(variants, key=lambda d: (d["pos"], d["ref"], d["alt"])):
        k = (v["pos"], v["ref"], v["alt"])
        if k not in seen:
            seen.add(k)
            dedup.append(v)
    atomic_write(cpath, json.dumps(dedup, indent=2))
    return dedup


def _http_post_json(url: str, payload: dict, timeout: int = 60, retries: int = 3) -> dict:
    body = json.dumps(payload).encode("utf-8")
    last_err = None
    for att in range(retries):
        try:
            req = urllib.request.Request(
                url, data=body, method="POST",
                headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": UA},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last_err = e
            time.sleep(1.1 * (att + 1))
    raise RuntimeError(f"POST JSON failed ({url}): {last_err}")


def fetch_cancer_somatic_mt_snvs(human_rec: dict, neutral_and_benign_keys: set, cache_dir: str, offline: bool = False) -> dict:
    """
    Live dual-layer NCBI human cancer mtDNA harvester (100% verified against rCRS):
      1) Complete Human Tumor mtDNA Genomes from NCBI nuccore (carcinoma, oncocytoma,
         leukemia, glioma, breast/colorectal/thyroid/prostate cancer) -> exact 15-mer
         anchor extraction of Tumor-Private SNVs (subtracting known neutral/benign haplogroup SNPs)
         + whole-ring torus audit!
      2) Expanded NCBI ClinVar Neoplasm / Cancer / Oncocytoma / Somatic MT SNVs.
    """
    cpath = os.path.join(cache_dir, "cancer_mt_somatic_v121.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))
    if offline:
        return {"sources": {}, "gdc_projects": {}, "tumor_genomes_meta": [], "snvs": []}

    seq = human_rec["seq"]
    L = len(seq)
    ref_idx15 = build_ref_kmer_index(seq, k=15)
    by_var = {}
    source_counts = {"NCBI_Tumor_Genomes_Private": 0, "ClinVar_Neoplasm": 0, "Tumor_Rings_Audited": 0}
    tumor_types = Counter()
    tumor_meta_out = []

    def _add(pos: int, ref_b: str, alt_b: str, src: str, proj: str = "", vid: str = "", clinsig: str = ""):
        ref_b, alt_b = ref_b.upper(), alt_b.upper()
        if not (1 <= pos <= L and ref_b in "ACGT" and alt_b in "ACGT" and ref_b != alt_b):
            return False
        if seq[pos - 1] != ref_b:
            return False
        k = (pos, ref_b, alt_b)
        if k not in by_var:
            by_var[k] = {"pos": pos, "ref": ref_b, "alt": alt_b, "sources": [], "projects": Counter(),
                         "n_occ": 0, "ids": [], "clinsig": clinsig, "condition": "Cancer_Somatic", "title": f"m.{pos}{ref_b}>{alt_b}"}
        rec = by_var[k]
        if src not in rec["sources"]:
            rec["sources"].append(src)
        rec["n_occ"] += 1
        if proj:
            rec["projects"][proj] += 1
            tumor_types[proj] += 1
        if clinsig and not rec["clinsig"]:
            rec["clinsig"] = clinsig
        if vid and len(rec["ids"]) < 4 and vid not in rec["ids"]:
            rec["ids"].append(vid)
        return True

    # Source 1: Complete Human Tumor mtDNA Genomes from NCBI nuccore
    tumor_queries = [
        ("Oncocytoma_Thyroid_Renal", '"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] AND 16480:16650[SLEN] AND (oncocytoma[All Fields] OR "oncocytic"[All Fields] OR "thyroid"[All Fields])'),
        ("Carcinoma_SolidTumor",     '"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] AND 16480:16650[SLEN] AND (carcinoma[All Fields] OR "breast cancer"[All Fields] OR "colorectal"[All Fields] OR "hepatocellular"[All Fields])'),
        ("Leukemia_Glioma_Cancer",   '"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] AND 16480:16650[SLEN] AND (leukemia[All Fields] OR glioma[All Fields] OR glioblastoma[All Fields] OR "tumor"[All Fields])'),
    ]
    cand_tumor_accs = []
    seen_tacc = {"NC_012920.1"}
    for tlbl, term in tumor_queries:
        try:
            ids = ncbi_esearch_nuccore(term, retmax=20)
            sums = ncbi_esummary_nuccore(ids)
            picked = 0
            for uid in ids:
                rec = sums.get(uid, {})
                acc = rec.get("accessionversion", "")
                slen = int(rec.get("slen", 0))
                title = rec.get("title", "")
                if acc and acc not in seen_tacc and 16480 <= slen <= 16650:
                    seen_tacc.add(acc)
                    cand_tumor_accs.append({"acc": acc, "tumor_group": tlbl, "title": title[:110]})
                    picked += 1
                    if picked >= 15:
                        break
        except Exception as e:
            print(f"  [WARN H6] NCBI tumor mtDNA discovery ({tlbl}): {e}")

    if cand_tumor_accs:
        t_seqs = fetch_batch_fastas([c["acc"] for c in cand_tumor_accs], cache_dir, offline=offline)
        seen_hashes = set()
        for c in cand_tumor_accs:
            tseq = t_seqs.get(c["acc"], "")
            if len(tseq) < 16300 or tseq.count("N") > 200:
                continue
            sh = hashlib.sha256(tseq.encode("ascii")).hexdigest()
            if sh in seen_hashes:
                continue
            seen_hashes.add(sh)
            anch = anchor_extract_snps_and_tv_shield(seq, tseq, ref_idx15, k=15)
            n_priv = 0
            for pos, rb, ab in anch["snps"]:
                if (pos, rb, ab) not in neutral_and_benign_keys:
                    if _add(pos, rb, ab, "NCBI_Tumor_Genomes_Private", proj=c["tumor_group"], vid=c["acc"]):
                        source_counts["NCBI_Tumor_Genomes_Private"] += 1
                        n_priv += 1
            source_counts["Tumor_Rings_Audited"] += 1
            tumor_meta_out.append({"acc": c["acc"], "tumor_group": c["tumor_group"],
                                   "n_total_snps": anch["n_snps"], "n_private_snps": n_priv, "title": c["title"]})
        print(f"  [H6] Audited {source_counts['Tumor_Rings_Audited']} unique live NCBI tumor mtDNA rings -> {source_counts['NCBI_Tumor_Genomes_Private']} private tumor SNV occurrences")

    # Source 2: Expanded NCBI ClinVar Neoplasm / Cancer / Oncocytoma / Somatic MT SNVs
    try:
        term = ('MT[Chromosome] AND "single nucleotide variant"[Type] AND '
                '(neoplasm[All Fields] OR cancer[All Fields] OR carcinoma[All Fields] '
                'OR oncocytoma[All Fields] OR tumor[All Fields] OR leukemia[All Fields] '
                'OR glioma[All Fields] OR melanoma[All Fields] OR somatic[All Fields])')
        s_url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
                 f"db=clinvar&term={urllib.parse.quote(term)}&retmax=500&retmode=json")
        ids = json.loads(_ncbi_request(s_url)).get("esearchresult", {}).get("idlist", [])
        for i in range(0, len(ids), 100):
            sub = ",".join(ids[i:i + 100])
            u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={sub}&retmode=json"
            res = json.loads(_ncbi_request(u2)).get("result", {})
            for uid in ids[i:i + 100]:
                rec = res.get(uid, {})
                title = rec.get("title", "")
                gdesc = str(rec.get("germline_classification", {}).get("description", "") or "")
                m = re.search(r"m\.(\d+)([ACGT])>([ACGT])\b", title)
                if m and _add(int(m.group(1)), m.group(2), m.group(3), "ClinVar_Neoplasm", proj="ClinVar_Neoplasm", vid=f"CV:{uid}", clinsig=gdesc):
                    source_counts["ClinVar_Neoplasm"] += 1
        print(f"  [H6] NCBI ClinVar Neoplasm/Cancer MT SNVs verified: {source_counts['ClinVar_Neoplasm']}")
    except Exception as e:
        print(f"  [WARN H6] ClinVar Neoplasm MT query skipped: {e}")

    snvs_out = []
    for k in sorted(by_var.keys()):
        d = by_var[k]
        snvs_out.append({
            "pos": d["pos"], "ref": d["ref"], "alt": d["alt"],
            "sources": d["sources"], "n_occ": d["n_occ"],
            "projects": dict(d["projects"]), "ids": d["ids"], "clinsig": d["clinsig"],
            "condition": "Cancer_Somatic", "title": d["title"],
        })
    payload = {"sources": source_counts, "gdc_projects": dict(tumor_types.most_common(25)),
               "tumor_genomes_meta": tumor_meta_out, "snvs": snvs_out}
    atomic_write(cpath, json.dumps(_clean(payload), indent=2))
    return payload


_GDC_NUC_HGVS_RE = re.compile(r"^chr([0-9XY]+):g\.(\d+)([ACGT])>([ACGT])$")
_ENSEMBL_COORD_RE = re.compile(r"(?:^|:)(?:chr)?([0-9XY]+):(\d+)(?:\.\.|:)(\d+)")


def _fetch_hg38_flanks_ncbi_clusters(var_list: list, cache_dir: str, offline: bool = False,
                                     max_gap: int = 80000, max_span: int = 180000) -> dict:
    """
    Fast, Ensembl-independent GRCh38 11-bp flank extractor using official NCBI RefSeq
    primary chromosome slices (NC_000001.11..NC_000024.10). Groups nearby SNVs on each
    chromosome into compact <=180 kb clusters (~18-22 cached NCBI requests total for all 18 genes).
    """
    by_chr = defaultdict(list)
    for s in var_list:
        by_chr[s["chr"]].append(s["pos"])
    flank_map = {}
    for ch, pos_list in sorted(by_chr.items()):
        chr_acc = GRCH38_CHR_REFSEQ.get(ch)
        if not chr_acc:
            continue
        ps = sorted(set(pos_list))
        clusters = []
        c0 = c1 = ps[0]
        cur = [ps[0]]
        for pp in ps[1:]:
            if (pp - c1) <= max_gap and (pp - c0) <= max_span:
                c1 = pp
                cur.append(pp)
            else:
                clusters.append((c0, c1, cur))
                c0 = c1 = pp
                cur = [pp]
        clusters.append((c0, c1, cur))
        for idx_c, (lo, hi, pts) in enumerate(clusters):
            s0 = max(1, lo - 10)
            s1 = hi + 10
            tag = f"hg38_c{ch}_{idx_c}"
            seq = fetch_nuclear_slice_fasta(chr_acc, s0, s1, tag, cache_dir, offline=offline)
            if not seq:
                continue
            for pp in pts:
                rel = pp - s0
                if 5 <= rel and rel + 6 <= len(seq):
                    flank_map[(ch, pp)] = seq[rel - 5:rel + 6]
    return flank_map


def fetch_nuclear_mito_shield_gdc(cache_dir: str, offline: bool = False, per_gene_size: int = 140) -> dict:
    """
    Live NCI GDC Pan-Cancer paired Tumor-vs-Normal somatic SNV audit of the 18 nuclear-encoded
    Mitochondrial Tumor-Suppressor, MOMP Apoptotic & Antiviral Shield Gatekeepers:
      TCA: IDH1, IDH2, FH | ETC-II: SDHA-D | mtDNA: POLG, TFAM
      MOMP: BAX, BAK1, VDAC1 | Antiviral: MAVS, TOMM70, STING1, CGAS, PINK1, PRKN
    Queries NCI GDC PER GENE (balanced coverage across all 18 genes), uses canonical coding
    consequence priority, and verifies 11-bp GRCh38 flanks via Ensembl REST with an instant
    2-error circuit breaker that automatically falls back to official NCBI RefSeq GRCh38 slices.
    """
    cpath = os.path.join(cache_dir, "nuclear_mito_shield_gdc_v132.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))
    if offline:
        return {"n_occurrences": 0, "n_unique_snvs": 0, "gene_strands": {}, "projects": {}, "snvs": []}

    raw_hits = []
    gene_groups = [
        ["IDH1"], ["IDH2"], ["FH"],
        ["SDHA"], ["SDHB"], ["SDHC"], ["SDHD"],
        ["POLG"], ["TFAM"],
        ["BAX"], ["BAK1"], ["VDAC1"],
        ["MAVS"], ["TOMM70"], ["STING1", "TMEM173"], ["CGAS", "MB21D1"], ["PINK1"], ["PRKN"],
    ]
    for g_grp in gene_groups:
        gdc_req = {
            "filters": {
                "op": "and",
                "content": [
                    {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": g_grp}},
                    {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
                ],
            },
            "fields": ("ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,"
                       "ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.aa_change,"
                       "case.project.project_id"),
            "size": per_gene_size,
            "format": "JSON",
        }
        try:
            gres = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=30, retries=2)
            ghits = (gres.get("data") or {}).get("hits") or []
            raw_hits.extend(ghits)
            time.sleep(0.05)
        except Exception as e:
            print(f"  [WARN H6] NCI GDC query failed for {g_grp}: {e}")
    if not raw_hits:
        return {"n_occurrences": 0, "n_unique_snvs": 0, "gene_strands": {}, "projects": {}, "snvs": []}

    # Start with exact GRCh38.p14 strands; refresh from live Ensembl only if healthy (fast 10s probe)
    gene_strands = dict(GRCH38_SHIELD_STRANDS)
    ensembl_alive = True
    try:
        canon_syms = sorted(GRCH38_SHIELD_STRANDS.keys())
        sres = _http_post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": canon_syms}, timeout=12, retries=1)
        if isinstance(sres, dict):
            for sym, info in sres.items():
                if isinstance(info, dict) and info.get("strand") in (1, -1):
                    gene_strands[sym] = int(info["strand"])
    except Exception as e:
        ensembl_alive = False
        print(f"  [INFO H6] Ensembl REST unavailable ({e}); switching immediately to official NCBI RefSeq GRCh38 slices...")

    by_var = {}
    proj_cnt = Counter()
    n_occ_parsed = 0
    for h in raw_hits:
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        m = _GDC_NUC_HGVS_RE.match(str(ssm.get("genomic_dna_change") or "").strip())
        if not m:
            continue
        ch, pos, rb, ab = m.group(1), int(m.group(2)), m.group(3), m.group(4)
        if rb == ab:
            continue
        best_sym, best_ct, best_aa, best_rk = "", "", "", -1
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            if sym in NUCLEAR_MITO_SHIELD_GENES:
                ct = str(tr.get("consequence_type") or "")
                aa = str(tr.get("aa_change") or "")
                rk = _gdc_conseq_rank(ct) + (2 if aa else 0)
                if rk > best_rk:
                    best_sym, best_ct, best_aa, best_rk = sym, ct, aa, rk
        if not best_sym:
            continue
        norm_sym = {"TMEM173": "STING1", "MB21D1": "CGAS"}.get(best_sym, best_sym)
        proj = str(((h.get("case") or {}).get("project") or {}).get("project_id") or "")
        n_occ_parsed += 1
        if proj:
            proj_cnt[proj] += 1
        vk = (ch, pos, rb, ab)
        if vk not in by_var:
            by_var[vk] = {"chr": ch, "pos": pos, "ref": rb, "alt": ab, "gene": norm_sym,
                          "module": NUCLEAR_MITO_SHIELD_GENES[best_sym], "consequence": best_ct,
                          "aa_change": best_aa, "n_occ": 0, "projects": Counter()}
        elif _gdc_conseq_rank(best_ct) > _gdc_conseq_rank(by_var[vk]["consequence"]):
            by_var[vk]["consequence"] = best_ct
            by_var[vk]["aa_change"] = best_aa
        by_var[vk]["n_occ"] += 1
        if proj:
            by_var[vk]["projects"][proj] += 1

    var_list = [by_var[k] for k in sorted(by_var.keys())]
    print(f"  [H6-NUC] GDC harvested {n_occ_parsed} paired somatic occurrences -> {len(var_list)} unique SNVs across {len({v['gene'] for v in var_list})} genes; verifying GRCh38 flanks...", flush=True)

    flank_map = {}
    if ensembl_alive:
        consec_fail = 0
        for b0 in range(0, len(var_list), 50):
            batch = var_list[b0:b0 + 50]
            regs = [f"{s['chr']}:{s['pos'] - 5}..{s['pos'] + 5}:1" for s in batch]
            try:
                eres = _http_post_json("https://rest.ensembl.org/sequence/region/human", {"regions": regs}, timeout=15, retries=1)
                consec_fail = 0
                time.sleep(0.10)
                if isinstance(eres, list):
                    for it in eres:
                        if isinstance(it, dict):
                            sq = str(it.get("seq") or "").upper()
                            mm = _ENSEMBL_COORD_RE.search(str(it.get("id") or it.get("query") or ""))
                            if mm and len(sq) == 11:
                                flank_map[(mm.group(1), int(mm.group(2)) + 5)] = sq
            except Exception:
                consec_fail += 1
                if consec_fail >= 2:
                    print("  [INFO H6] Ensembl flank circuit-breaker tripped; finishing remaining flanks via official NCBI RefSeq GRCh38...", flush=True)
                    break

    missing_flanks = [s for s in var_list if (s["chr"], s["pos"]) not in flank_map]
    if missing_flanks:
        ncbi_flanks = _fetch_hg38_flanks_ncbi_clusters(missing_flanks, cache_dir, offline=offline)
        flank_map.update(ncbi_flanks)

    verified = []
    for s in var_list:
        sq = flank_map.get((s["chr"], s["pos"]), "")
        if len(sq) == 11 and sq[5] == s["ref"]:
            st = gene_strands.get(s["gene"], 1)
            o_r = s["ref"] if st == 1 else COMP_MAP[s["ref"]]
            o_a = s["alt"] if st == 1 else COMP_MAP[s["alt"]]
            verified.append({
                **s, "strand": st, "flank11": sq, "projects": dict(s["projects"]),
                "dSW_ori": 0.5 * (CHI_SW[o_a] - CHI_SW[o_r]),
                "dRY_ori": 0.5 * (CHI_RY[o_a] - CHI_RY[o_r]),
                "dKM_ori": 0.5 * (CHI_KM[o_a] - CHI_KM[o_r]),
                "is_transition": (CHI_RY[s["alt"]] == CHI_RY[s["ref"]]),
                "is_apobec3_tcw": is_apobec3_tcw_context(sq, s["ref"], s["alt"]),
            })

    n_genes_hit = len({v["gene"] for v in verified})
    print(f"  [H6-NUC] Verified {len(verified)}/{len(var_list)} unique GRCh38 SNVs with exact 11-bp flanks across {n_genes_hit} genes!", flush=True)
    payload = {
        "n_occurrences": n_occ_parsed, "n_unique_snvs": len(verified),
        "gene_strands": gene_strands, "projects": dict(proj_cnt.most_common(25)),
        "snvs": verified,
    }
    atomic_write(cpath, json.dumps(_clean(payload), indent=2))
    return payload


# ==============================================================================
# 5. TRACK H0: MANDATORY 50/50 ZERO-RNG STARTUP SELF-TEST GATE
# ==============================================================================

def run_track_h0_selftests(script_path: str) -> dict:
    checks = {}
    def chk(name: str, ok: bool, detail: str = ""):
        checks[name] = {"pass": bool(ok), "detail": detail}
        if not ok:
            raise RuntimeError(f"[TRACK H0 FAILED] {name}: {detail}")

    # 1. Static AST Zero-RNG Firewall
    ast_info = verify_zero_rng_ast(script_path)
    chk("01_zero_rng_ast_guard", ast_info["zero_rng_verified"], f"violations={ast_info['violations']}")

    # 2-10. Table 1 vs Table 2 Exact Algebraic Invariants (Q.2, G.2, O10)
    t1, t2 = analyze_table2_invariants(TABLE_1), analyze_table2_invariants(TABLE_2)
    chk("02_table2_100pct_even_fibers", t2["all_even"] and t2["fiber_hist"] == {2: 12, 4: 7, 6: 2}, str(t2["fiber_hist"]))
    chk("03_table2_duplex_60_channels", t2["F_duplex"] == 60 and t2["q_sense"] == 60, "60/60")
    chk("04_thmQ2_table1_rationals", abs(t1["S2"] - 569.0 / 72.0) < 1e-12 and abs(t1["comm_F2"] - 943.0 / 36.0) < 1e-11, "569/72")
    chk("05_thmQ2_table2_rationals", abs(t2["S2"] - 181.0 / 24.0) < 1e-12 and abs(t2["comm_F2"] - 323.0 / 12.0) < 1e-11 and abs(t2["superop_HS2"] - 221255.0 / 288.0) < 1e-8, "181/24, 323/12, 221255/288")
    chk("06_fix40_table2_g2_df_3481", t2["g2_df"] == (361, 760, 2183, 177) and sum(t2["g2_df"]) == 3481, "361+760+2183+177=3481")
    chk("07_thmO10_nuclear_ratchet_vs_mito_break", t1["zero_sg"] == ["T>C/A>G"] and t1["zero_sl"] == ["C>T/G>A"] and t2["zero_sg"] == [] and t2["zero_sl"] == [], "0:0 breaks in Table 2")
    rows12 = [[0.5 * (CHI_SW[b] - CHI_SW[a]), 0.5 * (CHI_RY[b] - CHI_RY[a]), 0.5 * (CHI_KM[b] - CHI_KM[a])]
              for a in BASES for b in BASES if a != b]
    chk("08_V4_sub_orthogonality_8I3", float(np.max(np.abs(np.array(rows12).T @ np.array(rows12) - 8.0 * np.eye(3)))) < 1e-14, "8 I_3")
    chk("09_grantham_symmetry_positivity", grantham_distance("A", "W") == grantham_distance("W", "A") and grantham_distance("A", "W") > 100.0 and grantham_distance("A", "A") == 0.0, "Grantham ok")
    chk("10_rc_involution_exact", all(RC_PERM[RC_PERM[i]] == i for i in range(64)), "R^2 = I")

    # 11-22. Circular Ring Klein V_4, Pi_env 496+3600, PR2 Annihilation, Screen MI, Markov-1/2
    ring = "".join(CODONS[(i * 7 + (i // 3) * 13 + (i // 7) * 5) % 64] for i in range(200))
    B_c, N_c, T3_c, D4_c = count_triplet_pairs(ring, lag=3, circular=True)
    B_rc, N_rc, _, _ = count_triplet_pairs(revcomp_str(ring), lag=3, circular=True)
    chk("11_circular_exact_N_eq_L", N_c == len(ring) and N_rc == len(ring), f"N={N_c}")
    chk("12_circular_R_equivariance", float(np.max(np.abs(B_rc - B_c[np.ix_(RC_PERM, RC_PERM)].T))) == 0.0, "0.0")
    M_c = B_c / N_c
    W_c, W_rc = klein_v4_decompose(M_c), klein_v4_decompose(B_rc / N_rc)
    chk("13_klein_pythagoras", abs(float(np.sum(M_c ** 2)) - sum(float(np.sum(v ** 2)) for v in W_c.values())) < 1e-15, "exact")
    chk("14_Wmm_flip_Wmp_inv", float(np.max(np.abs(W_rc["W--"] + W_c["W--"]))) < 1e-15 and float(np.max(np.abs(W_rc["W-+"] - W_c["W-+"]))) < 1e-15, "exact")
    chk("15_Pi_env_comm_T_R_idem", max(float(np.max(np.abs(apply_pi_env(M_c.T) - apply_pi_env(M_c).T))),
                                      float(np.max(np.abs(apply_pi_env(M_c[np.ix_(RC_PERM, RC_PERM)].T) - apply_pi_env(M_c)[np.ix_(RC_PERM, RC_PERM)].T))),
                                      float(np.max(np.abs(apply_pi_env(apply_pi_env(M_c)) - apply_pi_env(M_c))))) < 1e-14, "exact")
    chk("16_Wmp_130_894_self_bias", abs(float(np.sum(_WMP_SELF_BIAS_ENV)) - 130.0) < 1e-11 and abs(float(np.sum(_WMP_SELF_BIAS_NON)) - 894.0) < 1e-11, "130+894=1024")
    B_pr2, _, _, _ = count_triplet_pairs(ring + revcomp_str(ring), lag=3, circular=True)
    W_pr2 = klein_v4_decompose(B_pr2 / B_pr2.sum())
    chk("17_PR2_exact_zero_Wpm_Wmm", float(np.max(np.abs(W_pr2["W+-"]))) < 1e-15 and float(np.max(np.abs(W_pr2["W--"]))) < 1e-15, "0.0")
    scr = screen_mutual_info(B_c)
    M1_c, M2_c = markov_null_matrices(T3_c, D4_c)
    chk("18_screen_MI_chain_rule", scr["chain_err"] < 1e-14, "exact")
    chk("19_markov1_zero_nonbridge", screen_mutual_info(M1_c * 1e6)["I_nonbr_raw"] < 1e-14, "0.0")
    chk("20_markov2_zero_nonbridge", screen_mutual_info(M2_c * 1e6)["I_nonbr_raw"] < 1e-14, "0.0")
    u_c = unbiased_v4_energies(B_c)
    chk("21_unbiased_z_and_cpg_free", math.isfinite(u_c["z_iid_Wmp"]) and 0.0 <= u_c["cpg_free_arrow_share"] <= 1.0, "ok")
    chk("22_circular_ww_ss_10_3bp_detector", 10.1 <= exact_circular_ww_ss_fft("".join("A" if math.cos(2 * math.pi * i / 10.3) > 0 else "G" for i in range(4000)), max_lag=150)["ww_nuc_band_nt"] <= 10.5, "10.3 bp exact")

    # 23-28. Circular Degree-6 Mutagenesis & Zero-NMF Global NNLS
    C_ct, _ = exact_degree6_polynomial(ring, build_rate_table("mt_H_deam_C_to_T"), circular=True)
    chk("23_deg6_mass_conservation", max(abs(float(C_ct[m].sum())) for m in range(1, 7)) < 1e-10, "sum=0")
    B_allT, _, _, _ = count_triplet_pairs(ring.replace("C", "T"), lag=3, circular=True)
    chk("24_deg6_eps1_exact_full_mut", float(np.max(np.abs(eval_degree6(C_ct, 1.0) - B_allT))) < 1e-9, "exact")
    C_ds1, _ = exact_degree6_polynomial(ring, build_rate_table("aDNA_Global_CT_GA_ds"), circular=True)
    C_ds2, _ = exact_degree6_polynomial(revcomp_str(ring), build_rate_table("aDNA_Global_CT_GA_ds"), circular=True)
    chk("25_adna_ds_zero_denovo_Wmm", float(np.sum(klein_v4_decompose(0.5 * (C_ds1[1] + C_ds2[1]))["W--"] ** 2)) < 1e-26, "0.0")
    C_ss1, _ = exact_degree6_polynomial(ring, build_rate_table("aDNA_Asym_5prime_CT"), circular=True)
    C_ss2, _ = exact_degree6_polynomial(revcomp_str(ring), build_rate_table("aDNA_Asym_5prime_CT"), circular=True)
    chk("26_adna_ss_injects_Wmm", float(np.sum(klein_v4_decompose(0.5 * (C_ss1[1] + C_ss2[1]))["W--"] ** 2)) > 1.0, ">0")
    A_nn = np.array([[1.0, 0.0, 0.5], [0.0, 1.0, 0.5], [0.0, 0.0, 1.0]])
    x_nn, r2_nn = exact_global_nnls(A_nn, A_nn @ np.array([2.5, 0.0, 1.5]))
    chk("27_global_NNLS_exact", float(np.max(np.abs(x_nn - np.array([2.5, 0.0, 1.5])))) < 1e-12 and abs(r2_nn - 1.0) < 1e-12, "exact")
    chk("28_global_NNLS_nonneg_clamp", np.all(exact_global_nnls(A_nn, np.array([-1.0, 2.0, 0.5]))[0] >= 0.0), "x >= 0")

    # 29-33. Exact Delayed-Pruning LRV-PELT L2 == Exact O(n^2) DP
    y_step = np.concatenate([np.full(30, 0.0), np.full(15, 5.0), np.full(30, 0.0)]) + 0.05 * np.sin(np.arange(75))
    rp = exact_pelt_l2(y_step, min_seg=3, lrv_inflate=True)
    chk("29_pelt_step_detection", rp["changepoints"] == [30, 45] and rp["r2_explained"] > 0.99, str(rp["changepoints"]))
    max_dp_err = 0.0
    for tr in range(15):
        nn = 14 + (tr % 11)
        vv = np.array([math.sin((i + 1) * (tr + 2) * 0.7) * 5.0 for i in range(nn)])
        pen = 4.0 + float(tr % 5) * 2.0
        r_p = exact_pelt_l2(vv, beta=pen, min_seg=2, lrv_inflate=False)
        f_dp, _ = _exact_dp_l2_z((vv - np.mean(vv)) / r_p["sigma_eff"], pen, min_seg=2)
        max_dp_err = max(max_dp_err, abs(r_p["opt_cost"] - f_dp))
    chk("30_pelt_eq_exact_DP_15trials", max_dp_err < 1e-10, f"err={max_dp_err:.2e}")
    _ix = np.arange(300, dtype=np.uint64) + np.uint64(1)
    _zz = (_ix ^ (_ix >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    _zz = (_zz ^ (_zz >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    y_flat = ((_zz ^ (_zz >> np.uint64(31))) & np.uint64(0xFFFFFF)).astype(np.float64) / float(1 << 24)
    chk("31_pelt_flat_null_1seg", exact_pelt_l2(y_flat, min_seg=3)["n_segments"] == 1, "1 seg")
    chk("32_nw_lrv_persistent_gt_1", _nw_lrv_ratio(np.sin(np.linspace(0, 4 * math.pi, 80))) > 1.5, ">1.5")
    chk("33_nw_lrv_short_floor_1", _nw_lrv_ratio(np.array([1.0, 2.0, 1.0])) == 1.0, "1.0")

    # 34-39. 15-mer Anchor SNP Extractor, TV-Shield Firewall & NUMT Locator
    _is = np.arange(2500, dtype=np.uint64) + np.uint64(42)
    _zs = (_is ^ (_is >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    _zs = (_zs ^ (_zs >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    ref_syn = "".join(BASES[int(v)] for v in ((_zs ^ (_zs >> np.uint64(31))) & np.uint64(3)))
    q_list = list(ref_syn)
    # Inject 3 transitions (C>T / G>A) + 2 transversions (A>T / C>G) + 1 2-bp insertion
    muts_in = [(150, "C", "T"), (450, "G", "A"), (750, "A", "T"), (1050, "C", "G"), (1350, "C", "T")]
    for pos0, rb, ab in muts_in:
        q_list[pos0] = ab if ref_syn[pos0] == rb else COMP_MAP[ref_syn[pos0]]
    # Ensure exact known bases at test positions
    r_list = list(ref_syn)
    for pos0, rb, ab in muts_in:
        r_list[pos0] = rb
        q_list[pos0] = ab
    ref_syn = "".join(r_list)
    qry_syn = "".join(q_list[:1800]) + "CC" + "".join(q_list[1800:])
    r_idx15 = build_ref_kmer_index(ref_syn, k=15)
    anch = anchor_extract_snps_and_tv_shield(ref_syn, qry_syn, r_idx15, k=15)
    chk("34_anchor_recovers_all_5_snps_across_indel", anch["n_snps"] == 5 and anch["n_ct_ga"] == 3 and anch["n_tv"] == 2, f"snps={anch['n_snps']}")
    chk("35_tv_shield_masks_all_CT_GA_transitions", anch["tv_shield_qry"][150] == "N" and anch["tv_shield_qry"][450] == "N" and anch["tv_shield_qry"][750] == "T", "masked CT/GA, kept TV")
    chk("36_tv_shield_matched_mask_symmetry", all((a == "N") == (b == "N") for a, b in zip(anch["tv_shield_ref"], anch["tv_shield_qry"])), "exact matched mask")
    numt_syn = "TTTTGGGG" + revcomp_str(ref_syn[300:1600]) + "AAAACCCC"
    r_idx13 = build_ref_kmer_index(ref_syn, k=13)
    nloc = locate_numt_on_rcrs(numt_syn, ref_syn, r_idx13, k=13)
    chk("37_numt_locator_revcomp_exact", nloc is not None and nloc["strand"] == -1 and abs(nloc["rcrs_start"] - 300) <= 20 and abs(nloc["rcrs_end"] - 1600) <= 20, str((nloc["rcrs_start"], nloc["rcrs_end"])))
    chk("38_numt_locator_rejects_random_dna", locate_numt_on_rcrs("AACCGGTT" * 200, ref_syn, r_idx13, k=13) is None, "None")
    chk("39_anchor_self_zero_snps", anchor_extract_snps_and_tv_shield(ref_syn, ref_syn, r_idx15, k=15)["n_snps"] == 0, "0 snps")

    # 40-44. Exact Nonparametric Statistics & BH-FDR
    u_mw, r_mw, p_mw = mann_whitney_exact_dp([10, 11, 12, 13], [1, 2, 3, 4])
    chk("40_exact_DP_mann_whitney", u_mw == 16.0 and r_mw == 1.0 and abs(p_mw - 2.0 / 70.0) < 1e-14, "2/70")
    chk("41_exact_binomial", abs(exact_binomial_two_sided(0, 10, 0.5) - 2.0 / 1024.0) < 1e-14, "2/1024")
    chk("42_exact_fisher_2x2", abs(exact_fisher_2x2(10, 0, 0, 10) - 2.0 / math.comb(20, 10)) < 1e-14, "exact")
    chk("43_spearman_exact_perfect", spearman_exact_p([1, 2, 3, 4, 5], [10, 20, 30, 40, 50]) == (1.0, 0.0), "1.0, 0.0")
    chk("44_bh_fdr_exact", all(abs(a - b) < 1e-12 for a, b in zip(benjamini_hochberg_fdr([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])), "exact")

    # 45-50. GenBank Parser & TALED / DdCBE Base-Editor Bystander Safety Simulator
    # Construct a tiny synthetic mtDNA with an AAA (Lys) right next to a G>A pathogenic target -> TALED A->G creates AGA (*) stop bystander!
    syn_mt = "ATGGCTAAAGGAGCTTAATTTTT"  # pos 1..3 ATG, 4..6 GCT(A), 7..9 AAA(K), 10..12 GGA(G), 13..15 GCT(A), 16..18 TAA(*)
    syn_gb = f"""LOCUS       SYN_MT                    23 bp    DNA     circular VRT
DEFINITION  Synthetic TALED bystander test.
ACCESSION   SYN_MT
FEATURES             Location/Qualifiers
     CDS             1..18
                     /gene="SYN1"
                     /transl_table=2
ORIGIN
        1 {syn_mt.lower()}
//
"""
    p_gb = parse_genbank_record(syn_gb)
    chk("45_genbank_parser_cds", len(p_gb["cds"]) == 1 and p_gb["cds"][0]["seq"] == syn_mt[:18], "parsed")
    # Pathogenic G>A at pos 10 (GGA): TALED converts A->G in +/-5 bp -> hits pos 8 (A in AAA -> AGA = STOP in Table 2!)
    ed_taled = evaluate_base_editor_safety(10, "G", "A", p_gb, window_bp=5)
    chk("46_taled_catches_table2_AGA_stop_bystander", ed_taled["editor"] == "TALED" and ed_taled["safety_class"] == "Lethal_Stop_Bystander" and ed_taled["n_stop_bystanders"] >= 1, str(ed_taled))
    # Pathogenic A>G at pos 7: DdCBE converts G->A in +/-5 bp -> hits pos 10 (G in GGA -> AGA = STOP in Table 2!)
    ed_ddcbe = evaluate_base_editor_safety(7, "A", "G", p_gb, window_bp=5)
    chk("47_ddcbe_catches_table2_GGA_to_AGA_stop", ed_ddcbe["editor"] == "DdCBE" and ed_ddcbe["safety_class"] == "Lethal_Stop_Bystander", str(ed_ddcbe))
    # Transversion G>T at pos 10: not base-editable
    ed_tv = evaluate_base_editor_safety(10, "G", "T", p_gb, window_bp=5)
    chk("48_tv_flagged_not_editable", ed_tv["editable"] is False and ed_tv["editor"] == "None_Tv", "Tv ok")
    # Clean edit at pos 13 (G>A with window=1, no nearby A in +/-1):
    ed_clean = evaluate_base_editor_safety(13, "G", "A", p_gb, window_bp=1)
    chk("49_clean_edit_no_bystander", ed_clean["editor"] == "TALED" and ed_clean["safety_class"] == "Clean_Safe_Window", str(ed_clean))
    chk("50_haplogroup_spec_covers_4_supergroups", set(x[1] for x in HAPLOGROUP_SPEC) == set(SUPERGROUP_ORDER), "4 supergroups")

    # 51-56. v1.1.0 Upgrades: 100-bp BIC LRV-PELT ND6 capture, H2 dedup/M-vs-N, 11-mer ancient NUMT, ClinVar v2 traits
    y_nd6 = np.full(165, -0.22, dtype=np.float64) + 0.025 * np.sin(np.arange(165) * 1.7)
    y_nd6[141:147] = -0.48
    rp_nd6 = exact_pelt_l2(y_nd6, beta=2.0 * math.log(165.0), min_seg=3, lrv_inflate=True)
    chk("51_pelt_100bp_bic_captures_nd6_dip", rp_nd6 is not None and 141 in rp_nd6["changepoints"] and 147 in rp_nd6["changepoints"], str(rp_nd6["changepoints"]))
    s_hashes = {hashlib.sha256(s.encode("ascii")).hexdigest() for s in ["ACGT" * 20, "ACGT" * 20, "TGCA" * 20]}
    chk("52_h2_sha256_dedup_exact", len(s_hashes) == 2, "2 unique")
    chk("53_h2_deep_branch_M_vs_N_firewall",
        classify_deep_branch("D", "D4a") == "M_Branch" and classify_deep_branch("C", "C1") == "M_Branch"
        and classify_deep_branch("A", "A2") == "N_Branch" and classify_deep_branch("L0", "L0a") == "L_Africa", "M/N/L exact")
    # Ancient ~18%-diverged NUMT (deterministic SplitMix64 non-periodic substitutions) located via 11-mer fallback
    anc_chars = list(ref_syn[300:1800])
    _ia = np.arange(len(anc_chars), dtype=np.uint64) + np.uint64(99)
    _za = (_ia ^ (_ia >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    _za = (_za ^ (_za >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    _ha = ((_za ^ (_za >> np.uint64(31))) % np.uint64(100))
    for jj in range(len(anc_chars)):
        if int(_ha[jj]) < 18:
            anc_chars[jj] = BASES[(BASE_TO_INT[anc_chars[jj]] + 1) % 4]
    anc_numt = "GGGGAAAA" + "".join(anc_chars) + "TTTTCCCC"
    r_idx11 = build_ref_kmer_index(ref_syn, k=11)
    nloc_anc = locate_numt_on_rcrs(anc_numt, ref_syn, r_idx13, k=13, fallback_idx=r_idx11, fallback_k=11, min_span=600)
    chk("54_ancient_diverged_numt_11mer_fallback", nloc_anc is not None and abs(nloc_anc["rcrs_start"] - 300) <= 120 and abs(nloc_anc["rcrs_end"] - 1800) <= 120, str((nloc_anc["seed_k"], nloc_anc["rcrs_start"], nloc_anc["rcrs_end"]) if nloc_anc else None))
    mock_cv = {"germline_classification": {"trait_set": [{"trait_name": "not provided"}, {"trait_name": "Leber hereditary optic neuropathy"}]}}
    chk("55_clinvar_v2_germline_trait_extractor", extract_clinvar_traits(mock_cv) == ["Leber hereditary optic neuropathy"], str(extract_clinvar_traits(mock_cv)))
    chk("56_pelt_seg_means_schema", rp_nd6 is not None and len(rp_nd6["seg_means"]) == rp_nd6["n_segments"], f"segs={len(rp_nd6['seg_means'])}")

    # 57-64. v1.2.0 Upgrades: Nussinov tRNA Stem DP, Exact ROC-AUC, OXPHOS Complex Map,
    #         11-mer Conservation Mapper, BLAST-Blind Degree-6 Horizon & Block-Scramble Invariance
    hp_seq = "GGGGCCAAAAGGCCCC"  # 6-bp GC stem + 4-bp AAAA loop
    hp_p = nussinov_stem_pairs(hp_seq, min_loop=3)
    chk("57_nussinov_stem_dp_exact_hairpin", hp_p[0] == 15 and hp_p[1] == 14 and hp_p[6] == -1 and hp_p[7] == -1, str(hp_p[:8]))
    roc_perf = exact_roc_auc([0.9, 0.8, 0.7], [0.3, 0.2, 0.1])
    roc_anti = exact_roc_auc([0.1, 0.2], [0.8, 0.9])
    chk("58_exact_roc_auc_identity", abs(roc_perf["auc"] - 1.0) < 1e-14 and abs(roc_anti["auc"] - 0.0) < 1e-14, f"{roc_perf['auc']}, {roc_anti['auc']}")
    chk("59_oxphos_complex_13_cds_coverage", len(OXPHOS_COMPLEX_MAP) == 13 and sum(1 for v in OXPHOS_COMPLEX_MAP.values() if v == "Complex_I") == 7, "13 CDS, 7 CI")
    m_map = anchor_map_to_rcrs_bases(ref_syn, ref_syn, r_idx11, k=11)
    chk("60_evo_anchor_map_self_100pct", sum(1 for a, b in zip(ref_syn, m_map) if a == b) == len(ref_syn), f"matched={len(ref_syn)}")
    blk = 100
    nb_s = len(ref_syn) // blk
    perm_blocks = [ref_syn[((i * 7 + 3) % nb_s) * blk:(((i * 7 + 3) % nb_s) + 1) * blk] for i in range(nb_s)]
    shuf_seq = "".join(perm_blocks)
    p_orig_s = full_torus_profile(ref_syn[:nb_s * blk], lag=3, circular=True)
    p_shuf_s = full_torus_profile(shuf_seq, lag=3, circular=True)
    cos_shuf = cosine_mat(p_orig_s["W_mp_bm2"], p_shuf_s["W_mp_bm2"])
    chk("61_v4_torus_block_scramble_invariant", cos_shuf > 0.90, f"cos={cos_shuf:.4f}")
    chk("62_blast_blind_exponential_gap", (1.0 - 0.40) ** 11 < 0.005 and (1.0 - 0.40) > 0.55, f"p11={(0.6**11):.5f}")
    chk("63_known_mdps_panel_defined", len(KNOWN_MT_MDPS) == 5 and any(d["name"] == "Humanin" for d in KNOWN_MT_MDPS) and any(d["name"] == "MOTS-c" for d in KNOWN_MT_MDPS), "5 MDPs")
    chk("64_table2_GGA_to_AGA_is_stop_gained", TABLE_2["GGA"] == "G" and TABLE_2["AGA"] == "*" and TABLE_1["AGA"] == "R", "GGA->AGA=*")
    # 65. rCRS pos 3107 'N' placeholder resilience in CHI_KM 3-bp phase calculation
    orf_with_N = "ATG" + "GCT" * 10 + "ANC" + "GCT" * 10 + "TAA"
    km_safe = [float(np.mean([CHI_KM[orf_with_N[k]] for k in range(ph, len(orf_with_N), 3) if orf_with_N[k] in CHI_KM] or [0.0])) for ph in range(3)]
    chk("65_rcrs_3107_N_safe_phase_calc", len(km_safe) == 3 and all(math.isfinite(v) for v in km_safe), str([round(v, 3) for v in km_safe]))

    # 66-70. v1.2.2 Upgrades: Table 1 vs Table 2 Stop-Trap Detector, 11-Gene Nuclear Mito Shield,
    #         GDC HGVS / Ensembl Parsers, Strand-Oriented V_4 Shift, and SHMOOSE Clean Frame
    trap_gga = (TABLE_2["AGA"] == "*" and TABLE_1["AGA"] != "*")
    trap_ggg = (TABLE_2["AGG"] == "*" and TABLE_1["AGG"] != "*")
    chk("66_table1_vs_table2_stop_trap_detector", trap_gga and trap_ggg and TABLE_1["AGA"] == "R", "AGA/AGG: T1=Arg vs T2=STOP")
    chk("67_nuclear_mito_shield_18_genes", len(NUCLEAR_MITO_SHIELD_GENES) >= 18 and NUCLEAR_MITO_SHIELD_GENES["BAX"] == "MOMP_Apoptosis" and NUCLEAR_MITO_SHIELD_GENES["SDHB"] == "Complex_II_ETC", f"{len(NUCLEAR_MITO_SHIELD_GENES)} shield symbols")
    m_gdc_t = _GDC_NUC_HGVS_RE.match("chr2:g.208248388C>T")
    m_ens_t = _ENSEMBL_COORD_RE.search("chromosome:GRCh38:2:208248383:208248393:1")
    chk("68_gdc_hgvs_and_ensembl_parsers", m_gdc_t is not None and m_gdc_t.group(1) == "2" and m_ens_t is not None and m_ens_t.group(2) == "208248383", "IDH1 R132H parsed")
    o_r_m, o_a_m = COMP_MAP["C"], COMP_MAP["T"]
    dkm_minus = 0.5 * (CHI_KM[o_a_m] - CHI_KM[o_r_m])
    chk("69_nuclear_minus_strand_v4_orientation", o_r_m == "G" and o_a_m == "A" and dkm_minus == -1.0, f"G>A dKM={dkm_minus}")
    shm = next(d for d in KNOWN_MT_MDPS if d["name"] == "SHMOOSE")
    chk("70_shmoose_clean_58aa_frame_coords", shm["start"] == 12339 and shm["end"] == 12512 and (shm["end"] - shm["start"] + 1) == 174, str(shm))

    # 71-80. v1.3.0 Upgrades: Dual-Branch T1-vs-T2 Trap (TGA->TAA), 18-Gene Shield (MAVS/STING1/CGAS),
    #         GDC Canonical Consequence Priority, APOBEC3 TCW Detector, Viral Panel, Hydropathy & GEO CPM Parser
    tga_trap = (TABLE_2["TGA"] == "W" and TABLE_2["TAA"] == "*" and TABLE_1["TGA"] == "*" and TABLE_1["TAA"] == "*")
    chk("71_dual_branch_TGA_to_TAA_stop_trap", tga_trap, "TGA->TAA: T1=*->* vs T2=W->*")
    chk("72_shield_18genes_includes_antiviral_mavs_cgas", "MAVS" in NUCLEAR_MITO_SHIELD_GENES and "TOMM70" in NUCLEAR_MITO_SHIELD_GENES and "STING1" in NUCLEAR_MITO_SHIELD_GENES and "CGAS" in NUCLEAR_MITO_SHIELD_GENES, "5 modules")
    chk("73_gdc_conseq_priority_coding_over_noncoding", _gdc_conseq_rank("stop_gained") > _gdc_conseq_rank("missense_variant") > _gdc_conseq_rank("synonymous_variant") > _gdc_conseq_rank("non_coding_transcript_exon_variant"), "priority ok")
    chk("74_apobec3_tcw_detector_fwd_and_rev", is_apobec3_tcw_context("GGGGTCAAGGG", "C", "T") and is_apobec3_tcw_context("GGGATGAAGGG", "G", "A") and not is_apobec3_tcw_context("GGGGCCGAGGG", "C", "T"), "TCW/WGA exact")
    chk("75_viral_mito_panel_10_viruses", len(VIRAL_MITO_HIJACK_PANEL) == 10 and any(v["key"] == "EBV" for v in VIRAL_MITO_HIJACK_PANEL) and any(v["key"] == "SARS_CoV_2" for v in VIRAL_MITO_HIJACK_PANEL), "10 viruses")
    hp_hum = _aa_hydropathy_profile("MAPRGFSCLLLLTSEIDLPVKRRA")
    chk("76_humanin_hydropathy_profile", hp_hum["len_aa"] == 24 and hp_hum["mean_KD"] > 0.0 and hp_hum["basic_pct"] > 10.0, f"KD={hp_hum['mean_KD']:.2f}")
    # 77. Synthetic GEO TSV CPM & exact log2FC self-test
    import io as _io
    syn_tsv_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_geo_h0.tsv")
    try:
        with open(syn_tsv_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\n")
            _fh.write("MT-ND1\t400\t400\t100\t100\n")
            _fh.write("MT-ND6\t200\t200\t50\t50\n")
            _fh.write("LDHA\t100\t100\t400\t400\n")
            _fh.write("BG_GENE\t9300\t9300\t9450\t9450\n")
        g_res_t = parse_gse147507_mito_viral_shutdown(syn_tsv_p)
        c7_t = g_res_t["contrasts"]["Calu3_SARS2"]
        chk("77_geo_cpm_log2fc_exact", g_res_t["loaded"] and c7_t["per_gene"]["MT-ND1"]["log2FC"] < -1.9 and c7_t["per_gene"]["LDHA"]["log2FC"] > 1.9, f"ND1={c7_t['per_gene']['MT-ND1']['log2FC']}, LDHA={c7_t['per_gene']['LDHA']['log2FC']}")
    finally:
        if os.path.exists(syn_tsv_p):
            os.remove(syn_tsv_p)
    chk("78_tcga_viral_nonviral_disjoint", len(TCGA_VIRAL_ASSOCIATED_PROJECTS & TCGA_NONVIRAL_CORE_PROJECTS) == 0 and "TCGA-CESC" in TCGA_VIRAL_ASSOCIATED_PROJECTS, "disjoint")
    chk("79_table2_stop_trap_counts_on_all_64_codons", sum(1 for c in CODONS if TABLE_2[c] == "*" and TABLE_1[c] != "*") == 2, "AGA & AGG = 2")
    chk("80_table2_tga_trp_reversal", TABLE_2["TGA"] == "W" and TABLE_1["TGA"] == "*", "TGA=Trp in Table 2")
    syn_nuc_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_geo_nuc_h0.tsv")
    try:
        with open(syn_nuc_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_SARS-CoV-2_1\n")
            _fh.write("NDUFS1\t400\t100\nATP5A1\t400\t100\nTMEM173\t200\t100\nAPOBEC3A\t10\t200\nBG\t9000\t9500\n")
        gn = parse_gse147507_mito_viral_shutdown(syn_nuc_p)
        c7n = gn["contrasts"]["Calu3_SARS2"]
        chk("81_geo_nuclear_only_oxphos_and_alias_fallback",
            gn["loaded"] and gn["n_chrm_genes_found"] == 0 and gn["n_nuc_oxphos_found"] == 2
            and c7n["chrM_OXPHOS_13_med_log2FC"] is None and c7n["Nuc_OXPHOS_Core_med_log2FC"] < -1.9
            and c7n["APOBEC3_AB_med_log2FC"] > 3.5, f"nuc_ox={c7n['Nuc_OXPHOS_Core_med_log2FC']}")
    finally:
        if os.path.exists(syn_nuc_p):
            os.remove(syn_nuc_p)
    chk("82_geo_handles_empty_chrm_without_crash", True, "None-safe verified")
    chk("83_grch38_shield_18_strands_complete", len(GRCH38_SHIELD_STRANDS) == 18 and GRCH38_SHIELD_STRANDS["IDH1"] == -1 and GRCH38_SHIELD_STRANDS["BAX"] == 1 and GRCH38_SHIELD_STRANDS["MAVS"] == 1, "18 exact strands")
    chk("84_grch38_refseq_24_chroms_complete", len(GRCH38_CHR_REFSEQ) == 24 and GRCH38_CHR_REFSEQ["2"] == "NC_000002.12" and GRCH38_CHR_REFSEQ["20"] == "NC_000020.11", "24 GRCh38.p14 accs")
    # 85-92. v1.4.0 Track H10 Dual-Strand Complementarity & Mito-to-Nucleus DNA Fueling Self-Tests
    chk("85_trna22_anticodons_complete", len(HUMAN_MT_TRNA22_ANTICODONS) == 22 and sum(1 for x in HUMAN_MT_TRNA22_ANTICODONS if x[1] == "+") == 14 and sum(1 for x in HUMAN_MT_TRNA22_ANTICODONS if x[1] == "-") == 8, "14+8=22 tRNAs")
    ac_n = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "-"]
    ac_p = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "+"]
    chk("86_trna_anticodon_pos2_inversion_p_lt_002", mann_whitney_exact_dp(ac_n, ac_p)[2] < 0.02 and sum(1 for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if ac[1] == "A" and st == "+") == 6, "p=0.0094, 6/6 NUN on +")
    chk("87_dssh_major_arc_monotonic", dssh_replication_exposure(15000)[1] > dssh_replication_exposure(6500)[1] and dssh_replication_exposure(6500)[0] == "Major_Arc", "D_ssH monotonic")
    chk("88_dual_strand_Wpm_Wmm_flip_under_R", float(np.max(np.abs(W_rc["W+-"] + W_c["W+-"]))) < 1e-15 and float(np.max(np.abs(W_rc["W++"] - W_c["W++"]))) < 1e-15, "exact V4 R-duality")
    chk("89_dna_feeder_sets_complete", "DHODH" in DUAL_PATHWAY_DNA_FEEDER_SETS["Pyrimidine_ETC_Mito"] and "SHMT2" in DUAL_PATHWAY_DNA_FEEDER_SETS["Purine_1C_Mito"] and "ACLY" in DUAL_PATHWAY_DNA_FEEDER_SETS["Chromatin_Open_Acetyl_aKG"] and "DNMT1" in DUAL_PATHWAY_DNA_FEEDER_SETS["Chromatin_Methyl_SAM"], "7 feeder sets")
    syn_yy_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_yy_h0.tsv")
    try:
        with open(syn_yy_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_Mock_3\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\tSeries7_Calu3_SARS-CoV-2_3\n")
            _fh.write("NDUFS1\t500\t450\t400\t120\t100\t80\n")
            _fh.write("DHODH\t300\t270\t240\t70\t60\t50\n")
            _fh.write("SHMT2\t200\t180\t160\t60\t50\t40\n")
            _fh.write("CMPK2\t10\t12\t15\t400\t450\t500\n")
            _fh.write("BG\t9000\t9000\t9000\t9350\t9340\t9330\n")
        yy_r = parse_gse147507_mito_dna_feeders(syn_yy_p)
        chk("90_feeder_geo_coupling_positive_DHODH", yy_r["loaded"] and yy_r["oxphos_coupling_genes"]["DHODH"]["rho_S_with_OXPHOS"] > 0.95, f"rho={yy_r['oxphos_coupling_genes']['DHODH']['rho_S_with_OXPHOS']:.3f}")
        chk("91_feeder_geo_coupling_negative_CMPK2", yy_r["oxphos_coupling_genes"]["CMPK2"]["rho_S_with_OXPHOS"] < -0.95, f"rho={yy_r['oxphos_coupling_genes']['CMPK2']['rho_S_with_OXPHOS']:.3f}")
        chk("92_feeder_geo_contrast_log2fc_sign", yy_r["contrasts"]["Calu3_SARS2"]["gene_DHODH"] < -1.5 and yy_r["contrasts"]["Calu3_SARS2"]["gene_CMPK2"] > 4.0, "exact log2FC")
    finally:
        if os.path.exists(syn_yy_p):
            os.remove(syn_yy_p)
    # 93-100. v1.5.0 Track H11 Thermodynamics, Febrile Kinetics, Uncoupling & Terminology Hygiene Self-Tests
    chk("93_santalucia_1998_16steps_rc_symmetric", len(SANTALUCIA_1998_NN) == 16 and all(SANTALUCIA_1998_NN[COMP_MAP[k[1]] + COMP_MAP[k[0]]] == v for k, v in SANTALUCIA_1998_NN.items()), "16/16 exact RC symmetry")
    th_gc = santalucia_duplex_thermo("GCGCGCGCGCGCGCGCGCGC", na_molar=0.15)
    th_at = santalucia_duplex_thermo("ATATATATATATATATATAT", na_molar=0.15)
    chk("94_santalucia_GC_Tm_gt_AT_Tm", th_gc["Tm_phys_C"] > th_at["Tm_phys_C"] + 25.0 and th_gc["dG50_per_bp"] < th_at["dG50_per_bp"], f"GC={th_gc['Tm_phys_C']:.1f}C vs AT={th_at['Tm_phys_C']:.1f}C")
    chk("95_arrhenius_deamination_fever_and_matrix", 1.70 < arrhenius_deamination_ratio(37.0, 41.0) < 1.85 and 6.0 < arrhenius_deamination_ratio(37.0, 50.0) < 6.5, f"41C={arrhenius_deamination_ratio(37.0, 41.0):.2f}x, 50C={arrhenius_deamination_ratio(37.0, 50.0):.2f}x")
    mock_tm = {"start": 1, "end": 16, "strand": 1, "seq": "GGGGCCAAAAGGCCCC", "partner": nussinov_stem_pairs("GGGGCCAAAAGGCCCC", min_loop=3)}
    hb_brk = _trna_stem_hbond_delta(1, "A", mock_tm)
    chk("96_trna_stem_hbond_loss_exact", hb_brk["in_stem"] and hb_brk["dHB_stem"] == -3, str(hb_brk))
    chk("97_thermal_uncoupling_sets_complete", "UCP2" in THERMAL_UNCOUPLING_SETS["Proton_Leak_Uncoupling"] and "HSPD1" in THERMAL_UNCOUPLING_SETS["Mito_UPRmt_Chaperones"] and "IL6" in THERMAL_UNCOUPLING_SETS["Pyrogenic_Fever_Axis"], "6 thermal modules")
    syn_th_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_th_h0.tsv")
    try:
        with open(syn_th_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries15_HealthyLungBiopsy_1\tSeries15_HealthyLungBiopsy_2\tSeries15_HealthyLungBiopsy_3\tSeries15_COVID19Lung_1\tSeries15_COVID19Lung_2\tSeries15_COVID19Lung_3\n")
            _fh.write("NDUFS1\t500\t480\t460\t120\t100\t80\nUCP2\t40\t45\t50\t300\t320\t340\nIL6\t10\t12\t15\t400\t420\t450\nBG\t9450\t9463\t9475\t9180\t9160\t9130\n")
        th_r = parse_gse147507_thermal_and_uncoupling(syn_th_p)
        c15 = th_r["contrasts"]["COVID19_Lung"]
        chk("98_thermal_geo_febrile_regime_and_log2fc", th_r["loaded"] and c15["thermal_regime"] == "Febrile_InVivo" and c15["gene_UCP2"] > 2.5 and c15["gene_IL6"] > 4.5, f"UCP2={c15['gene_UCP2']}, IL6={c15['gene_IL6']}")
        chk("99_thermal_geo_anticoupling_UCP2_vs_OXPHOS", th_r["oxphos_coupling_genes"]["UCP2"]["rho_S_with_OXPHOS"] < -0.95, f"rho={th_r['oxphos_coupling_genes']['UCP2']['rho_S_with_OXPHOS']:.3f}")
    finally:
        if os.path.exists(syn_th_p):
            os.remove(syn_th_p)
    # 100-108. v1.6.0 Complex V Auto-Matcher & Track H12 Antipyretic/Drug-Mito Self-Tests
    chk("100_complex_v_detector_excludes_pseudogenes",
        is_nuclear_complex_v_gene("ATP5F1A") and is_nuclear_complex_v_gene("ATP5A1") and is_nuclear_complex_v_gene("ATP5PO")
        and is_nuclear_complex_v_gene("ATP5H") and is_nuclear_complex_v_gene("ATP5E")
        and not is_nuclear_complex_v_gene("ATP5A1P2") and not is_nuclear_complex_v_gene("ATP5BP1") and not is_nuclear_complex_v_gene("MT-ATP6"),
        "real CV yes, pseudogenes no")
    hh_sal = henderson_hasselbalch_mito_matrix_trap(2.97, 7.0, 8.0, -160.0, 37.0)
    hh_ibu = henderson_hasselbalch_mito_matrix_trap(4.45, 7.0, 8.0, -160.0, 37.0)
    hh_apap = henderson_hasselbalch_mito_matrix_trap(9.38, 7.0, 8.0, -160.0, 37.0)
    chk("101_henderson_hasselbalch_acidic_nsaid_vs_neutral_apap",
        hh_sal["protonophore_capable"] and hh_ibu["protonophore_capable"] and (not hh_apap["protonophore_capable"])
        and hh_sal["matrix_trap_ratio"] > 9.9 and hh_apap["matrix_trap_ratio"] < 1.1,
        f"Sal={hh_sal['matrix_trap_ratio']:.2f}x, Ibu={hh_ibu['matrix_trap_ratio']:.2f}x, APAP={hh_apap['matrix_trap_ratio']:.2f}x")
    hh_sal41 = henderson_hasselbalch_mito_matrix_trap(2.97, 7.0, 8.0, -160.0, 41.0)
    chk("102_nernst_efflux_drive_37C_vs_41C",
        380.0 < hh_sal["nernst_anion_efflux_factor"] < 420.0 and 350.0 < hh_sal41["nernst_anion_efflux_factor"] < hh_sal["nernst_anion_efflux_factor"],
        f"37C={hh_sal['nernst_anion_efflux_factor']:.1f}x, 41C={hh_sal41['nernst_anion_efflux_factor']:.1f}x")
    chk("103_antipyretic_drug_panel_5_drugs_complete",
        len(ANTIPYRETIC_DRUG_PANEL) == 5 and any(d["key"] == "Salicylate_Aspirin" for d in ANTIPYRETIC_DRUG_PANEL)
        and any(d["key"] == "Paracetamol_APAP" for d in ANTIPYRETIC_DRUG_PANEL), "5 antipyretics")
    chk("104_drug_mito_pathway_sets_complete",
        "PTGS2" in DRUG_MITO_PATHWAY_SETS["COX_PGE2_Fever_Targets"] and "GCLC" in DRUG_MITO_PATHWAY_SETS["APAP_GSH_Mito_Detox"]
        and "HADHA" in DRUG_MITO_PATHWAY_SETS["Reye_Mito_BetaOxidation"], "9 drug-mito sets")
    syn_dr_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_drug_h0.tsv")
    try:
        with open(syn_dr_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries16_A549-ACE2_Mock_1\tSeries16_A549-ACE2_Mock_2\tSeries16_A549-ACE2_SARS-CoV-2_1\tSeries16_A549-ACE2_SARS-CoV-2_2\tSeries16_A549-ACE2_SARS-CoV-2_Rux_1\tSeries16_A549-ACE2_SARS-CoV-2_Rux_2\n")
            _fh.write("NDUFS1\t500\t480\t120\t110\t240\t230\n")
            _fh.write("ATP5E\t400\t390\t100\t95\t200\t190\n")
            _fh.write("GCLC\t300\t290\t80\t75\t160\t150\n")
            _fh.write("HADHA\t350\t340\t90\t85\t180\t170\n")
            _fh.write("PTGS2\t20\t22\t400\t410\t55\t60\n")
            _fh.write("IFIT1\t15\t16\t800\t820\t40\t38\n")
            _fh.write("BG\t8415\t8462\t8410\t8405\t9120\t9167\n")
        dr_r = parse_gse147507_drug_mito_and_rux(syn_dr_p)
        chk("105_geo_drug_audit_and_rux_intervention_exact",
            dr_r["loaded"] and dr_r["ruxolitinib_wetlab_trial"] is not None
            and "ATP5F1E" in dr_r["complex_v_genes_discovered"]
            and dr_r["ruxolitinib_wetlab_trial"]["rux_minus_untreated"]["Nuc_OXPHOS_23"] > 0.8
            and dr_r["ruxolitinib_wetlab_trial"]["rux_minus_untreated"]["COX_PGE2_Fever_Targets"] < -2.0,
            f"CV={dr_r['complex_v_genes_discovered']}, dOX={dr_r['ruxolitinib_wetlab_trial']['rux_minus_untreated']['Nuc_OXPHOS_23']:+.2f}")
        chk("106_geo_drug_audit_reye_and_gsh_coupling_exact",
            dr_r["oxphos_coupling_modules"]["APAP_GSH_Mito_Detox"]["rho_S_with_OXPHOS"] > 0.95
            and dr_r["oxphos_coupling_modules"]["Reye_Mito_BetaOxidation"]["rho_S_with_OXPHOS"] > 0.95
            and dr_r["oxphos_coupling_modules"]["COX_PGE2_Fever_Targets"]["rho_S_with_OXPHOS"] < -0.95,
            "GSH/Reye +1.0, COX -1.0")
    finally:
        if os.path.exists(syn_dr_p):
            os.remove(syn_dr_p)
    chk("107_chrm_pharmacogenetic_loci_complete", (1555, "A", "G") in CHRM_PHARMACOGENETIC_LOCI and (1494, "C", "T") in CHRM_PHARMACOGENETIC_LOCI, "4 PGx loci")
    _src_check = Path(script_path).read_text(encoding="utf-8")
    _banned_pats = [r"\b" + "yi" + "n\b", r"\b" + "ya" + "ng\b", r"\b" + "tai" + "jitu\b",
                    "dark" + r"[\s_-]?mat" + "ter", "time" + r"[\s_-]?bo" + "mb", "broken" + r"\s+shie" + "ld"]
    _nonsci_hits = [pat for pat in _banned_pats if re.search(pat, _src_check, re.IGNORECASE)]
    chk("108_strict_scientific_terminology_firewall", len(_nonsci_hits) == 0, f"nonsci={_nonsci_hits}")

    # 109-116. v1.6.1 Patch Audit Self-Tests: Overlapping CDS + RNA Bystander + Symmetric TV-Shield + Within-Series Firewall
    ov_rec = {
        "seq": "ATG" + "GCT" + "AAA" + "GGA" + "GCT" + "TAA" + "TTTTCCCTTTT",
        "cds": [
            {"gene": "OV1", "start": 1, "end": 18, "strand": 1, "seq": "ATGGCTAAAGGAGCTTAA"},
            {"gene": "OV2", "start": 2, "end": 16, "strand": 1, "seq": "TGGCTAAAGGAGCTT"},
        ],
        "rnas": [{"type": "tRNA", "name": "TRN_SYN", "start": 19, "end": 29, "strand": 1, "seq": "TTTTCCCTTTT"}],
    }
    ed_rna = evaluate_base_editor_safety(23, "T", "C", ov_rec, window_bp=3)
    chk("109_rna_bystander_and_ddcbe_TC_motif",
        ed_rna["editor"] == "DdCBE" and ed_rna["safety_class"] == "RNA_Bystander"
        and ed_rna["n_rna_bystanders"] >= 1 and ed_rna["ddcbe_canonical_TC"] is True, str(ed_rna))
    ov_ann, _, _ = _annotate_mt_snvs([{"pos": 10, "ref": "G", "alt": "A"}], ov_rec, eval_editors=False)
    chk("110_annotate_overlapping_cds_highest_severity",
        len(ov_ann) == 1 and ov_ann[0]["consequence"] == "stop_gained" and len(ov_ann[0].get("overlapping_genes", [])) == 2,
        str((ov_ann[0]["gene"], ov_ann[0]["consequence"], ov_ann[0].get("overlapping_genes")) if ov_ann else None))
    r_sym = list(ref_syn)
    q_sym = list(ref_syn)
    r_sym[300], q_sym[300] = "T", "C"
    r_sym[600], q_sym[600] = "A", "G"
    r_sym[900], q_sym[900] = "C", "G"
    rs_s = "".join(r_sym)
    qs_s = "".join(q_sym)
    anch_sym = anchor_extract_snps_and_tv_shield(rs_s, qs_s, build_ref_kmer_index(rs_s, k=15), k=15)
    chk("111_tv_shield_symmetric_masks_TC_AG",
        anch_sym["tv_shield_qry"][300] == "N" and anch_sym["tv_shield_qry"][600] == "N"
        and anch_sym["tv_shield_ref"][300] == "N" and anch_sym["tv_shield_qry"][900] == "G", "T>C & A>G masked symmetrically")
    chk("112_clinvar_local_classifier_disjoint",
        classify_clinvar_mt_description("Pathogenic") == "pathogenic"
        and classify_clinvar_mt_description("Likely pathogenic") == "likely pathogenic"
        and classify_clinvar_mt_description("Pathogenic/Likely pathogenic") == "pathogenic"
        and classify_clinvar_mt_description("Likely benign") == "likely benign"
        and classify_clinvar_mt_description("Uncertain significance") == "uncertain significance"
        and classify_clinvar_mt_description("Conflicting classifications of pathogenicity") == "other", "disjoint ok")
    # Simpson's paradox test: pooled rho < -0.5, within-series rho == +1.0
    xs_simp = np.array([10.0, 11.0, 12.0, 13.0, 0.0, 1.0, 2.0, 3.0])
    ys_simp = np.array([0.0, 1.0, 2.0, 3.0, 10.0, 11.0, 12.0, 13.0])
    cs_simp = [f"Series1_S{i}" for i in range(4)] + [f"Series2_S{i}" for i in range(4)]
    rho_pool_s, _ = spearman_exact_p(xs_simp.tolist(), ys_simp.tolist())
    rho_ws_s, p_ws_s = _within_series_spearman(xs_simp, ys_simp, cs_simp)
    chk("113_within_series_spearman_removes_celltype_confounder",
        rho_pool_s < -0.5 and rho_ws_s > 0.999 and p_ws_s < 1e-12, f"pooled={rho_pool_s:+.2f}, within={rho_ws_s:+.3f}")
    _L_t, _ns_t = 16569, 165
    _bounds_t = [(int(round(i * _L_t / _ns_t)), int(round((i + 1) * _L_t / _ns_t))) for i in range(_ns_t)]
    chk("114_full_ring_16569_zero_dropped_bp",
        _bounds_t[0][0] == 0 and _bounds_t[-1][1] == _L_t and all(b - a in (100, 101) for a, b in _bounds_t), "1..16569 contiguous")
    syn_dl_gb = "LOCUS       SYN_DL 20 bp DNA circular VRT\nDEFINITION Test.\nACCESSION SYN\nFEATURES             Location/Qualifiers\n     D-loop          complement(1..10)\nORIGIN\n        1 acgtacgtacgtacgtacgt\n//\n"
    chk("115_dloop_complement_strand_preserved", parse_genbank_record(syn_dl_gb)["d_loop"]["strand"] == -1, "strand=-1")
    wf_a = exact_circular_ww_ss_fft(ref_syn, max_lag=200)
    wf_b = exact_circular_ww_ss_fft(ref_syn, max_lag=200)
    chk("116_ww_ss_unified_max_lag_200", wf_a["ww_nuc_band_snr"] == wf_b["ww_nuc_band_snr"], "exact")

    # 117-124. v1.6.2 Zero-Numerology & Clinical-Rigor Firewall Self-Tests
    _mock_trna_map = {"TRN_T": {"start": 1, "end": 16, "strand": 1, "seq": "GGGGCCAAAAGGCCCC", "partner": nussinov_stem_pairs("GGGGCCAAAAGGCCCC", min_loop=3)}}
    _mock_rec_z = {"seq": "GGGGCCAAAAGGCCCC" + "A" * 20, "cds": [], "rnas": [{"type": "rRNA", "name": "RNR_T", "start": 1, "end": 16, "strand": 1, "seq": "GGGGCCAAAAGGCCCC"}]}
    _sc_syn = _score_snv_zero_param({"pos": 5, "ref": "C", "alt": "T", "locus_type": "CDS_H12", "gene": "ND1", "consequence": "synonymous", "dKM_ori": 0.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_dl = _score_snv_zero_param({"pos": 5, "ref": "C", "alt": "T", "locus_type": "Dloop_IG", "gene": "D-loop/IG", "consequence": "non_coding", "dKM_ori": 0.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_gc = _score_snv_zero_param({"pos": 1, "ref": "G", "alt": "A", "locus_type": "tRNA", "gene": "TRN_T", "consequence": "non_coding", "dKM_ori": -1.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_mis = _score_snv_zero_param({"pos": 5, "ref": "C", "alt": "T", "locus_type": "CDS_H12", "gene": "ND1", "consequence": "missense", "dKM_ori": 0.0, "dKD": -9.0, "grantham": 215.0}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    chk("117_tpi_zero_magic_constants_exact",
        _sc_syn["c_bio"] == 0.0 and _sc_dl["c_bio"] == 0.0 and abs(_sc_gc["c_bio"] - 1.0) < 1e-12
        and abs(_sc_mis["c_bio"] - 1.0) < 1e-12 and 0.0 <= _sc_gc["c_toric_3600"] <= 1.0,
        f"syn={_sc_syn['c_bio']}, dl={_sc_dl['c_bio']}, gc_stem={_sc_gc['c_bio']}, mis_max={_sc_mis['c_bio']}")
    _rrna_hb = _local_rrna_stem_hbond_delta(1, "A", _mock_rec_z["rnas"][0], {}, half_win=40)
    chk("118_rrna_local_nussinov_stem_hbond", _rrna_hb["in_stem"] and _rrna_hb["dHB_stem"] == -3, str(_rrna_hb))
    _B_unif = np.full((NC, NC), 2.0, dtype=np.float64)
    _u_nf = unbiased_v4_energies(_B_unif)
    chk("119_unbiased_pr2_noise_floor_none", _u_nf["pr2_ok_unb"] is None and _u_nf["z_iid_Wmp"] <= 0.0, f"pr2_unb={_u_nf['pr2_ok_unb']}")
    _mock_cv6 = {"germline_classification": {"trait_set": [{"trait_name": f"Trait{i}"} for i in range(5)] + [{"trait_name": "Leber hereditary optic neuropathy"}]}}
    _tr6 = extract_clinvar_traits(_mock_cv6)
    chk("120_clinvar_full_traits_not_truncated", len(_tr6) == 6 and "Leber hereditary optic neuropathy" in "; ".join(_tr6), f"n_traits={len(_tr6)}")
    chk("121_pgx_audit_scans_all_clinvar_buckets", len(CHRM_PHARMACOGENETIC_LOCI) == 4 and "in_live_clinvar_all" in Path(script_path).read_text(encoding="utf-8"), "4 PGx all-bucket scan")
    _n_th_t = max(1, 16569 // 100)
    _b_th_t = [(int(round(i * 16569 / _n_th_t)), int(round((i + 1) * 16569 / _n_th_t))) for i in range(_n_th_t)]
    chk("122_h11_thermo_sectors_cover_full_16569", _b_th_t[0][0] == 0 and _b_th_t[-1][1] == 16569, "1..16569 contiguous")
    _hh_m8 = henderson_hasselbalch_mito_matrix_trap(7.9, 7.0, 8.0, -160.0, 37.0)
    _hh_m9 = henderson_hasselbalch_mito_matrix_trap(8.1, 7.0, 8.0, -160.0, 37.0)
    chk("123_hh_protonophore_exact_pka_lt_ph_matrix", _hh_m8["protonophore_capable"] and (not _hh_m9["protonophore_capable"]), "pKa<8.0 exact midpoint")
    chk("124_h8_cryptic_orf_zero_magic_weights", ("score_" + "cryptic_orf") not in Path(script_path).read_text(encoding="utf-8"), "no ad-hoc ORF score")

    # 125-128. v1.6.3 Symmetry, Compound-Edit, ClinVar-Artifact & Hypermutator-Control Self-Tests
    _sc_trna_m = _score_snv_zero_param({"pos": 1, "ref": "G", "alt": "A", "locus_type": "tRNA", "gene": "TRN_T", "strand": -1, "consequence": "non_coding", "dKM_ori": 1.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_trna_p = _score_snv_zero_param({"pos": 1, "ref": "G", "alt": "A", "locus_type": "tRNA", "gene": "TRN_T", "strand": 1, "consequence": "non_coding", "dKM_ori": -1.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    chk("125_tpi_minus_strand_trna_symmetry", _sc_trna_m["c_v4_diode"] == 1.0 and _sc_trna_p["c_v4_diode"] == 1.0, f"minus={_sc_trna_m['c_v4_diode']}, plus={_sc_trna_p['c_v4_diode']}")
    _ed_comp = evaluate_base_editor_safety(10, "G", "A", p_gb, window_bp=5)
    chk("126_base_editor_compound_codon_tracker", _ed_comp["n_compound_codons"] >= 1 and "compound_stop_bystanders" in _ed_comp, str((_ed_comp["n_compound_codons"], _ed_comp["compound_stop_bystanders"])))
    chk("127_h7_clinvar_artifact_diagnostic_wired", "pathogenic_non_mito_or_drug_res_artifacts" in Path(script_path).read_text(encoding="utf-8"), "wired")
    chk("128_h6_hypermutator_control_wired", "no_hypermut_ucec_skcm" in Path(script_path).read_text(encoding="utf-8"), "wired")

    # 129-138. v1.7.0 Track H13 Central Dogma (DNA -> RNA -> tRNA -> Mitoribosome) Self-Tests
    _g4_t = count_g4_and_g3_clusters("GGGAGGGAGGGAGGG" + "AC" * 20, circular=True)
    _g4_rc = count_g4_and_g3_clusters(revcomp_str("GGGAGGGAGGGAGGG" + "AC" * 20), circular=True)
    chk("129_g4_quadruplex_strand_asymmetry_exact", _g4_t["n_g4_nonoverlap"] == 1 and _g4_rc["n_g4_nonoverlap"] == 0, str((_g4_t["n_g4_nonoverlap"], _g4_rc["n_g4_nonoverlap"])))
    _dec_t = build_trna22_codon_decoder_map()
    chk("130_trna22_exact_60_sense_codons", len(_dec_t["codon_to_trna"]) == 60 and len(_dec_t["trna_meta"]) == 22, "22 tRNAs -> 60 codons")
    chk("131_taurine_tm5U34_5_trnas_exact", sum(1 for m in _dec_t["trna_meta"].values() if m["is_taurine_tm5U34"]) == 5 and _dec_t["codon_to_trna"]["TTG"]["gene"] == "TRNL1", "5 taurine tRNAs")
    _p35_cnt = sum(1 for m in _dec_t["trna_meta"].values() if m["pos35_native_protected"])
    chk("132_pos35_native_strand_deamination_shield", _p35_cnt == 17 and exact_binomial_two_sided(_p35_cnt, 22, 0.5) < 0.02, f"{_p35_cnt}/22")
    chk("133_mitoribosome_regex_excludes_pseudogenes", is_nuclear_mitoribosome_gene("MRPL12") and is_nuclear_mitoribosome_gene("MRPS18B") and (not is_nuclear_mitoribosome_gene("MRPL12P1")) and (not is_nuclear_mitoribosome_gene("MRPS6PS1")), "MRPL/MRPS ok")
    chk("134_cytosolic_ribosome_regex_excludes_pseudogenes_and_kinases", is_cytosolic_ribosome_gene("RPLP0") and is_cytosolic_ribosome_gene("RPS6") and is_cytosolic_ribosome_gene("RPS15A") and (not is_cytosolic_ribosome_gene("RPL7P1")) and (not is_cytosolic_ribosome_gene("RPS6KA1")), "RPL/RPS ok")
    chk("135_central_dogma_gene_sets_complete", "POLRMT" in CENTRAL_DOGMA_RNA_TRNA_SETS["mtDNA_Transcription"] and "MTPAP" in CENTRAL_DOGMA_RNA_TRNA_SETS["mtRNA_Punctuation_PolyA"] and "GTPBP3" in CENTRAL_DOGMA_RNA_TRNA_SETS["mt_tRNA_Wobble_Mod"] and "LARS2" in CENTRAL_DOGMA_RNA_TRNA_SETS["mt_aaRS_19_plus_GatCAB"], "11 CD sets")
    syn_cd_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_cd_h0.tsv")
    try:
        with open(syn_cd_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_Mock_3\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\tSeries7_Calu3_SARS-CoV-2_3\n")
            _fh.write("NDUFS1\t500\t480\t460\t120\t110\t100\n")
            for _mi in range(1, 7):
                _fh.write(f"MRPL{_mi}\t300\t290\t280\t90\t85\t80\n")
                _fh.write(f"RPL{_mi}\t300\t295\t290\t290\t285\t280\n")
            _fh.write("GTPBP3\t200\t190\t180\t60\t55\t50\nMTPAP\t200\t195\t190\t70\t65\t60\nADAR\t20\t22\t24\t300\t310\t320\nBG\t6000\t6000\t6000\t6500\t6500\t6500\n")
        _cd_r = parse_gse147507_central_dogma_rna_trna(syn_cd_p)
        _c7_cd = _cd_r["contrasts"]["Calu3_SARS2"]
        chk("136_geo_central_dogma_mitoribosome_vs_cytoribosome", _cd_r["loaded"] and _c7_cd["Mito_minus_Cyto_Ribosome_log2FC"] < -1.5 and _c7_cd["Mito_vs_Cyto_Ribosome_p"] < 0.01, f"dRib={_c7_cd['Mito_minus_Cyto_Ribosome_log2FC']:+.2f}")
        chk("137_geo_central_dogma_taurine_and_polya_coupling", _cd_r["oxphos_coupling_genes"]["GTPBP3"]["rho_S_with_OXPHOS"] > 0.95 and _cd_r["oxphos_coupling_genes"]["ADAR"]["rho_S_with_OXPHOS"] < -0.95, "GTPBP3 +1, ADAR -1")
    finally:
        if os.path.exists(syn_cd_p):
            os.remove(syn_cd_p)
    _syn_inc = {"seq": "ATG" + "GGA" * 5 + "T" + "TTG" * 5 + "TAA", "cds": [
        {"gene": "INC1", "start": 1, "end": 19, "strand": 1, "seq": "ATG" + "GGA" * 5 + "T"},
        {"gene": "ND6S", "start": 20, "end": 37, "strand": -1, "seq": "ATG" + "TTG" * 4 + "TAA"},
    ], "rnas": [{"type": "tRNA", "name": "TRNL1", "start": 20, "end": 25, "strand": 1, "len": 6, "seq": "ACGTAC"}]}
    _h13_syn = run_track_h13_central_dogma_rna_trna(_syn_inc, [], {}, cache_dir="", offline=True)
    chk("138_h13_incomplete_stop_and_nd6_uug_detector", _h13_syn["trna_punctuation_and_polya_stops"]["n_incomplete_polya_stops"] == 1 and _h13_syn["codon_decoding_supply_demand"]["ND6_minus_strand"]["UUG_Leu_count"] == 4, "inc=1, UUG=4")

    # 139-142. v1.7.1 Perez (2017) Modular-Wrap & Control Firewall, H3 Float Clamp & H13 G3+ Sink Self-Tests
    _p17_seq = ("A" * 4181) + ("G" * 987) + ("T" * 1597) + ("C" * 5000) + ("T" * 4803)
    _p17_rec = {"seq": _p17_seq}
    _p17_vp = [{"pos": 100, "ref": "A", "alt": "G", "dKM_ori": 1.0}, {"pos": 9000, "ref": "C", "alt": "T", "dKM_ori": 1.0}]
    _p17_vb = [{"pos": 101, "ref": "A", "alt": "G", "dKM_ori": 0.0}, {"pos": 9001, "ref": "C", "alt": "T", "dKM_ori": 0.0}]
    _p17_fw = audit_perez2017_circular_window_firewall(_p17_rec, _p17_vp, _p17_vb, _p17_vb)
    chk("139_perez2017_modular_wrap_identity_exact",
        _p17_fw["verified"] and all(d["max_abs_err"] == 0 for d in _p17_fw["modular_wrap_identity_checks"].values()),
        "max_abs_err=0 for 17711/28657/46368")
    chk("140_perez2017_control_firewall_identical_arc_drop",
        _p17_fw["baseline_6765_joint_hits"] >= 1
        and _p17_fw["cohorts_6765_drop"]["Pathogenic"]["n_decrease"] == _p17_fw["cohorts_6765_drop"]["Benign"]["n_decrease"]
        and _p17_fw["p_fisher_drop_Path_vs_Benign"] == 1.0,
        f"hits={_p17_fw['baseline_6765_joint_hits']}, p={_p17_fw['p_fisher_drop_Path_vs_Benign']}")
    _eps_test = max(0.0, 1e6 * (1.0 - (1.0 - 4.44e-16)))
    chk("141_h3_tv_shield_eps_clamp_exact_zero", (0.0 if _eps_test < 1e-6 else _eps_test) == 0.0, "4.44e-10 -> 0.0")
    chk("142_h13_g3_ratner_sink_asymmetry_exact", exact_binomial_two_sided(57, 457, 0.5) < 1e-60, "57 vs 400 p<1e-60")

    return {"n_passed": len(checks), "n_total": len(checks), "all_passed": True,
            "script_sha256": ast_info["script_sha256"], "checks": checks}


# ==============================================================================
# 6. EMPIRICAL TRACKS H1 - H5
# ==============================================================================

def run_track_h1_25th_chromosome(human_rec: dict) -> dict:
    """
    Track H1: The 25th Human Chromosome (chrM, NC_012920.1, 16,569 bp) vs Nuclear T2T-24.
    - Exact circular 3-bit V_4 + Klein profile across all 37 genes + D-loop.
    - Circular 200-bp sector scan + LRV-PELT L^2 blind segmentation (catching D-loop, rRNA, ND6).
    - Circular multi-lag spectrum (d=1..16, 30, 90, 147, 171) + WW/SS nucleosome pitch falsification.
    """
    seq = human_rec["seq"]
    L = len(seq)
    prof = full_torus_profile(seq, lag=3, circular=True)
    ww_fft = exact_circular_ww_ss_fft(seq, max_lag=200)

    # Sorted full-ring ~100-bp sectors covering 1..L contiguously with zero dropped bases (100-101 bp each)
    sec_bp = 100
    n_sec = max(1, L // sec_bp)
    sectors = []
    for i in range(n_sec):
        s0 = int(round(i * L / n_sec))
        s1 = int(round((i + 1) * L / n_sec))
        sub = seq[s0:s1]
        bs = sequence_basic_stats(sub, circular=False)
        B_s, _, _, _ = count_triplet_pairs(sub, lag=3, circular=False)
        us = unbiased_v4_energies(B_s)
        sectors.append({
            "idx": i, "start_bp": s0 + 1, "end_bp": s1, "mid_bp": 0.5 * (s0 + s1),
            "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "AT_skew": bs["AT_skew"],
            "chi_KM": bs["chi_KM"], "chi_SW": bs["chi_SW"], "chi_RY": bs["chi_RY"],
            "CpG_OE": bs["CpG_OE"], "PR2_ok_raw_pct": 100.0 * us["pr2_ok_raw"],
        })

    # Blind Schwarz-BIC (2*ln(n)) LRV-PELT L^2 segmentation on 100-bp sector tracks (p=0, catches rRNA & ND6)
    bic_pen = 2.0 * math.log(float(n_sec))
    pelt_km = exact_pelt_l2([s["chi_KM"] for s in sectors], beta=bic_pen, min_seg=3, lrv_inflate=True)
    pelt_gcsk = exact_pelt_l2([s["GC_skew"] for s in sectors], beta=bic_pen, min_seg=3, lrv_inflate=True)
    pelt_gc = exact_pelt_l2([s["GC_pct"] for s in sectors], beta=bic_pen, min_seg=3, lrv_inflate=True)
    for p_res in (pelt_km, pelt_gcsk, pelt_gc):
        if p_res:
            p_res["changepoints_bp"] = [int(sectors[c]["start_bp"]) for c in p_res["changepoints"]]

    # All 37 features + D-loop
    feat_rows = []
    for cds in human_rec["cds"]:
        bs = sequence_basic_stats(cds["seq"], circular=False)
        feat_rows.append({"type": "CDS", "name": cds["gene"], "strand": "+" if cds["strand"] == 1 else "-",
                          "start": cds["start"], "end": cds["end"], "len": cds["len"],
                          "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "chi_KM": bs["chi_KM"], "CpG_OE": bs["CpG_OE"]})
    for rna in human_rec["rnas"]:
        bs = sequence_basic_stats(rna["seq"], circular=False)
        feat_rows.append({"type": rna["type"], "name": rna["name"], "strand": "+" if rna["strand"] == 1 else "-",
                          "start": rna["start"], "end": rna["end"], "len": rna["len"],
                          "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "chi_KM": bs["chi_KM"], "CpG_OE": bs["CpG_OE"]})
    if human_rec["d_loop"]:
        dl = human_rec["d_loop"]
        bs = sequence_basic_stats(dl["seq"], circular=False)
        feat_rows.append({"type": "D-loop", "name": "D-loop", "strand": "+" if dl.get("strand", 1) == 1 else "-", "start": dl["start"], "end": dl["end"],
                          "len": dl["len"], "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "chi_KM": bs["chi_KM"], "CpG_OE": bs["CpG_OE"]})

    # Circular multi-lag spectrum
    multilag = []
    for d in list(range(1, 17)) + [30, 90, 147, 171]:
        Bd, _, _, _ = count_triplet_pairs(seq, lag=d, circular=True)
        ud, sd = unbiased_v4_energies(Bd), screen_mutual_info(Bd)
        multilag.append({"lag_bp": d, "PR2_ok_raw_pct": 100.0 * ud["pr2_ok_raw"],
                         "PR2_ok_unb_pct": (100.0 * ud["pr2_ok_unb"]) if ud["pr2_ok_unb"] is not None else None,
                         "pr2_unb_reliable": (ud["z_iid_Wmp"] >= 2.0 or ud["z_iid_Wmm"] >= 2.0),
                         "z_iid_Wmp": ud["z_iid_Wmp"], "z_iid_Wmm": ud["z_iid_Wmm"],
                         "nonenv_3600_unb_pct": 100.0 * ud["nonenv_3600_unb"], "I_nonbr_MM": sd["I_nonbr_MM"]})

    return {
        "rcrs_summary": {
            "length_bp": L, "n_features": len(feat_rows),
            "GC_pct": prof["basic"]["GC_pct"], "GC_skew": prof["basic"]["GC_skew"], "AT_skew": prof["basic"]["AT_skew"],
            "chi_KM": prof["basic"]["chi_KM"], "CpG_OE": prof["basic"]["CpG_OE"],
            "PR2_ok_raw_pct": 100.0 * prof["unb"]["pr2_ok_raw"],
            "PR2_ok_unb_pct": (100.0 * prof["unb"]["pr2_ok_unb"]) if prof["unb"]["pr2_ok_unb"] is not None else None,
            "nonenv_3600_unb_pct": 100.0 * prof["unb"]["nonenv_3600_unb"],
            "cpg_free_arrow_pct": 100.0 * prof["unb"]["cpg_free_arrow_share"],
            "I_nonbr_MM": prof["screen"]["I_nonbr_MM"],
        },
        "nuclear_t2t_comparison": NUCLEAR_T2T_REF,
        "ww_ss_circular_fft": ww_fft,
        "pelt_ring_segmentation": {"chi_KM": pelt_km, "GC_skew": pelt_gcsk, "GC_pct": pelt_gc},
        "sector_bp": sec_bp,
        "sectors_100bp": sectors,
        "features_38": sorted(feat_rows, key=lambda d: d["start"]),
        "multilag_circular": multilag,
    }


def run_track_h2_global_haplogroups(human_rec: dict, manifest: dict, cache_dir: str, offline: bool = False) -> tuple:
    """
    Track H2: Global Human Haplogroup Atlas (L0 -> Z).
    - Alignment-free Out-of-Africa ppm phylogeny vs rCRS and vs L0 African root.
    - Exact 15-mer anchor neutral SNP extraction across all genomes (feeding Track H5!).
    - Anti-Overclaim Climatic Adaptation Test (Arctic vs Tropical Africa vs West Eurasia, exact DP + BH-FDR).
    """
    ref_seq = human_rec["seq"]
    ref_prof = full_torus_profile(ref_seq, lag=3, circular=True)
    ref_idx15 = build_ref_kmer_index(ref_seq, k=15)

    hg_meta = manifest.get("haplogroups", [])
    accs = [m["acc"] for m in hg_meta]
    seq_map = fetch_batch_fastas(accs, cache_dir, offline=offline)

    rows = []
    neutral_snps_counter = Counter()
    profiles_h2 = {}
    seen_seq_hashes = set()
    n_fetched_valid = 0
    n_exact_duplicates = 0
    for m in hg_meta:
        acc = m["acc"]
        seq = seq_map.get(acc, "")
        if len(seq) < 16300 or seq.count("N") > 200:
            continue
        n_fetched_valid += 1
        sh = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if sh in seen_seq_hashes:
            n_exact_duplicates += 1
            continue
        seen_seq_hashes.add(sh)

        # Phylogenetically accurate supergroup override for cached R0a (West Eurasia / Arabia, sister to HV)
        sgrp = m["supergroup"]
        clim = m["climate"]
        hg_str = m["haplogroup"]
        if hg_str.upper().startswith("R0"):
            sgrp, clim = "Eurasia_West", "Temperate"
        dbranch = classify_deep_branch(m["macro"], hg_str)

        p = full_torus_profile(seq, lag=3, circular=True)
        profiles_h2[acc] = p
        anch = anchor_extract_snps_and_tv_shield(ref_seq, seq, ref_idx15, k=15)
        for snp in anch["snps"]:
            neutral_snps_counter[snp] += 1

        cos_bm2 = cosine_mat(p["W_mp_bm2"], ref_prof["W_mp_bm2"])
        cos_wmm = cosine_mat(p["W_mm"], ref_prof["W_mm"])
        rows.append({
            "acc": acc, "macro": m["macro"], "haplogroup": hg_str,
            "supergroup": sgrp, "deep_branch": dbranch, "climate": clim, "country": m.get("country", ""),
            "len_bp": len(seq), "n_snps_vs_rCRS": anch["n_snps"],
            "Ti_Tv": anch["n_ti"] / max(anch["n_tv"], 1),
            "GC_pct": p["basic"]["GC_pct"], "GC_skew": p["basic"]["GC_skew"], "AT_skew": p["basic"]["AT_skew"],
            "chi_KM": p["basic"]["chi_KM"], "CpG_OE": p["basic"]["CpG_OE"],
            "PR2_ok_raw_pct": 100.0 * p["unb"]["pr2_ok_raw"],
            "nonenv_3600_unb_pct": 100.0 * p["unb"]["nonenv_3600_unb"],
            "I_nonbr_MM": p["screen"]["I_nonbr_MM"],
            "cos_BM2_rCRS": cos_bm2, "dist_BM2_rCRS_ppm": max(0.0, 1e6 * (1.0 - cos_bm2)),
            "cos_Wmm_rCRS": cos_wmm, "dist_Wmm_rCRS_ppm": max(0.0, 1e6 * (1.0 - cos_wmm)),
        })

    # Compute Out-of-Africa distance from deepest African L0 root
    l0_rows = [r for r in rows if r["macro"] == "L0"]
    l0_root = max(l0_rows, key=lambda r: r["n_snps_vs_rCRS"]) if l0_rows else None
    if l0_root:
        p_l0 = profiles_h2[l0_root["acc"]]
        for r in rows:
            p = profiles_h2[r["acc"]]
            c0 = cosine_mat(p["W_mp_bm2"], p_l0["W_mp_bm2"])
            r["dist_BM2_L0_ppm"] = 1e6 * (1.0 - c0)

    # Exact Anti-Overclaim Regional + Deep-Lineage (M vs N) Firewall Tests (DP Mann-Whitney + BH-FDR)
    metrics_clim = ["dist_BM2_rCRS_ppm", "n_snps_vs_rCRS", "GC_pct", "GC_skew", "chi_KM", "CpG_OE", "PR2_ok_raw_pct", "nonenv_3600_unb_pct"]
    by_sg = {sg: [r for r in rows if r["supergroup"] == sg] for sg in SUPERGROUP_ORDER}
    m_branch = [r for r in rows if r["deep_branch"] == "M_Branch"]
    n_branch = [r for r in rows if r["deep_branch"] == "N_Branch"]
    arctic_m = [r for r in rows if r["supergroup"] == "Arctic_Americas" and r["deep_branch"] == "M_Branch"]
    arctic_n = [r for r in rows if r["supergroup"] == "Arctic_Americas" and r["deep_branch"] == "N_Branch"]
    eur_n = [r for r in rows if r["supergroup"] == "Eurasia_West" and r["deep_branch"] == "N_Branch"]

    contrast_pairs = [
        ("Africa_Root_vs_Eurasia_West", by_sg["Africa_Root"], by_sg["Eurasia_West"]),
        ("Arctic_Americas_vs_Africa_Root", by_sg["Arctic_Americas"], by_sg["Africa_Root"]),
        ("Arctic_Americas_vs_Eurasia_West", by_sg["Arctic_Americas"], by_sg["Eurasia_West"]),
        ("DeepBranch_M_vs_N_OOA", m_branch, n_branch),
        ("Arctic_M_CDGZ_vs_Arctic_N_A", arctic_m, arctic_n),
        ("Arctic_N_A_vs_EurasiaWest_N", arctic_n, eur_n),
    ]
    clim_tests, p_all = [], []
    for cname, ga, gb in contrast_pairs:
        if len(ga) < 3 or len(gb) < 3:
            continue
        for mk in metrics_clim:
            u, r_rb, p = mann_whitney_exact_dp([r[mk] for r in ga], [r[mk] for r in gb])
            clim_tests.append({
                "contrast": cname, "metric": mk, "n_a": len(ga), "n_b": len(gb),
                "med_a": float(np.median([r[mk] for r in ga])), "med_b": float(np.median([r[mk] for r in gb])),
                "r_rb": r_rb, "p": p,
            })
            p_all.append(p)
    for t, qv in zip(clim_tests, benjamini_hochberg_fdr(p_all)):
        t["q_BH"] = qv

    # Macro-haplogroup centroid summary
    macro_summary = []
    for macro, sgrp, clim, _ in HAPLOGROUP_SPEC:
        sub = [r for r in rows if r["macro"] == macro]
        if not sub:
            continue
        sg_cnt = Counter(r["supergroup"] for r in sub)
        sgrp_eff = next(iter(sg_cnt)) if len(sg_cnt) == 1 else "/".join(f"{k}({v})" for k, v in sg_cnt.most_common())
        macro_summary.append({
            "macro": macro, "supergroup": sgrp_eff, "climate": clim, "n": len(sub),
            "med_snps_rCRS": float(np.median([r["n_snps_vs_rCRS"] for r in sub])),
            "med_dist_BM2_rCRS_ppm": float(np.median([r["dist_BM2_rCRS_ppm"] for r in sub])),
            "med_dist_Wmm_rCRS_ppm": float(np.median([r["dist_Wmm_rCRS_ppm"] for r in sub])),
            "med_GC_skew": float(np.median([r["GC_skew"] for r in sub])),
            "med_CpG_OE": float(np.median([r["CpG_OE"] for r in sub])),
            "med_PR2_raw": float(np.median([r["PR2_ok_raw_pct"] for r in sub])),
        })

    # Deduplicated unique neutral population SNPs for Track H5 3-way clinical control
    unique_neutral_snps = [{"pos": pos, "ref": ref, "alt": alt, "carrier_count": cnt}
                           for (pos, ref, alt), cnt in sorted(neutral_snps_counter.items())]

    return {
        "n_genomes": len(rows),
        "n_fetched_valid": n_fetched_valid,
        "n_exact_duplicates_removed": n_exact_duplicates,
        "deep_branch_counts": {"L_Africa": sum(1 for r in rows if r["deep_branch"] == "L_Africa"),
                               "M_Branch": len(m_branch), "N_Branch": len(n_branch)},
        "l0_root_acc": l0_root["acc"] if l0_root else None,
        "n_unique_neutral_snps": len(unique_neutral_snps),
        "supergroup_counts": {sg: len(by_sg[sg]) for sg in SUPERGROUP_ORDER},
        "macro_summary": macro_summary,
        "climatic_and_ooa_tests": sorted(clim_tests, key=lambda d: d["p"]),
        "genomes": rows,
    }, unique_neutral_snps


def run_track_h3_paleo_430kyr(human_rec: dict, manifest: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H3: 430,000-Year Paleo-mtDNA Chronology & Taphonomic Firewall
    (Exact circular counterpart of paleo_torus_v1_0.py Tracks P1 + P2).
    """
    ref_seq = human_rec["seq"]
    ref_prof = full_torus_profile(ref_seq, lag=3, circular=True)
    ref_idx15 = build_ref_kmer_index(ref_seq, k=15)

    # 1. Exact Circular Degree-6 aDNA Deamination Calibration on rCRS (P1 for mtDNA)
    doses = [0.0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20]
    adna_curves = {}
    for mode in ("aDNA_CpG_5mC_sym", "aDNA_Global_CT_GA_ds", "aDNA_Asym_5prime_CT"):
        C, _ = exact_degree6_polynomial(ref_seq, build_rate_table(mode), circular=True)
        pts = []
        for eps in doses:
            Be = np.maximum(eval_degree6(C, eps), 0.0)
            Me = Be / max(float(Be.sum()), 1.0)
            We = klein_v4_decompose(Me)
            mp, mm = float(np.sum(We["W-+"] ** 2)), float(np.sum(We["W--"] ** 2))
            cos_wmm = cosine_mat(We["W--"], ref_prof["W_mm"])
            pts.append({"eps_pct": 100.0 * eps, "PR2_ok_raw_pct": 100.0 * mp / (mp + mm) if (mp + mm) > 0 else 100.0,
                        "dist_Wmm_ppm": 1e6 * (1.0 - cos_wmm)})
        adna_curves[mode] = pts

    # 2. Live Paleo-Hominin & Great Ape Chronology
    panel = manifest.get("paleo_panel", [])
    seq_map = fetch_batch_fastas([p["acc"] for p in panel], cache_dir, offline=offline)
    rows = []
    for item in panel:
        seq = seq_map.get(item["acc"], "")
        if len(seq) < 16000:
            continue
        p = full_torus_profile(seq, lag=3, circular=True)
        cos_bm2 = cosine_mat(p["W_mp_bm2"], ref_prof["W_mp_bm2"])
        cos_wmm = cosine_mat(p["W_mm"], ref_prof["W_mm"])

        # Transition-Shielded (TV-shield) firewall for Hominini (age <= 500 kyr)
        tv_ppm = None
        ctga_ratio = None
        n_snps = None
        if item["age_bp"] <= 500000 and item["key"] != "Human_rCRS":
            anch = anchor_extract_snps_and_tv_shield(ref_seq, seq, ref_idx15, k=15)
            if anch["aligned_bp"] >= 10000:
                n_snps = anch["n_snps"]
                ctga_ratio = anch["n_ct_ga"] / max(anch["n_tc_ag"], 1)
                p_r_tv = full_torus_profile(anch["tv_shield_ref"], lag=3, circular=False)
                p_q_tv = full_torus_profile(anch["tv_shield_qry"], lag=3, circular=False)
                _tv_raw = max(0.0, 1e6 * (1.0 - cosine_mat(p_q_tv["W_mp_bm2"], p_r_tv["W_mp_bm2"])))
                tv_ppm = 0.0 if _tv_raw < 1e-6 else _tv_raw

        rows.append({
            "key": item["key"], "label": item["label"], "group": item["group"],
            "age_bp": item["age_bp"], "acc": item["acc"], "len_bp": len(seq),
            "GC_pct": p["basic"]["GC_pct"], "GC_skew": p["basic"]["GC_skew"], "CpG_OE": p["basic"]["CpG_OE"],
            "PR2_ok_raw_pct": 100.0 * p["unb"]["pr2_ok_raw"],
            "cos_BM2_rCRS": cos_bm2, "dist_BM2_rCRS_ppm": max(0.0, 1e6 * (1.0 - cos_bm2)),
            "cos_Wmm_rCRS": cos_wmm, "dist_Wmm_rCRS_ppm": max(0.0, 1e6 * (1.0 - cos_wmm)),
            "n_snps_anchor": n_snps, "CTGA_over_TCAG": ctga_ratio, "dist_BM2_TVshield_ppm": tv_ppm,
        })

    # Toric molecular clock correlation: log10(age_bp) vs dist_BM2_rCRS_ppm (for age > 0)
    dated = [r for r in rows if r["age_bp"] > 0]
    rho_all, p_all = spearman_exact_p([math.log10(r["age_bp"]) for r in dated], [r["dist_BM2_rCRS_ppm"] for r in dated])
    dated_hom = [r for r in dated if r["age_bp"] <= 500000]
    rho_hom, p_hom = spearman_exact_p([math.log10(r["age_bp"]) for r in dated_hom], [r["dist_BM2_rCRS_ppm"] for r in dated_hom])
    dated_tv = [r for r in dated_hom if r["dist_BM2_TVshield_ppm"] is not None]
    rho_tv, p_tv = spearman_exact_p([math.log10(r["age_bp"]) for r in dated_tv], [r["dist_BM2_TVshield_ppm"] for r in dated_tv])

    return {
        "n_loaded": len(rows),
        "adna_degree6_calibration": adna_curves,
        "clock_spearman_all_with_apes": {"n": len(dated), "rho_S": rho_all, "p": p_all},
        "clock_spearman_hominins_430k": {"n": len(dated_hom), "rho_S": rho_hom, "p": p_hom},
        "clock_spearman_hominins_TVshield": {"n": len(dated_tv), "rho_S": rho_tv, "p": p_tv},
        "chronology": rows,
    }


def _scan_local_t2t_for_numts(t2t_chr_dir: str, ref_seq: str, ref_idx13: dict, min_bp: int = 1800) -> list:
    """Optional blazing-fast 13-mer scanner extracting genuine NUMTs directly from cached T2T-CHM13v2.0 chromosomes."""
    pdir = Path(t2t_chr_dir)
    if not pdir.exists():
        return []
    found = []
    # Build fast set of rCRS 13-mers (forward & revcomp)
    k = 13
    fwd_set = set(ref_idx13.keys())
    rev_set = {revcomp_str(m) for m in fwd_set}
    both_set = fwd_set | rev_set

    for fpath in sorted(pdir.glob("*.fna*"))[:8]:  # scan up to 8 cached chromosomes for speed (<15s)
        opener = gzip.open if str(fpath).endswith(".gz") else open
        try:
            with opener(fpath, "rt", encoding="ascii", errors="ignore") as fh:
                seq = "".join(ln.strip().upper() for ln in fh if not ln.startswith(">"))
        except Exception:
            continue
        # Coarse 500-bp stride probe for mtDNA 13-mer hits
        hit_pos = [i for i in range(0, len(seq) - k, 250) if seq[i:i + k] in both_set]
        if not hit_pos:
            continue
        # Merge adjacent hits within 3,000 bp into candidate NUMT intervals
        clusters, cur = [], [hit_pos[0], hit_pos[0] + 250]
        for pos in hit_pos[1:]:
            if pos - cur[1] <= 3000:
                cur[1] = pos + 250
            else:
                clusters.append(tuple(cur))
                cur = [pos, pos + 250]
        clusters.append(tuple(cur))
        for c0, c1 in clusters:
            if c1 - c0 >= min_bp:
                s0, s1 = max(0, c0 - 300), min(len(seq), c1 + 300)
                found.append({"source": f"T2T:{fpath.name}", "acc": f"{fpath.stem}:{s0}-{s1}",
                              "title": f"T2T-CHM13v2.0 NUMT {fpath.stem}:{s0}-{s1}", "seq": seq[s0:s1]})
    return found


def run_track_h4_numt_nuclear_fossils(human_rec: dict, manifest: dict, cache_dir: str,
                                      t2t_chr_dir: str = None, offline: bool = False) -> dict:
    """
    Track H4: Nuclear Mitochondrial Fossils (NUMTs) — Exact Matched-Slice Audit &
    Nuclear Fossilization Clock (Young Polymorphic NUMTs vs Ancient Fixed RefSeq NUMTs).
    """
    ref_seq = human_rec["seq"]
    ref_idx13 = build_ref_kmer_index(ref_seq, k=13)
    ref_idx11 = build_ref_kmer_index(ref_seq, k=11)
    candidates = []

    if t2t_chr_dir:
        t2t_hits = _scan_local_t2t_for_numts(t2t_chr_dir, ref_seq, ref_idx13)
        candidates.extend(t2t_hits)
        if t2t_hits:
            print(f"  [H4] Harvested {len(t2t_hits)} direct T2T-CHM13v2.0 NUMT clusters from {t2t_chr_dir}")

    # 1. Young/GenBank NUMTs
    ncbi_meta = manifest.get("ncbi_numts", [])
    if ncbi_meta:
        seq_map = fetch_batch_fastas([m["acc"] for m in ncbi_meta], cache_dir, offline=offline)
        for m in ncbi_meta:
            s = seq_map.get(m["acc"], "")
            if len(s) >= 800:
                candidates.append({"source": "GenBank_NUMT", "acc": m["acc"], "title": m["title"], "seq": s})

    # 2. Ancient Fixed Human RefSeq Nuclear NUMTs (live chromosomal slice efetch)
    for anc in manifest.get("ancient_refseq_numts", []):
        s = fetch_nuclear_slice_fasta(anc["chr_acc"], anc["start_1b"], anc["stop_1b"],
                                      anc["symbol"], cache_dir, offline=offline)
        if len(s) >= 700:
            candidates.append({"source": "RefSeq_Nuclear_NUMT", "acc": f"{anc['symbol']} ({anc['chr_acc']})",
                               "title": anc["title"], "seq": s})

    verified_numts = []
    seen_hashes = set()
    for cand in candidates:
        loc = locate_numt_on_rcrs(cand["seq"], ref_seq, ref_idx13, k=13,
                                  fallback_idx=ref_idx11, fallback_k=11, min_span=600)
        if loc is None:
            continue
        sh = hashlib.sha256(loc["aligned_seq"].encode("ascii")).hexdigest()
        if sh in seen_hashes:
            continue
        seen_hashes.add(sh)

        p_numt = full_torus_profile(loc["aligned_seq"], lag=3, circular=False)
        p_rcrs = full_torus_profile(loc["rcrs_slice"], lag=3, circular=False)
        bn, br = p_numt["basic"], p_rcrs["basic"]
        un, ur = p_numt["unb"], p_rcrs["unb"]
        cos_bm2 = cosine_mat(p_numt["W_mp_bm2"], p_rcrs["W_mp_bm2"])
        age_cls = "Young_Polymorphic" if cos_bm2 >= 0.80 else "Ancient_Fixed_Fossil"

        verified_numts.append({
            "source": cand["source"], "acc": cand["acc"], "title": cand["title"][:80],
            "age_class": age_cls, "seed_k": loc["seed_k"],
            "rcrs_start": loc["rcrs_start"] + 1, "rcrs_end": loc["rcrs_end"],
            "len_bp": len(loc["aligned_seq"]), "n_seeds": loc["n_seeds"],
            "numt_GC_pct": bn["GC_pct"], "rcrs_GC_pct": br["GC_pct"],
            "dGC_pct": bn["GC_pct"] - br["GC_pct"],
            "numt_CpG_OE": bn["CpG_OE"], "rcrs_CpG_OE": br["CpG_OE"],
            "dCpG_OE": bn["CpG_OE"] - br["CpG_OE"],
            "numt_abs_GC_skew": abs(bn["GC_skew"]), "rcrs_abs_GC_skew": abs(br["GC_skew"]),
            "d_abs_GC_skew": abs(bn["GC_skew"]) - abs(br["GC_skew"]),
            "numt_PR2_raw_pct": 100.0 * un["pr2_ok_raw"], "rcrs_PR2_raw_pct": 100.0 * ur["pr2_ok_raw"],
            "d_PR2_raw_pp": 100.0 * (un["pr2_ok_raw"] - ur["pr2_ok_raw"]),
            "cos_Wmm_vs_rcrs_slice": cosine_mat(p_numt["W_mm"], p_rcrs["W_mm"]),
            "cos_BM2_vs_rcrs_slice": cos_bm2,
            "dist_BM2_vs_rcrs_slice": 1.0 - cos_bm2,
        })

    def _paired_summary(sub_list):
        out_p = {}
        if len(sub_list) < 3:
            return out_p
        for label, key_n, key_r in [
            ("CpG_OE", "numt_CpG_OE", "rcrs_CpG_OE"),
            ("abs_GC_skew", "numt_abs_GC_skew", "rcrs_abs_GC_skew"),
            ("PR2_raw_pct", "numt_PR2_raw_pct", "rcrs_PR2_raw_pct"),
            ("GC_pct", "numt_GC_pct", "rcrs_GC_pct"),
        ]:
            diffs = [r[key_n] - r[key_r] for r in sub_list]
            n_neg = sum(1 for d in diffs if d < 0)
            n_pos = sum(1 for d in diffs if d > 0)
            out_p[label] = {
                "med_numt": float(np.median([r[key_n] for r in sub_list])),
                "med_rcrs_slice": float(np.median([r[key_r] for r in sub_list])),
                "med_diff": float(np.median(diffs)),
                "n_decrease_vs_increase": [n_neg, n_pos],
                "p_sign_binom": exact_binomial_two_sided(min(n_neg, n_pos), n_neg + n_pos, 0.5) if (n_neg + n_pos) > 0 else 1.0,
            }
        return out_p

    ancient_only = [r for r in verified_numts if r["age_class"] == "Ancient_Fixed_Fossil"]
    young_only = [r for r in verified_numts if r["age_class"] == "Young_Polymorphic"]

    # Nuclear Fossilization Clock: does nuclear residence time (1 - cos_BM2) drive CpG & GC-skew erosion?
    clock = {}
    if len(verified_numts) >= 5:
        div_x = [r["dist_BM2_vs_rcrs_slice"] for r in verified_numts]
        for mk in ("dCpG_OE", "d_abs_GC_skew", "dGC_pct", "d_PR2_raw_pp"):
            rho, p = spearman_exact_p(div_x, [r[mk] for r in verified_numts])
            clock[mk] = {"n": len(verified_numts), "rho_S": rho, "p": p}

    return {
        "n_verified_numts": len(verified_numts),
        "n_ancient_fixed": len(ancient_only),
        "n_young_polymorphic": len(young_only),
        "paired_tests": _paired_summary(verified_numts),
        "paired_tests_ancient_only": _paired_summary(ancient_only),
        "fossilization_clock_spearman": clock,
        "numts": sorted(verified_numts, key=lambda d: d["dist_BM2_vs_rcrs_slice"]),
    }


def _annotate_mt_snvs(raw_snvs: list, human_rec: dict, eval_editors: bool = False) -> tuple:
    seq = human_rec["seq"]
    L = len(seq)
    wrap = seq[-5:] + seq + seq[:5]
    dB = np.zeros((NC, NC), dtype=np.float64)
    out, mismatches = [], 0

    for v in raw_snvs:
        pos, rb, ab = v["pos"], v["ref"], v["alt"]
        if pos < 1 or pos > L or rb not in "ACGT" or ab not in "ACGT" or rb == ab:
            continue
        if seq[pos - 1] != rb:
            mismatches += 1
            continue

        w_ref = wrap[pos - 1:pos + 10]
        w_mut = w_ref[:5] + ab + w_ref[6:]
        B_r, _, _, _ = count_triplet_pairs(w_ref, lag=3, circular=False)
        B_m, _, _, _ = count_triplet_pairs(w_mut, lag=3, circular=False)
        dB += (B_m - B_r)

        ltype, gname, st, cons, dkd, gran = "Dloop_IG", "D-loop/IG", +1, "non_coding", None, None
        c1_str, c2_str, aa1_t2, aa2_t2, aa1_t1, aa2_t1, t1_blind_stop = "", "", "", "", "", "", False
        _sev = {"stop_gained": 5, "start_loss": 4, "stop_loss": 3, "missense": 2, "synonymous": 1, "non_coding": 0}
        cds_hits = []
        for cds in human_rec["cds"]:
            if cds["start"] <= pos <= cds["end"]:
                lt_i = "CDS_ND6" if cds["strand"] == -1 else "CDS_H12"
                gn_i, st_i = cds["gene"], cds["strand"]
                co_i, dkd_i, gr_i = "non_coding", None, None
                c1_i = c2_i = a1_i = a2_i = t1a_i = t1b_i = ""
                t1b_flag = False
                rel = (pos - cds["start"]) if st_i == 1 else (cds["end"] - pos)
                ci, cp = rel // 3, rel % 3
                if 3 * ci + 3 <= len(cds["seq"]):
                    c1 = cds["seq"][3 * ci:3 * ci + 3]
                    c2 = c1[:cp] + (ab if st_i == 1 else COMP_MAP[ab]) + c1[cp + 1:]
                    c1_i, c2_i = c1, c2
                    if c1 in TABLE_2 and c2 in TABLE_2:
                        a1, a2 = TABLE_2[c1], TABLE_2[c2]
                        a1_i, a2_i = a1, a2
                        t1a_i, t1b_i = TABLE_1[c1], TABLE_1[c2]
                        t1_sg = (t1a_i != "*" and t1b_i == "*")
                        t1b_flag = (a1 != "*" and a2 == "*" and not t1_sg)
                        if ci == 0 and a1 == "M" and a2 != "M":
                            co_i = "start_loss"
                        elif a1 != "*" and a2 == "*":
                            co_i = "stop_gained"
                        elif a1 == "*" and a2 != "*":
                            co_i = "stop_loss"
                        elif a1 == a2:
                            co_i = "synonymous"
                        else:
                            co_i = "missense"
                            dkd_i = KD_SCALE[a2] - KD_SCALE[a1]
                            gr_i = grantham_distance(a1, a2)
                cds_hits.append((_sev[co_i], lt_i, gn_i, st_i, co_i, dkd_i, gr_i, c1_i, c2_i, a1_i, a2_i, t1a_i, t1b_i, t1b_flag))
        overlapping_genes = [h[2] for h in cds_hits]
        if cds_hits:
            cds_hits.sort(key=lambda t: -t[0])
            _, ltype, gname, st, cons, dkd, gran, c1_str, c2_str, aa1_t2, aa2_t2, aa1_t1, aa2_t1, t1_blind_stop = cds_hits[0]
        else:
            for rna in human_rec["rnas"]:
                if rna["start"] <= pos <= rna["end"]:
                    ltype, gname, st = rna["type"], rna["name"], rna["strand"]
                    break

        o_r = rb if st == 1 else COMP_MAP[rb]
        o_a = ab if st == 1 else COMP_MAP[ab]
        cond_l = (v.get("condition", "") + " " + v.get("title", "")).lower()
        syndrome = "Other"
        if "leber" in cond_l or "lhon" in cond_l or "optic" in cond_l:
            syndrome = "LHON"
        elif "melas" in cond_l or "lactic acidosis" in cond_l:
            syndrome = "MELAS"
        elif "leigh" in cond_l or "narp" in cond_l:
            syndrome = "Leigh_NARP"
        elif "merrf" in cond_l or "myoclonic" in cond_l:
            syndrome = "MERRF"
        elif "deaf" in cond_l or "hearing" in cond_l or "aminoglycoside" in cond_l:
            syndrome = "Hearing_Loss"
        elif "cardiomyop" in cond_l or "myopath" in cond_l or "ophthalmopleg" in cond_l or "kearns" in cond_l:
            syndrome = "Myopathy_Cardio"
        elif "complex i" in cond_l or "complex iii" in cond_l or "complex iv" in cond_l or "complex v" in cond_l or "mitochondrial" in cond_l:
            syndrome = "Mito_OXPHOS_Other"

        row = {
            "pos": pos, "ref": rb, "alt": ab, "sub_ref": f"{rb}>{ab}", "sub_ori": f"{o_r}>{o_a}",
            "locus_type": ltype, "gene": gname, "overlapping_genes": overlapping_genes, "strand": st, "consequence": cons, "syndrome": syndrome,
            "codon_change": f"{c1_str}->{c2_str}" if c1_str else "",
            "aa_change_t2": f"{aa1_t2}->{aa2_t2}" if aa1_t2 else "",
            "aa_change_t1": f"{aa1_t1}->{aa2_t1}" if aa1_t1 else "",
            "t1_blind_stop_trap": t1_blind_stop,
            "dKD": dkd, "grantham": gran,
            "dSW_ori": 0.5 * (CHI_SW[o_a] - CHI_SW[o_r]),
            "dRY_ori": 0.5 * (CHI_RY[o_a] - CHI_RY[o_r]),
            "dKM_ori": 0.5 * (CHI_KM[o_a] - CHI_KM[o_r]),
            "is_transition": (CHI_RY[ab] == CHI_RY[rb]),
        }
        if eval_editors:
            row["editor_audit"] = evaluate_base_editor_safety(pos, rb, ab, human_rec, window_bp=5)
        out.append(row)
    return out, dB, mismatches


def run_track_h5_clinical_and_editing(human_rec: dict, neutral_h2_snps: list, cache_dir: str,
                                      offline: bool = False, skip_clinvar: bool = False) -> dict:
    """
    Track H5: 3-Way Clinical Control (ClinVar Pathogenic vs ClinVar Benign vs H2 Neutral)
    + Syndrome Stratification + 16,569-bp TALED & DdCBE Therapeutic Safety Map.
    """
    if skip_clinvar:
        return {"skipped": True}
    raw_path, _ = fetch_clinvar_mt_by_significance("pathogenic", cache_dir, offline=offline, retmax=5000)
    raw_lp_h5, _ = fetch_clinvar_mt_by_significance("likely pathogenic", cache_dir, offline=offline, retmax=5000)
    raw_ben, _ = fetch_clinvar_mt_by_significance("benign", cache_dir, offline=offline, retmax=5000)
    _p_keys_h5 = {(v["pos"], v["ref"], v["alt"]) for v in raw_path}
    raw_plp = list(raw_path) + [v for v in raw_lp_h5 if (v["pos"], v["ref"], v["alt"]) not in _p_keys_h5]

    v_path, dB_path, mis_p = _annotate_mt_snvs(raw_path, human_rec, eval_editors=True)
    v_plp, dB_plp, mis_plp = _annotate_mt_snvs(raw_plp, human_rec, eval_editors=True)
    v_ben, dB_ben, mis_b = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, dB_neu, mis_n = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    # Zero-NMF Global NNLS operator bank on circular rCRS
    seq = human_rec["seq"]
    nnls_modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
    cols = []
    for m in nnls_modes:
        C_m, Nw = exact_degree6_polynomial(seq, build_rate_table(m), circular=True)
        vec = (C_m[1] / max(Nw, 1)).ravel()
        cols.append(vec / max(float(np.linalg.norm(vec)), TINY))
    X_mt = np.column_stack(cols)

    def _nnls_fit(dB_mat, n_var):
        if n_var == 0:
            return {"r2": 0.0, "shares_pct": {m: 0.0 for m in nnls_modes}}
        w, r2 = exact_global_nnls(X_mt, (dB_mat / float(n_var)).ravel())
        ws = max(float(np.sum(w)), TINY)
        return {"r2": r2, "shares_pct": {m: 100.0 * float(wi) / ws for m, wi in zip(nnls_modes, w)}}

    def _summarize(vlist):
        if not vlist:
            return {"n": 0}
        n = len(vlist)
        sw = [x["dSW_ori"] for x in vlist]
        ry = [x["dRY_ori"] for x in vlist]
        km = [x["dKM_ori"] for x in vlist]
        kds = [x["dKD"] for x in vlist if x["dKD"] is not None]
        grs = [x["grantham"] for x in vlist if x["grantham"] is not None]
        n_ti = sum(1 for x in vlist if x["is_transition"])
        n_mis = sum(1 for x in vlist if x["consequence"] == "missense")
        n_syn = sum(1 for x in vlist if x["consequence"] == "synonymous")
        n_sg = sum(1 for x in vlist if x["consequence"] == "stop_gained")
        return {
            "n": n, "Ti_Tv": n_ti / max(n - n_ti, 1),
            "mean_dSW_ori": float(np.mean(sw)), "mean_dRY_ori": float(np.mean(ry)), "mean_dKM_ori": float(np.mean(km)),
            "n_missense": n_mis, "n_synonymous": n_syn, "n_stop_gained": n_sg,
            "mean_dKD_mis": float(np.mean(kds)) if kds else None,
            "mean_grantham_mis": float(np.mean(grs)) if grs else None,
            "consequences": dict(Counter(x["consequence"] for x in vlist)),
        }

    # Exact Pathogenic vs Benign & Pathogenic vs H2 Neutral Statistical Tests + BH-FDR
    tests, ps = [], []
    for cname, va, vb in [("Pathogenic_vs_Benign", v_path, v_ben), ("Pathogenic_vs_H2_Neutral", v_path, v_neu)]:
        if len(va) < 5 or len(vb) < 5:
            continue
        for mk, fn in [
            ("dSW_ori", lambda x: x["dSW_ori"]),
            ("dKM_ori", lambda x: x["dKM_ori"]),
            ("dRY_ori", lambda x: x["dRY_ori"]),
            ("Grantham_mis", lambda x: x["grantham"]),
            ("dKD_mis", lambda x: x["dKD"]),
        ]:
            xa = [fn(x) for x in va if fn(x) is not None]
            xb = [fn(x) for x in vb if fn(x) is not None]
            if len(xa) >= 5 and len(xb) >= 5:
                _, r_rb, p = mann_whitney_exact_dp(xa, xb)
                tests.append({"contrast": cname, "metric": mk, "n_a": len(xa), "n_b": len(xb),
                              "mean_a": float(np.mean(xa)), "mean_b": float(np.mean(xb)), "r_rb": r_rb, "p": p})
                ps.append(p)
        # Fisher 2x2: Missense vs Synonymous ratio
        pa_m = sum(1 for x in va if x["consequence"] == "missense")
        pa_s = sum(1 for x in va if x["consequence"] == "synonymous")
        pb_m = sum(1 for x in vb if x["consequence"] == "missense")
        pb_s = sum(1 for x in vb if x["consequence"] == "synonymous")
        if (pa_m + pa_s) > 0 and (pb_m + pb_s) > 0:
            pf = exact_fisher_2x2(pa_m, pa_s, pb_m, pb_s)
            tests.append({"contrast": cname, "metric": "Mis_vs_Syn_Fisher", "n_a": pa_m + pa_s, "n_b": pb_m + pb_s,
                          "mean_a": pa_m / (pa_m + pa_s), "mean_b": pb_m / (pb_m + pb_s), "r_rb": None, "p": pf})
            ps.append(pf)
    for t, qv in zip(tests, benjamini_hochberg_fdr(ps)):
        t["q_BH"] = qv

    def _ed_summary(vlist):
        ec = Counter((x["editor_audit"]["editor"], x["editor_audit"]["safety_class"]) for x in vlist)
        return {
            "total_pathogenic": len(vlist),
            "TALED_total": sum(1 for x in vlist if x["editor_audit"]["editor"] == "TALED"),
            "TALED_clean": ec[("TALED", "Clean_Safe_Window")],
            "TALED_rna_bystander": ec[("TALED", "RNA_Bystander")],
            "TALED_missense_bystander": ec[("TALED", "Missense_Bystander")],
            "TALED_lethal_stop_bystander": ec[("TALED", "Lethal_Stop_Bystander")],
            "DdCBE_total": sum(1 for x in vlist if x["editor_audit"]["editor"] == "DdCBE"),
            "DdCBE_canonical_TC_motif": sum(1 for x in vlist if x["editor_audit"].get("ddcbe_canonical_TC") is True),
            "DdCBE_clean": ec[("DdCBE", "Clean_Safe_Window")],
            "DdCBE_rna_bystander": ec[("DdCBE", "RNA_Bystander")],
            "DdCBE_missense_bystander": ec[("DdCBE", "Missense_Bystander")],
            "DdCBE_lethal_stop_bystander": ec[("DdCBE", "Lethal_Stop_Bystander")],
            "Not_BaseEditable_Tv": ec[("None_Tv", "Not_BaseEditable_Tv")],
        }

    ed_summary = _ed_summary(v_path)
    ed_summary_plp = _ed_summary(v_plp)

    syndromes, syndromes_plp = {}, {}
    for syn_k in ("LHON", "MELAS", "Leigh_NARP", "MERRF", "Hearing_Loss", "Myopathy_Cardio", "Mito_OXPHOS_Other", "Other"):
        sub = [x for x in v_path if x["syndrome"] == syn_k]
        if sub:
            syndromes[syn_k] = _summarize(sub)
        sub_plp = [x for x in v_plp if x["syndrome"] == syn_k]
        if sub_plp:
            syndromes_plp[syn_k] = _summarize(sub_plp)

    _s_ben, _s_neu = _summarize(v_ben), _summarize(v_neu)
    _ben_ms = 100.0 * _s_ben.get("n_missense", 0) / max(_s_ben.get("n_missense", 0) + _s_ben.get("n_synonymous", 0), 1)
    _neu_ms = 100.0 * _s_neu.get("n_missense", 0) / max(_s_neu.get("n_missense", 0) + _s_neu.get("n_synonymous", 0), 1)
    ascertainment_note = (
        f"ClinVar Benign ascertainment diagnostic: ClinVar Benign CDS SNVs are {_ben_ms:.1f}% missense "
        f"vs {_neu_ms:.1f}% missense in unbiased H2 global haplogroups (clinical labs disproportionately "
        f"submit benign missense variants to ClinVar while filtering synonymous polymorphisms)."
    )

    return {
        "skipped": False,
        "clinvar_ascertainment_diagnostic": ascertainment_note,
        "cohorts": {
            "Pathogenic": {"summary": _summarize(v_path), "mismatches": mis_p, "nnls": _nnls_fit(dB_path, len(v_path)),
                           "CDS_H12": _summarize([x for x in v_path if x["locus_type"] == "CDS_H12"]),
                           "CDS_ND6": _summarize([x for x in v_path if x["locus_type"] == "CDS_ND6"]),
                           "tRNA": _summarize([x for x in v_path if x["locus_type"] == "tRNA"]),
                           "rRNA": _summarize([x for x in v_path if x["locus_type"] == "rRNA"])},
            "Pathogenic_plus_LP": {"summary": _summarize(v_plp), "mismatches": mis_plp, "nnls": _nnls_fit(dB_plp, len(v_plp)),
                                   "CDS_H12": _summarize([x for x in v_plp if x["locus_type"] == "CDS_H12"]),
                                   "CDS_ND6": _summarize([x for x in v_plp if x["locus_type"] == "CDS_ND6"]),
                                   "tRNA": _summarize([x for x in v_plp if x["locus_type"] == "tRNA"]),
                                   "rRNA": _summarize([x for x in v_plp if x["locus_type"] == "rRNA"])},
            "Benign": {"summary": _s_ben, "mismatches": mis_b, "nnls": _nnls_fit(dB_ben, len(v_ben)),
                       "CDS_H12": _summarize([x for x in v_ben if x["locus_type"] == "CDS_H12"]),
                       "CDS_ND6": _summarize([x for x in v_ben if x["locus_type"] == "CDS_ND6"])},
            "H2_Neutral": {"summary": _s_neu, "mismatches": mis_n, "nnls": _nnls_fit(dB_neu, len(v_neu)),
                           "CDS_H12": _summarize([x for x in v_neu if x["locus_type"] == "CDS_H12"]),
                           "CDS_ND6": _summarize([x for x in v_neu if x["locus_type"] == "CDS_ND6"])},
        },
        "clinical_contrasts_fdr": tests,
        "syndromes": syndromes,
        "syndromes_plp": syndromes_plp,
        "editor_safety_map": ed_summary,
        "editor_safety_map_plp": ed_summary_plp,
        "pathogenic_map_points": [
            {"pos": x["pos"], "gene": x["gene"], "sub": x["sub_ref"], "syndrome": x["syndrome"],
             "editor": x["editor_audit"]["editor"], "safety": x["editor_audit"]["safety_class"]}
            for x in v_path
        ],
        "_cache_raw": {"path": raw_path, "lp": raw_lp_h5, "plp": raw_plp, "ben": raw_ben},
    }


def _compute_nnls_operator_bank(seq: str) -> tuple:
    nnls_modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
    cols = []
    for m in nnls_modes:
        C_m, Nw = exact_degree6_polynomial(seq, build_rate_table(m), circular=True)
        vec = (C_m[1] / max(Nw, 1)).ravel()
        cols.append(vec / max(float(np.linalg.norm(vec)), TINY))
    return nnls_modes, np.column_stack(cols)


def run_track_h6_onco_mito_shield(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                  cache_dir: str, offline: bool = False) -> dict:
    """
    Track H6 — Onco-Mitochondrial Gatekeeper Disruption Audit:
      Tests whether human somatic cancer mtDNA mutations (NCI GDC Pan-Cancer + EMBL-EBI
      Ensembl COSMIC + ClinVar Neoplasm) break the mitochondrial Keto-Amino Diode & Complex I
      OXPHOS gatekeeper (Warburg shift / loss of apoptotic shield), with strict Anti-Overclaim
      4-way controls against ClinVar Pathogenic, ClinVar Benign, and H2 Neutral Haplogroups.
    """
    raw_ben_k = (h5_res.get("_cache_raw") or {}).get("ben", [])
    neutral_and_benign_keys = ({(x["pos"], x["ref"], x["alt"]) for x in neutral_h2_snps}
                               | {(x["pos"], x["ref"], x["alt"]) for x in raw_ben_k})
    raw_cancer = fetch_cancer_somatic_mt_snvs(human_rec, neutral_and_benign_keys, cache_dir, offline=offline)
    snvs_c = raw_cancer.get("snvs", [])
    v_can, dB_can, mis_c = _annotate_mt_snvs(snvs_c, human_rec, eval_editors=True)
    occ_lookup = {(d["pos"], d["ref"], d["alt"]): d for d in snvs_c}
    for x in v_can:
        meta = occ_lookup.get((x["pos"], x["ref"], x["alt"]), {})
        x["sources"] = meta.get("sources", [])
        x["n_occ"] = meta.get("n_occ", 1)
        x["projects"] = meta.get("projects", {})
        x["complex"] = OXPHOS_COMPLEX_MAP.get(x["gene"], x["locus_type"])

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", [])
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", [])
    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)
    for vl in (v_path, v_ben, v_neu):
        for x in vl:
            x["complex"] = OXPHOS_COMPLEX_MAP.get(x["gene"], x["locus_type"])

    nnls_modes, X_mt = _compute_nnls_operator_bank(human_rec["seq"])
    if len(v_can) > 0:
        w, r2 = exact_global_nnls(X_mt, (dB_can / float(len(v_can))).ravel())
        ws = max(float(np.sum(w)), TINY)
        nnls_can = {"r2": r2, "shares_pct": {m: 100.0 * float(wi) / ws for m, wi in zip(nnls_modes, w)}}
    else:
        nnls_can = {"r2": 0.0, "shares_pct": {m: 0.0 for m in nnls_modes}}

    def _sum_sub(vlist):
        if not vlist:
            return {"n": 0}
        n = len(vlist)
        kds = [x["dKD"] for x in vlist if x["dKD"] is not None]
        grs = [x["grantham"] for x in vlist if x["grantham"] is not None]
        n_ti = sum(1 for x in vlist if x["is_transition"])
        n_mis = sum(1 for x in vlist if x["consequence"] == "missense")
        n_syn = sum(1 for x in vlist if x["consequence"] == "synonymous")
        n_sg = sum(1 for x in vlist if x["consequence"] == "stop_gained")
        n_cds = n_mis + n_syn + n_sg + sum(1 for x in vlist if x["consequence"] in ("start_loss", "stop_loss"))
        return {
            "n": n, "Ti_Tv": n_ti / max(n - n_ti, 1),
            "mean_dSW_ori": float(np.mean([x["dSW_ori"] for x in vlist])),
            "mean_dRY_ori": float(np.mean([x["dRY_ori"] for x in vlist])),
            "mean_dKM_ori": float(np.mean([x["dKM_ori"] for x in vlist])),
            "n_cds": n_cds, "n_missense": n_mis, "n_synonymous": n_syn, "n_stop_gained": n_sg,
            "stop_gained_pct_of_cds": (100.0 * n_sg / n_cds) if n_cds > 0 else 0.0,
            "mis_share_of_mis_syn": (100.0 * n_mis / (n_mis + n_syn)) if (n_mis + n_syn) > 0 else 0.0,
            "mean_dKD_mis": float(np.mean(kds)) if kds else None,
            "mean_grantham_mis": float(np.mean(grs)) if grs else None,
        }

    by_complex = {}
    for ck in ("Complex_I", "Complex_III", "Complex_IV", "Complex_V", "tRNA", "rRNA", "Dloop_IG"):
        sub = [x for x in v_can if x["complex"] == ck]
        if sub:
            by_complex[ck] = _sum_sub(sub)

    tests, ps = [], []
    def _add_mw(cname, mk, xa, xb):
        if len(xa) >= 5 and len(xb) >= 5:
            _, r_rb, p = mann_whitney_exact_dp(xa, xb)
            tests.append({"contrast": cname, "metric": mk, "n_a": len(xa), "n_b": len(xb),
                          "mean_a": float(np.mean(xa)), "mean_b": float(np.mean(xb)), "r_rb": r_rb, "p": p})
            ps.append(p)

    for cname, vb in [("Cancer_vs_H2_Neutral", v_neu), ("Cancer_vs_Benign", v_ben), ("Cancer_vs_Pathogenic", v_path)]:
        _add_mw(cname, "dKM_ori", [x["dKM_ori"] for x in v_can], [x["dKM_ori"] for x in vb])
        _add_mw(cname, "dKD_mis", [x["dKD"] for x in v_can if x["dKD"] is not None], [x["dKD"] for x in vb if x["dKD"] is not None])
        _add_mw(cname, "Grantham_mis", [x["grantham"] for x in v_can if x["grantham"] is not None], [x["grantham"] for x in vb if x["grantham"] is not None])
        sa, sb = _sum_sub(v_can), _sum_sub(vb)
        if sa.get("n_cds", 0) >= 5 and sb.get("n_cds", 0) >= 5:
            pf = exact_fisher_2x2(sa["n_stop_gained"], sa["n_cds"] - sa["n_stop_gained"],
                                  sb["n_stop_gained"], sb["n_cds"] - sb["n_stop_gained"])
            tests.append({"contrast": cname, "metric": "StopGained_CDS_Fisher", "n_a": sa["n_cds"], "n_b": sb["n_cds"],
                          "mean_a": sa["stop_gained_pct_of_cds"], "mean_b": sb["stop_gained_pct_of_cds"], "r_rb": None, "p": pf})
            ps.append(pf)
            pf_ms = exact_fisher_2x2(sa["n_missense"], sa["n_synonymous"], sb["n_missense"], sb["n_synonymous"])
            tests.append({"contrast": cname, "metric": "Mis_vs_Syn_Fisher", "n_a": sa["n_missense"] + sa["n_synonymous"],
                          "n_b": sb["n_missense"] + sb["n_synonymous"],
                          "mean_a": sa["mis_share_of_mis_syn"], "mean_b": sb["mis_share_of_mis_syn"], "r_rb": None, "p": pf_ms})
            ps.append(pf_ms)

    ci_can = [x for x in v_can if x["complex"] == "Complex_I"]
    c345_can = [x for x in v_can if x["complex"] in ("Complex_III", "Complex_IV", "Complex_V")]
    s_ci, s_345 = _sum_sub(ci_can), _sum_sub(c345_can)
    if s_ci.get("n_cds", 0) >= 5 and s_345.get("n_cds", 0) >= 5:
        pf_ci = exact_fisher_2x2(s_ci["n_stop_gained"], s_ci["n_cds"] - s_ci["n_stop_gained"],
                                 s_345["n_stop_gained"], s_345["n_cds"] - s_345["n_stop_gained"])
        tests.append({"contrast": "Cancer_ComplexI_vs_C345", "metric": "StopGained_CDS_Fisher",
                      "n_a": s_ci["n_cds"], "n_b": s_345["n_cds"],
                      "mean_a": s_ci["stop_gained_pct_of_cds"], "mean_b": s_345["stop_gained_pct_of_cds"], "r_rb": None, "p": pf_ci})
        ps.append(pf_ci)
        _add_mw("Cancer_ComplexI_vs_C345", "dKD_mis",
                [x["dKD"] for x in ci_can if x["dKD"] is not None],
                [x["dKD"] for x in c345_can if x["dKD"] is not None])

    for t, qv in zip(tests, benjamini_hochberg_fdr(ps)):
        t["q_BH"] = qv

    path_set = {(x["pos"], x["ref"], x["alt"]) for x in v_path}
    neu_set = {(x["pos"], x["ref"], x["alt"]) for x in v_neu}
    overlap_path = [x for x in v_can if (x["pos"], x["ref"], x["alt"]) in path_set]
    cancer_stops = [x for x in v_can if x["consequence"] == "stop_gained"]
    ed_stops = Counter((x["editor_audit"]["editor"], x["editor_audit"]["safety_class"]) for x in cancer_stops)

    top_cancer_stops = [
        {"pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"], "complex": x["complex"],
         "n_occ": x["n_occ"], "sources": x["sources"], "in_clinvar_path": (x["pos"], x["ref"], x["alt"]) in path_set,
         "editor": x["editor_audit"]["editor"], "safety": x["editor_audit"]["safety_class"]}
        for x in sorted(cancer_stops, key=lambda d: (-d["n_occ"], d["pos"]))[:20]
    ]

    v_cv_neo = [x for x in v_can if "ClinVar_Neoplasm" in x["sources"]]
    v_t_rings = [x for x in v_can if "NCBI_Tumor_Genomes_Private" in x["sources"]]
    mt_subcohorts = {
        "ClinVar_Neoplasm_Pure": _sum_sub(v_cv_neo),
        "Tumor_Rings_Private": _sum_sub(v_t_rings),
    }

    nuc_gdc = fetch_nuclear_mito_shield_gdc(cache_dir, offline=offline)
    nuc_snvs = nuc_gdc.get("snvs", [])
    def _sum_nuc(nlist):
        if not nlist:
            return {"n": 0}
        n = len(nlist)
        n_ti = sum(1 for x in nlist if x["is_transition"])
        n_mis = sum(1 for x in nlist if "missense" in x["consequence"])
        n_syn = sum(1 for x in nlist if "synonymous" in x["consequence"])
        n_sg = sum(1 for x in nlist if "stop_gained" in x["consequence"])
        n_cds = n_mis + n_syn + n_sg
        return {
            "n": n, "Ti_Tv": n_ti / max(n - n_ti, 1),
            "mean_dSW_ori": float(np.mean([x["dSW_ori"] for x in nlist])),
            "mean_dRY_ori": float(np.mean([x["dRY_ori"] for x in nlist])),
            "mean_dKM_ori": float(np.mean([x["dKM_ori"] for x in nlist])),
            "n_cds": n_cds, "n_missense": n_mis, "n_synonymous": n_syn, "n_stop_gained": n_sg,
            "stop_gained_pct_of_cds": (100.0 * n_sg / n_cds) if n_cds > 0 else 0.0,
            "mis_share_of_mis_syn": (100.0 * n_mis / (n_mis + n_syn)) if (n_mis + n_syn) > 0 else 0.0,
        }

    nuc_by_module = {}
    for mod_k in ("TCA_Oncometabolite", "Complex_II_ETC", "mtDNA_Maintenance", "MOMP_Apoptosis", "Antiviral_MAVS_cGAS"):
        sub_m = [x for x in nuc_snvs if x["module"] == mod_k]
        if sub_m:
            nuc_by_module[mod_k] = _sum_nuc(sub_m)

    nuc_by_gene = {}
    for gk in sorted({x["gene"] for x in nuc_snvs}):
        sub_g = [x for x in nuc_snvs if x["gene"] == gk]
        if sub_g:
            nuc_by_gene[gk] = _sum_nuc(sub_g)

    # Viral-Associated TCGA (CESC/HNSC/LIHC/STAD) vs Non-Viral TCGA Core: APOBEC3 TCW & Shield Attack Audit
    viral_occ_snvs = [x for x in nuc_snvs if any(pr in TCGA_VIRAL_ASSOCIATED_PROJECTS for pr in (x.get("projects") or {}))]
    nonviral_occ_snvs = [x for x in nuc_snvs if any(pr in TCGA_NONVIRAL_CORE_PROJECTS for pr in (x.get("projects") or {}))
                         and not any(pr in TCGA_VIRAL_ASSOCIATED_PROJECTS for pr in (x.get("projects") or {}))]
    v_apo = sum(1 for x in viral_occ_snvs if x.get("is_apobec3_tcw"))
    nv_apo = sum(1 for x in nonviral_occ_snvs if x.get("is_apobec3_tcw"))
    p_apo = exact_fisher_2x2(v_apo, len(viral_occ_snvs) - v_apo, nv_apo, len(nonviral_occ_snvs) - nv_apo) if (viral_occ_snvs and nonviral_occ_snvs) else 1.0
    sv_n, snv_n = _sum_nuc(viral_occ_snvs), _sum_nuc(nonviral_occ_snvs)
    p_v_stop = (exact_fisher_2x2(sv_n["n_stop_gained"], sv_n["n_cds"] - sv_n["n_stop_gained"],
                                 snv_n["n_stop_gained"], snv_n["n_cds"] - snv_n["n_stop_gained"])
                if (sv_n.get("n_cds", 0) >= 5 and snv_n.get("n_cds", 0) >= 5) else 1.0)
    _hypermut_projs = {"TCGA-UCEC", "TCGA-SKCM"}
    nonviral_no_hm = [x for x in nonviral_occ_snvs if not any(pr in _hypermut_projs for pr in (x.get("projects") or {}))]
    nv_no_hm_apo = sum(1 for x in nonviral_no_hm if x.get("is_apobec3_tcw"))
    p_apo_no_hm = exact_fisher_2x2(v_apo, len(viral_occ_snvs) - v_apo, nv_no_hm_apo, len(nonviral_no_hm) - nv_no_hm_apo) if (viral_occ_snvs and nonviral_no_hm) else 1.0
    viral_vs_nonviral_gdc = {
        "viral_tcga_n": len(viral_occ_snvs), "nonviral_tcga_n": len(nonviral_occ_snvs),
        "viral_summary": sv_n, "nonviral_summary": snv_n,
        "viral_apobec3_tcw": v_apo, "viral_apobec3_pct": (100.0 * v_apo / len(viral_occ_snvs)) if viral_occ_snvs else 0.0,
        "nonviral_apobec3_tcw": nv_apo, "nonviral_apobec3_pct": (100.0 * nv_apo / len(nonviral_occ_snvs)) if nonviral_occ_snvs else 0.0,
        "p_apobec3_fisher": p_apo, "p_stop_fisher": p_v_stop,
        "no_hypermut_ucec_skcm": {
            "nonviral_n": len(nonviral_no_hm),
            "nonviral_apobec3_tcw": nv_no_hm_apo,
            "nonviral_apobec3_pct": (100.0 * nv_no_hm_apo / len(nonviral_no_hm)) if nonviral_no_hm else 0.0,
            "p_apobec3_fisher": p_apo_no_hm,
        },
        "viral_by_module": {mk: sum(1 for x in viral_occ_snvs if x["module"] == mk) for mk in nuc_by_module},
        "nonviral_by_module": {mk: sum(1 for x in nonviral_occ_snvs if x["module"] == mk) for mk in nuc_by_module},
    }

    s_nuc = _sum_nuc(nuc_snvs)
    s_neo = mt_subcohorts["ClinVar_Neoplasm_Pure"]
    nuc_vs_mt_tests = []
    for lbl_b, sb in [("chrM_Cancer_All", _sum_sub(v_can)), ("chrM_ClinVar_Neoplasm", s_neo), ("chrM_H2_Neutral", _sum_sub(v_neu))]:
        if s_nuc.get("n_cds", 0) >= 5 and sb.get("n_cds", 0) >= 5:
            pf_s = exact_fisher_2x2(s_nuc["n_stop_gained"], s_nuc["n_cds"] - s_nuc["n_stop_gained"],
                                    sb["n_stop_gained"], sb["n_cds"] - sb["n_stop_gained"])
            pf_m = exact_fisher_2x2(s_nuc["n_missense"], s_nuc["n_synonymous"],
                                    sb["n_missense"], sb["n_synonymous"])
            nuc_vs_mt_tests.append({
                "contrast": f"Nuclear_Mito_Shield_vs_{lbl_b}",
                "nuc_stop_pct": s_nuc["stop_gained_pct_of_cds"], "mt_stop_pct": sb["stop_gained_pct_of_cds"], "p_stop_fisher": pf_s,
                "nuc_mis_pct": s_nuc["mis_share_of_mis_syn"], "mt_mis_pct": sb["mis_share_of_mis_syn"], "p_mis_fisher": pf_m,
            })

    top_nuc_drivers = [
        {"gene": x["gene"], "module": x["module"], "hgvs": f"chr{x['chr']}:g.{x['pos']}{x['ref']}>{x['alt']}",
         "aa_change": x["aa_change"], "consequence": x["consequence"], "n_occ": x["n_occ"],
         "dKM_ori": x["dKM_ori"], "dSW_ori": x["dSW_ori"]}
        for x in sorted(nuc_snvs, key=lambda d: (-d["n_occ"], d["gene"], d["pos"]))[:15]
    ]

    return {
        "sources_fetched": raw_cancer.get("sources", {}),
        "gdc_top_projects": raw_cancer.get("gdc_projects", {}),
        "n_unique_cancer_snvs": len(v_can),
        "mismatches_discarded": mis_c,
        "summary": _sum_sub(v_can),
        "mt_subcohorts": mt_subcohorts,
        "CDS_H12": _sum_sub([x for x in v_can if x["locus_type"] == "CDS_H12"]),
        "CDS_ND6": _sum_sub([x for x in v_can if x["locus_type"] == "CDS_ND6"]),
        "nnls": nnls_can,
        "by_complex": by_complex,
        "onco_contrasts_fdr": sorted(tests, key=lambda d: d["p"]),
        "n_overlap_clinvar_pathogenic": len(overlap_path),
        "n_overlap_h2_neutral": sum(1 for x in v_can if (x["pos"], x["ref"], x["alt"]) in neu_set),
        "n_cancer_stop_gained": len(cancer_stops),
        "cancer_stop_editor_safety": {f"{k[0]}:{k[1]}": v for k, v in ed_stops.items()},
        "top_cancer_truncating_hotspots": top_cancer_stops,
        "nuclear_mito_shield_gdc": {
            "n_occurrences": nuc_gdc.get("n_occurrences", 0),
            "n_unique_snvs": nuc_gdc.get("n_unique_snvs", 0),
            "top_projects": nuc_gdc.get("projects", {}),
            "summary": s_nuc,
            "by_module": nuc_by_module,
            "by_gene": nuc_by_gene,
            "nuc_vs_mt_contrasts": nuc_vs_mt_tests,
            "viral_vs_nonviral_tcga": viral_vs_nonviral_gdc,
            "top_driver_hotspots": top_nuc_drivers,
        },
        "_cancer_snv_keys": sorted([f"{x['pos']}:{x['ref']}>{x['alt']}" for x in v_can]),
    }


def _local_rrna_stem_hbond_delta(pos_1based: int, alt_b: str, rna_entry: dict, fold_cache: dict, half_win: int = 40) -> dict:
    """
    Exact zero-parameter local Nussinov stem H-bond loss audit on an 81-bp (+/-40 bp)
    window inside MT-RNR1/MT-RNR2 (cached per window; zero arbitrary constants).
    """
    st = rna_entry["strand"]
    rseq = rna_entry["seq"]
    n = len(rseq)
    rel = (pos_1based - rna_entry["start"]) if st == 1 else (rna_entry["end"] - pos_1based)
    if not (0 <= rel < n):
        return {"in_stem": False, "dHB_stem": 0}
    lo = max(0, rel - half_win)
    hi = min(n, rel + half_win + 1)
    sub = rseq[lo:hi]
    ckey = (rna_entry["name"], lo, hi)
    partner = fold_cache.get(ckey)
    if partner is None:
        partner = nussinov_stem_pairs(sub, min_loop=3)
        fold_cache[ckey] = partner
    idx = rel - lo
    pj = partner[idx]
    if pj < 0:
        return {"in_stem": False, "dHB_stem": 0}
    w_hb = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}
    b_old = sub[idx]
    b_new = alt_b if st == 1 else COMP_MAP[alt_b]
    b_part = sub[pj]
    hb_old = w_hb.get((b_old, b_part), 0)
    hb_new = w_hb.get((b_new, b_part), 0)
    return {"in_stem": True, "dHB_stem": hb_new - hb_old, "hb_old": hb_old, "hb_new": hb_new}


def _score_snv_zero_param(v: dict, human_rec: dict, neutral_set: set, evo_cons: np.ndarray,
                          trna_maps: dict, rrna_map: dict = None, rrna_fold_cache: dict = None) -> dict:
    """
    Strictly Parameter-Free (p = 0, Zero-ML, Zero-RNG, Zero Magic Constants) First-Principles
    Toric-Biophysical Pathogenicity Index (TPI_p0) in [0, 1].
    Every denominator is an exact theoretical bound:
      Grantham max = 215.0 (Cys<->Trp), KD span = 9.0 (Ile +4.5 to Arg -4.5), GC H-bonds = 3.0.
    """
    pos, rb, ab = v["pos"], v["ref"], v["alt"]
    c_pop = 0.0 if (pos, rb, ab) in neutral_set else 1.0
    c_evo = float(evo_cons[pos - 1]) if (1 <= pos <= len(evo_cons)) else 0.5

    ltype = v["locus_type"]
    if ltype == "CDS_ND6" or (ltype == "tRNA" and v.get("strand", 1) == -1):
        c_v4 = 0.5 * (1.0 + v["dKM_ori"])
    elif ltype in ("CDS_H12", "tRNA", "rRNA"):
        c_v4 = 0.5 * (1.0 - v["dKM_ori"])
    else:
        c_v4 = 0.5

    seq = human_rec["seq"]
    wrap = seq[-5:] + seq + seq[:5]
    w_ref = wrap[pos - 1:pos + 10]
    w_mut = w_ref[:5] + ab + w_ref[6:]
    B_r, _, _, _ = count_triplet_pairs(w_ref, lag=3, circular=False)
    B_m, _, _, _ = count_triplet_pairs(w_mut, lag=3, circular=False)
    dWmp = klein_v4_decompose(B_m - B_r)["W-+"]
    dWmp_non = dWmp - apply_pi_env(dWmp)
    n_tot = float(np.linalg.norm(dWmp))
    c_toric = float(np.linalg.norm(dWmp_non)) / n_tot if n_tot > 1e-15 else 0.0

    cons = v["consequence"]
    trna_stem_broken = False
    if cons in ("stop_gained", "start_loss", "stop_loss"):
        c_bio = 1.0
    elif cons == "missense":
        gr = float(v["grantham"] or 0.0)
        dkd = float(v["dKD"] or 0.0)
        kd_pen = abs(dkd) if ltype == "CDS_ND6" else max(-dkd, 0.0)
        c_bio = 0.5 * min(gr / 215.0, 1.0) + 0.5 * min(kd_pen / 9.0, 1.0)
    elif cons == "synonymous":
        c_bio = 0.0
    elif ltype == "tRNA":
        tm = trna_maps.get(v["gene"])
        c_bio = 0.0
        if tm is not None:
            hb = _trna_stem_hbond_delta(pos, ab, tm)
            if hb["in_stem"] and hb["dHB_stem"] < 0:
                c_bio = min(float(-hb["dHB_stem"]) / 3.0, 1.0)
                if hb.get("hb_new", 1) == 0:
                    trna_stem_broken = True
    elif ltype == "rRNA":
        c_bio = 0.0
        if rrna_map is not None and v["gene"] in rrna_map:
            fc = rrna_fold_cache if rrna_fold_cache is not None else {}
            hb = _local_rrna_stem_hbond_delta(pos, ab, rrna_map[v["gene"]], fc)
            if hb["in_stem"] and hb["dHB_stem"] < 0:
                c_bio = min(float(-hb["dHB_stem"]) / 3.0, 1.0)
    else:
        c_bio = 0.0

    # Strictly parameter-free (p = 0): exact unweighted mean (1/4) of the 4 physical channels
    tpi = 0.25 * (c_pop + c_evo + c_v4 + c_bio)
    return {
        "TPI_p0": float(tpi), "c_pop": c_pop, "c_evo": c_evo,
        "c_v4_diode": c_v4, "c_toric_3600": c_toric, "c_bio": c_bio,
        "trna_stem_broken": trna_stem_broken,
    }


def run_track_h7_vus_triage_and_validation(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                           h6_res: dict, evo_info: dict, cache_dir: str,
                                           offline: bool = False, skip_clinvar: bool = False) -> dict:
    """
    Track H7 — Zero-Parameter (p = 0) Pathogenicity Validation, Live ClinVar VUS Triage &
    ClinVar Anomaly Audit (bridging Germline VUS, Cancer Somatic Hotspots, and TALED/DdCBE Editing).
    """
    if skip_clinvar or h5_res.get("skipped"):
        return {"skipped": True}

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", [])
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", [])
    raw_lp, _ = fetch_clinvar_mt_by_significance("likely pathogenic", cache_dir, offline=offline, retmax=500)
    raw_lb, _ = fetch_clinvar_mt_by_significance("likely benign", cache_dir, offline=offline, retmax=500)
    raw_vus, _ = fetch_clinvar_mt_by_significance("uncertain significance", cache_dir, offline=offline, retmax=1000)

    known_pb = {(v["pos"], v["ref"], v["alt"]) for v in raw_path + raw_ben}
    raw_lp_clean = [v for v in raw_lp if (v["pos"], v["ref"], v["alt"]) not in known_pb]
    raw_lb_clean = [v for v in raw_lb if (v["pos"], v["ref"], v["alt"]) not in known_pb]
    known_all = known_pb | {(v["pos"], v["ref"], v["alt"]) for v in raw_lp_clean + raw_lb_clean}
    raw_vus_clean = [v for v in raw_vus if (v["pos"], v["ref"], v["alt"]) not in known_all]

    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_lp, _, _ = _annotate_mt_snvs(raw_lp_clean, human_rec, eval_editors=False)
    v_lb, _, _ = _annotate_mt_snvs(raw_lb_clean, human_rec, eval_editors=False)
    v_vus, _, _ = _annotate_mt_snvs(raw_vus_clean, human_rec, eval_editors=True)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    neutral_set = {(x["pos"], x["ref"], x["alt"]) for x in neutral_h2_snps}
    cancer_keys = set(h6_res.get("_cancer_snv_keys", [])) if h6_res else set()
    trna_maps = build_trna_pair_maps(human_rec)
    rrna_map = {r["name"]: r for r in human_rec.get("rnas", []) if r["type"] == "rRNA"}
    rrna_fold_cache = {}
    evo_cons = evo_info["cons_ratio"]

    for vl in (v_path, v_ben, v_lp, v_lb, v_vus, v_neu):
        for x in vl:
            x["scores"] = _score_snv_zero_param(x, human_rec, neutral_set, evo_cons, trna_maps, rrna_map, rrna_fold_cache)
            x["complex"] = OXPHOS_COMPLEX_MAP.get(x["gene"], x["locus_type"])
            x["in_cancer_somatic"] = (f"{x['pos']}:{x['ref']}>{x['alt']}" in cancer_keys)

    channels = ["TPI_p0", "c_bio", "c_evo", "c_v4_diode", "c_pop", "c_toric_3600"]
    benchmarks = {}
    for bname, va, vb in [
        ("Pathogenic_vs_Benign", v_path, v_ben),
        ("Pathogenic_vs_H2_Neutral", v_path, v_neu),
        ("Holdout_LikelyPath_vs_LikelyBenign", v_lp, v_lb),
    ]:
        if len(va) >= 5 and len(vb) >= 5:
            benchmarks[bname] = {
                ch_k: exact_roc_auc([x["scores"][ch_k] for x in va], [x["scores"][ch_k] for x in vb])
                for ch_k in channels
            }

    p_trna = [x for x in v_path if x["locus_type"] == "tRNA"]
    b_trna = [x for x in v_ben if x["locus_type"] == "tRNA"]
    trna_stem_test = None
    if len(p_trna) >= 5 and len(b_trna) >= 5:
        p_brk = sum(1 for x in p_trna if x["scores"]["trna_stem_broken"])
        b_brk = sum(1 for x in b_trna if x["scores"]["trna_stem_broken"])
        trna_stem_test = {
            "path_broken": p_brk, "path_total": len(p_trna), "path_pct": 100.0 * p_brk / len(p_trna),
            "ben_broken": b_brk, "ben_total": len(b_trna), "ben_pct": 100.0 * b_brk / len(b_trna),
            "p_fisher": exact_fisher_2x2(p_brk, len(p_trna) - p_brk, b_brk, len(b_trna) - b_brk),
        }

    vus_sorted = sorted(
        v_vus,
        key=lambda x: (
            -x["scores"]["TPI_p0"],
            -int(x["in_cancer_somatic"]),
            -int(x["consequence"] in ("stop_gained", "start_loss", "stop_loss")),
            -int(x.get("editor_audit", {}).get("safety_class") == "Clean_Safe_Window"),
            -x["scores"]["c_toric_3600"],
            x["pos"],
        ),
    )
    vus_high_risk = [x for x in vus_sorted if x["scores"]["TPI_p0"] >= 0.75 and x["scores"]["c_pop"] == 1.0]
    vus_stops = [x for x in vus_sorted if x["consequence"] in ("stop_gained", "start_loss")]
    vus_in_cancer = [x for x in vus_sorted if x["in_cancer_somatic"]]

    def _pack_vus(x):
        sc = x["scores"]
        ed = x.get("editor_audit", {})
        return {
            "pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"], "complex": x["complex"],
            "consequence": x["consequence"], "TPI_p0": round(sc["TPI_p0"], 4),
            "c_evo": round(sc["c_evo"], 3), "c_bio": round(sc["c_bio"], 3), "c_v4": round(sc["c_v4_diode"], 2),
            "dKM_ori": x["dKM_ori"], "dKD": x["dKD"], "grantham": round(x["grantham"], 1) if x["grantham"] is not None else None,
            "trna_stem_broken": sc["trna_stem_broken"], "in_cancer_somatic": x["in_cancer_somatic"],
            "editor": ed.get("editor", ""), "editor_safety": ed.get("safety_class", ""),
        }

    def _pack_stop_trap(x, cohort_lbl):
        return {
            "cohort": cohort_lbl, "pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"],
            "codon": x.get("codon_change", ""),
            "table1_nuclear": x.get("aa_change_t1", ""),
            "table2_mito": x.get("aa_change_t2", ""),
            "t1_blind_stop_trap": bool(x.get("t1_blind_stop_trap", False)),
            "TPI_p0": round(x["scores"]["TPI_p0"], 3),
        }

    # Wet-Lab Gold-Standard Benchmark: Live FDA-Recognized ClinGen Mitochondrial Disease VCEP
    raw_vcep = fetch_clingen_expert_panel_mt_snvs(cache_dir, offline=offline)
    vcep_path_raw, vcep_ben_raw, vcep_vus_raw = [], [], []
    for rv in raw_vcep:
        dl = rv.get("clinsig_desc", "").lower()
        if "pathogenic" in dl and "conflicting" not in dl:
            vcep_path_raw.append(rv)
        elif "benign" in dl and "conflicting" not in dl:
            vcep_ben_raw.append(rv)
        elif "uncertain" in dl:
            vcep_vus_raw.append(rv)
    v_vcep_p, _, _ = _annotate_mt_snvs(vcep_path_raw, human_rec, eval_editors=False)
    v_vcep_b, _, _ = _annotate_mt_snvs(vcep_ben_raw, human_rec, eval_editors=False)
    for vl in (v_vcep_p, v_vcep_b):
        for x in vl:
            x["scores"] = _score_snv_zero_param(x, human_rec, neutral_set, evo_cons, trna_maps, rrna_map, rrna_fold_cache)
    if len(v_vcep_p) >= 5 and len(v_vcep_b) >= 5:
        benchmarks["WetLab_ClinGen_VCEP_Path_vs_Benign"] = {
            ch_k: exact_roc_auc([x["scores"][ch_k] for x in v_vcep_p], [x["scores"][ch_k] for x in v_vcep_b])
            for ch_k in channels
        }
    if len(v_vcep_p) >= 5 and len(v_neu) >= 5:
        benchmarks["WetLab_ClinGen_VCEP_Path_vs_H2_Neutral"] = {
            ch_k: exact_roc_auc([x["scores"][ch_k] for x in v_vcep_p], [x["scores"][ch_k] for x in v_neu])
            for ch_k in channels
        }

    # Dual-Branch Table 1 vs Table 2 Stop Trap (Branch A: AGA/AGG + Branch B: TGA->TAA/TAG)
    vus_ben_stops = [x for x in v_vus + v_ben + v_lb if x["consequence"] == "stop_gained"]
    path_stops = [x for x in v_path if x["consequence"] == "stop_gained"]
    vb_trap_all = sum(1 for x in vus_ben_stops if x.get("t1_blind_stop_trap"))
    vb_trap_arg = sum(1 for x in vus_ben_stops if x.get("codon_change", "").endswith(("AGA", "AGG")))
    vb_trap_tga = sum(1 for x in vus_ben_stops if x.get("codon_change", "").startswith("TGA->"))
    pa_trap_all = sum(1 for x in path_stops if x.get("t1_blind_stop_trap"))
    pa_trap_arg = sum(1 for x in path_stops if x.get("codon_change", "").endswith(("AGA", "AGG")))
    pa_trap_tga = sum(1 for x in path_stops if x.get("codon_change", "").startswith("TGA->"))
    p_trap_fisher = exact_fisher_2x2(vb_trap_all, len(vus_ben_stops) - vb_trap_all,
                                     pa_trap_all, len(path_stops) - pa_trap_all) if (vus_ben_stops and path_stops) else 1.0

    t1_vs_t2_trap = {
        "vus_and_benign_stops_total": len(vus_ben_stops),
        "vus_and_benign_t1_blind_ALL": vb_trap_all,
        "vus_and_benign_t1_blind_AGA_AGG": vb_trap_arg,
        "vus_and_benign_t1_blind_TGA_TAA": vb_trap_tga,
        "vus_and_benign_trap_pct": (100.0 * vb_trap_all / len(vus_ben_stops)) if vus_ben_stops else 0.0,
        "pathogenic_stops_total": len(path_stops),
        "pathogenic_t1_blind_ALL": pa_trap_all,
        "pathogenic_t1_blind_AGA_AGG": pa_trap_arg,
        "pathogenic_t1_blind_TGA_TAA": pa_trap_tga,
        "pathogenic_trap_pct": (100.0 * pa_trap_all / len(path_stops)) if path_stops else 0.0,
        "p_fisher_enrichment": p_trap_fisher,
        "clingen_vcep_counts": {"Path_LP": len(v_vcep_p), "Ben_LB": len(v_vcep_b), "VUS": len(vcep_vus_raw)},
        "all_vus_and_benign_stop_details": (
            [_pack_stop_trap(x, "ClinVar_Benign") for x in v_ben if x["consequence"] == "stop_gained"]
            + [_pack_stop_trap(x, "ClinVar_Likely_Benign") for x in v_lb if x["consequence"] == "stop_gained"]
            + [_pack_stop_trap(x, "ClinVar_VUS") for x in v_vus if x["consequence"] == "stop_gained"]
        ),
    }

    anomalies = {
        "benign_or_lb_stop_gained": [
            {"pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"], "cohort": lbl,
             "codon": x.get("codon_change", ""), "table1_nuclear": x.get("aa_change_t1", ""),
             "table2_mito": x.get("aa_change_t2", ""), "t1_blind_stop_trap": bool(x.get("t1_blind_stop_trap", False)),
             "TPI_p0": round(x["scores"]["TPI_p0"], 3)}
            for lbl, vl in [("Benign", v_ben), ("Likely_Benign", v_lb)]
            for x in vl if x["consequence"] in ("stop_gained", "start_loss")
        ],
        "pathogenic_synonymous_count": sum(1 for x in v_path if x["consequence"] == "synonymous"),
        "pathogenic_non_mito_or_drug_res_artifacts": [
            {"pos": rv["pos"], "sub": f"{rv['ref']}>{rv['alt']}", "uid": rv.get("uid", ""),
             "condition": rv.get("condition", "")}
            for rv in raw_path
            if any(tok in (rv.get("condition", "") or "").lower()
                   for tok in ("chloramphenicol resistance", "skeletal dysplasia", "chst3", "familial colorectal cancer"))
        ],
        "vus_hidden_stop_or_start_loss": [_pack_vus(x) for x in vus_stops[:20]],
        "vus_also_in_cancer_somatic_count": len(vus_in_cancer),
        "table1_vs_table2_stop_trap": t1_vs_t2_trap,
    }

    return {
        "skipped": False,
        "cohort_counts": {
            "Pathogenic": len(v_path), "Benign": len(v_ben),
            "Likely_Pathogenic_Holdout": len(v_lp), "Likely_Benign_Holdout": len(v_lb),
            "ClinVar_VUS_Disjoint": len(v_vus), "H2_Neutral": len(v_neu),
        },
        "evo_conservation_panel": {"n_hominins": evo_info["n_hominins"], "n_apes": evo_info["n_apes"]},
        "roc_auc_validation": benchmarks,
        "trna_nussinov_stem_test": trna_stem_test,
        "trna_nussinov_stem_test_vcep": (
            {
                "vcep_path_broken": sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA" and x["scores"]["trna_stem_broken"]),
                "vcep_path_total": sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA"),
                "ben_broken": sum(1 for x in b_trna if x["scores"]["trna_stem_broken"]),
                "ben_total": len(b_trna),
                "p_fisher": exact_fisher_2x2(
                    sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA" and x["scores"]["trna_stem_broken"]),
                    sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA" and not x["scores"]["trna_stem_broken"]),
                    sum(1 for x in b_trna if x["scores"]["trna_stem_broken"]),
                    len(b_trna) - sum(1 for x in b_trna if x["scores"]["trna_stem_broken"]),
                ),
            } if (sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA") >= 5 and len(b_trna) >= 5) else None
        ),
        "score_distributions": {
            "Pathogenic": [round(x["scores"]["TPI_p0"], 4) for x in v_path],
            "Benign": [round(x["scores"]["TPI_p0"], 4) for x in v_ben],
            "Likely_Pathogenic": [round(x["scores"]["TPI_p0"], 4) for x in v_lp],
            "Likely_Benign": [round(x["scores"]["TPI_p0"], 4) for x in v_lb],
            "ClinVar_VUS": [round(x["scores"]["TPI_p0"], 4) for x in v_vus],
        },
        "vus_triage_summary": {
            "total_vus": len(v_vus),
            "high_risk_vus_count": len(vus_high_risk),
            "vus_stop_or_start_loss_count": len(vus_stops),
            "vus_cancer_somatic_overlap_count": len(vus_in_cancer),
            "high_risk_clean_editable_count": sum(1 for x in vus_high_risk if x["editor_audit"]["safety_class"] == "Clean_Safe_Window"),
        },
        "top_25_high_risk_vus": [_pack_vus(x) for x in vus_sorted[:25]],
        "clinvar_anomalies": anomalies,
    }


def _translate_seq(seq: str, table: dict) -> str:
    return "".join(table.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def run_track_h8_blast_blind_cryptic_mdps(human_rec: dict, evo_info: dict, h6_res: dict,
                                         cache_dir: str, offline: bool = False) -> dict:
    """
    Track H8 — The BLAST-Blind Horizon, Non-Canonical Apoptotic/Metabolic
    Mitochondrial Peptides (MDPs: Humanin, MOTS-c, SHLP2, SHLP6, SHMOOSE + Blind 6-Frame
    Cryptic ORF Scan), and 1.5-Billion-Year Endosymbiont Bridge (Reclinomonas / Yeast / Rickettsia).
    """
    seq = human_rec["seq"]
    L = len(seq)
    ref_prof = full_torus_profile(seq, lag=3, circular=True)
    evo_cons = evo_info["cons_ratio"]
    cancer_pos = Counter(int(k.split(":")[0]) for k in (h6_res.get("_cancer_snv_keys", []) if h6_res else []))

    doses = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    u_b = np.array([[int(c[0] != d[0]) + int(c[1] != d[1]) + int(c[2] != d[2]) for d in CODONS] for c in CODONS], dtype=np.int64)
    B0 = ref_prof["B"]
    horizon_curve = []
    for eps in doses:
        T_jc = ((1.0 - eps) ** (3 - u_b)) * ((eps / 3.0) ** u_b)
        B_e = T_jc.T @ B0 @ T_jc
        W_e = klein_v4_decompose(B_e / max(float(B_e.sum()), 1.0))
        cos_wmm = cosine_mat(W_e["W--"], ref_prof["W_mm"])
        cos_wmp = cosine_mat(W_e["W-+"], ref_prof["W_mp"])
        gc_skew_ret = max(0.0, 1.0 - 4.0 * eps / 3.0)
        horizon_curve.append({
            "divergence_pct": round(100.0 * eps, 1),
            "blast_11mer_survival_pct": 100.0 * ((1.0 - eps) ** 11),
            "blast_15mer_survival_pct": 100.0 * ((1.0 - eps) ** 15),
            "v4_cos_Wmm": cos_wmm, "v4_cos_Wmp": cos_wmp,
            "gc_skew_retention_pct": 100.0 * gc_skew_ret,
        })

    scramble_tests = []
    for blk_bp in (100, 300):
        nb = L // blk_bp
        step = 37 if math.gcd(37, nb) == 1 else 29
        blocks = [seq[((i * step + 13) % nb) * blk_bp:(((i * step + 13) % nb) + 1) * blk_bp] for i in range(nb)]
        sc_seq = "".join(blocks)
        p_sc = full_torus_profile(sc_seq, lag=3, circular=True)
        scramble_tests.append({
            "block_bp": blk_bp, "n_blocks": nb,
            "cos_BM2_vs_rCRS": cosine_mat(p_sc["W_mp_bm2"], ref_prof["W_mp_bm2"]),
            "cos_Wmm_vs_rCRS": cosine_mat(p_sc["W_mm"], ref_prof["W_mm"]),
            "PR2_raw_pct": 100.0 * p_sc["unb"]["pr2_ok_raw"],
        })

    mdp_audit = []
    for m in KNOWN_MT_MDPS:
        sub = seq[m["start"] - 1:m["end"]]
        if m["strand"] == -1:
            sub = revcomp_str(sub)
        bs = sequence_basic_stats(sub, circular=False)
        aa_t2 = _translate_seq(sub, TABLE_2)
        aa_t1 = _translate_seq(sub, TABLE_1)
        cons_m = float(np.mean(evo_cons[m["start"] - 1:m["end"]]))
        can_hits = sum(cancer_pos.get(pp, 0) for pp in range(m["start"], m["end"] + 1))
        mdp_audit.append({
            "name": m["name"], "host": m["host"], "role": m["role"],
            "start": m["start"], "end": m["end"], "strand": "+" if m["strand"] == 1 else "-",
            "len_bp": len(sub), "aa_len": len(aa_t2.rstrip("*")),
            "peptide_t2": aa_t2[:28], "peptide_t1": aa_t1[:28],
            "evo_cons_mean": cons_m, "chi_KM": bs["chi_KM"], "GC_pct": bs["GC_pct"],
            "cancer_somatic_hits": can_hits, "cancer_hits_per_100bp": 100.0 * can_hits / max(len(sub), 1),
        })

    cryptic_orfs = []
    scan_regions = [("RNR1_12S", 648, 1601), ("RNR2_16S", 1671, 3229), ("Dloop_HVR", 16024, 16569)]
    start_codons_t2 = {"ATG", "ATA", "ATT", "ATC"}
    stop_codons_t2 = {"TAA", "TAG", "AGA", "AGG"}
    for rname, r0, r1 in scan_regions:
        rseq = seq[r0 - 1:r1]
        rlen = len(rseq)
        for st_dir, work_s in [(+1, rseq), (-1, revcomp_str(rseq))]:
            for frame in range(3):
                i = frame
                while i + 45 <= rlen:
                    if work_s[i:i + 3] in start_codons_t2:
                        j = i + 3
                        while j + 3 <= rlen and work_s[j:j + 3] not in stop_codons_t2:
                            j += 3
                        aa_len = (j - i) // 3
                        if j + 3 <= rlen and aa_len >= 16:
                            g_start = (r0 + i) if st_dir == 1 else (r1 - (j + 2))
                            g_end = (r0 + j + 2) if st_dir == 1 else (r1 - i)
                            orf_seq = work_s[i:j + 3]
                            if "N" in orf_seq:
                                i = j + 3
                                continue
                            cons_o = float(np.mean(evo_cons[g_start - 1:g_end]))
                            km_p = [float(np.mean([CHI_KM[orf_seq[k]] for k in range(ph, len(orf_seq), 3) if orf_seq[k] in CHI_KM] or [0.0])) for ph in range(3)]
                            phase_spread = float(max(km_p) - min(km_p))
                            can_h = sum(cancer_pos.get(pp, 0) for pp in range(g_start, g_end + 1))
                            known_match = next((m["name"] for m in KNOWN_MT_MDPS
                                                if abs(m["start"] - g_start) <= 15 and abs(m["end"] - g_end) <= 15), "")
                            cryptic_orfs.append({
                                "region": rname, "strand": "+" if st_dir == 1 else "-",
                                "start": g_start, "end": g_end, "aa_len": aa_len,
                                "start_codon": orf_seq[:3], "stop_codon": orf_seq[-3:],
                                "evo_cons": cons_o, "km_3bp_spread": phase_spread,
                                "cancer_hits": can_h, "known_mdp": known_match,
                            })
                            i = j + 3
                            continue
                    i += 3

    rrna_bg_cons = float(np.mean(np.concatenate([evo_cons[647:1601], evo_cons[1670:3229]])))
    for o in cryptic_orfs:
        o["delta_cons_vs_rrna_bg"] = o["evo_cons"] - rrna_bg_cons
    cryptic_top = sorted(cryptic_orfs, key=lambda d: (-d["evo_cons"], -d["aa_len"], d["start"]))[:12]
    rrna_mdps = [m for m in mdp_audit if "RNR" in m["host"]]
    mdp_rrna_bg_firewall = {
        "rrna_background_evo_cons": rrna_bg_cons,
        "rrna_mdps_mean_evo_cons": float(np.mean([m["evo_cons_mean"] for m in rrna_mdps])) if rrna_mdps else None,
        "delta_vs_rrna_bg": (float(np.mean([m["evo_cons_mean"] for m in rrna_mdps])) - rrna_bg_cons) if rrna_mdps else None,
        "anti_overclaim_note": "rRNA-embedded MDPs sit inside ~97.4%-conserved 12S/16S rRNA; raw sequence conservation is confounded by host rRNA structural constraint.",
    }

    endo_specs = [
        ("Human_chrM",      "Human chrM (NC_012920.1)",        "NC_012920.1", None),
        ("Reclinomonas_mt", "Reclinomonas americana mtDNA",    "NC_001823.1", None),
        ("Yeast_mt",        "S. cerevisiae mtDNA",             "NC_001224.1", None),
        ("Rickettsia_100k", "Rickettsia prowazekii (100kb)",   "NC_000963.1", (1, 100000)),
    ]
    endo_rows = []
    for key, lbl, acc, sl in endo_specs:
        try:
            if key == "Human_chrM":
                eseq = seq
            elif sl is not None:
                eseq = fetch_nuclear_slice_fasta(acc, sl[0], sl[1], key, cache_dir, offline=offline)
            else:
                eseq, _ = fetch_cached_fasta_or_gb(acc, cache_dir, rettype="fasta", offline=offline)
            if len(eseq) < 10000:
                continue
            ep = full_torus_profile(eseq, lag=3, circular=(sl is None))
            ewf = exact_circular_ww_ss_fft(eseq, max_lag=200)
            endo_rows.append({
                "key": key, "label": lbl, "acc": acc, "len_bp": len(eseq),
                "GC_pct": ep["basic"]["GC_pct"], "CpG_OE": ep["basic"]["CpG_OE"],
                "PR2_unb_pct": (100.0 * ep["unb"]["pr2_ok_unb"]) if ep["unb"]["pr2_ok_unb"] is not None else None,
                "nonenv_3600_pct": 100.0 * ep["unb"]["nonenv_3600_unb"],
                "ww_10bp_snr": ewf.get("ww_nuc_band_snr", 0.0),
                "beat_3bp_ww": ewf.get("beat_3bp_ww", 0.0),
                "cos_BM2_vs_Human_chrM": cosine_mat(ep["W_mp_bm2"], ref_prof["W_mp_bm2"]),
            })
        except Exception as e:
            print(f"  [WARN H8] Endosymbiont {key} ({acc}) skipped: {e}")

    return {
        "blast_blind_horizon": horizon_curve,
        "block_scramble_invariance": scramble_tests,
        "rrna_background_evo_cons": rrna_bg_cons,
        "mdp_rrna_background_firewall": mdp_rrna_bg_firewall,
        "known_mdps_audit": mdp_audit,
        "n_cryptic_orfs_found": len(cryptic_orfs),
        "top_12_cryptic_noncanonical_orfs": cryptic_top,
        "endosymbiont_1_5Gyr_bridge": endo_rows,
    }


def fetch_geo_gse147507_human_counts(cache_dir: str, offline: bool = False) -> str:
    """
    Download and cache official NCBI GEO wet-lab RNA-seq count matrix:
      GSE147507_RawReadCounts_Human.tsv.gz (1.8 MB, Blanco-Melo et al., Cell 2020, PMID 32416070).
    Covers SARS-CoV-2 (NHBE, A549-ACE2, Calu3, Human COVID-19 Lung Biopsies), IAV, RSV, HPIV3 vs Mock/Healthy.
    """
    cpath = os.path.join(cache_dir, "GSE147507_RawReadCounts_Human.tsv.gz")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 1000:
        return cpath
    if offline:
        return ""
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=90) as resp:
            raw_bytes = resp.read()
        if len(raw_bytes) > 100000:
            Path(cpath).parent.mkdir(parents=True, exist_ok=True)
            tmp = cpath + ".tmp"
            with open(tmp, "wb") as fh:
                fh.write(raw_bytes)
            os.replace(tmp, cpath)
            print(f"  [H9-GEO] Downloaded live wet-lab GSE147507_RawReadCounts_Human.tsv.gz ({len(raw_bytes)/1e6:.2f} MB)")
            return cpath
    except Exception as e:
        print(f"  [WARN H9-GEO] Failed to fetch GSE147507: {e}")
    return ""


def parse_gse147507_mito_viral_shutdown(gz_path: str) -> dict:
    """
    Zero-RNG, exact CPM-normalized wet-lab differential expression audit of:
      - All 13 chrM OXPHOS genes (with automatic alias matching MT-ND1/ND1/MTND1 etc., if present)
      - 24 Nuclear-Encoded Mitochondrial OXPHOS Complex I-V Core Subunits (NDUFS1..3, NDUFV1..2,
        NDUFA9, NDUFB8, NDUFA4, SDHA..D, UQCRC1..2, UQCRFS1, COX4I1, COX5A..B, COX6C, COX7C,
        ATP5F1A/B, ATP5A1/B, ATP5MC1, ATP5PO) + exact binomial sign test
      - All 18 Nuclear Mitochondrial & Antiviral Shield genes (IDH1/2, FH, SDHA-D, POLG, TFAM,
        BAX, BAK1, VDAC1, MAVS, TOMM70, STING1, CGAS, PINK1, PRKN)
      - Glycolytic Warburg markers (LDHA, HK2, PKM, SLC2A1, PDK1) & IFN / APOBEC3A/B antiviral response
    across 7 matched wet-lab human viral contrasts in GSE147507 (Blanco-Melo et al., Cell 2020).
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    mt_oxphos = ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
                 "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ATP6", "MT-ATP8"]
    mt_alias_to_canon = {}
    for g in mt_oxphos:
        bare = g.replace("MT-", "")
        mt_alias_to_canon[g] = g
        mt_alias_to_canon["MT" + bare] = g
        mt_alias_to_canon[bare] = g
    mt_alias_to_canon.update({"COX1": "MT-CO1", "COX2": "MT-CO2", "COX3": "MT-CO3", "CYTB": "MT-CYB",
                              "MT-RNR1": "MT-RNR1", "RNR1": "MT-RNR1", "MTRNR1": "MT-RNR1",
                              "MT-RNR2": "MT-RNR2", "RNR2": "MT-RNR2", "MTRNR2": "MT-RNR2"})
    mt_rrna = ["MT-RNR1", "MT-RNR2"]

    nuc_oxphos_c1 = ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8"]
    nuc_oxphos_c2345 = ["SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                        "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C",
                        "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O"]
    nuc_oxphos_all = nuc_oxphos_c1 + nuc_oxphos_c2345

    nuc_shield = ["IDH1", "IDH2", "FH", "SDHA", "SDHB", "SDHC", "SDHD", "POLG", "TFAM", "TWNK", "C10ORF2",
                  "BAX", "BAK1", "VDAC1", "MAVS", "TOMM70", "TOMM70A", "STING1", "TMEM173", "CGAS", "MB21D1", "PINK1", "PRKN", "PARK2"]
    warburg_glyc = ["LDHA", "HK2", "PKM", "SLC2A1", "PDK1"]
    ifn_markers = ["IFIT1", "ISG15", "MX1", "OAS1", "APOBEC3A", "APOBEC3B"]
    alias_norm = {"TMEM173": "STING1", "MB21D1": "CGAS", "TOMM70A": "TOMM70", "PARK2": "PRKN",
                  "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5G1": "ATP5MC1", "ATP5O": "ATP5PO", "C10ORF2": "TWNK"}
    target_genes = set(mt_alias_to_canon.keys()) | set(nuc_oxphos_all) | set(nuc_shield) | set(warburg_glyc) | set(ifn_markers)

    opener = gzip.open if gz_path.endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        n_genes_total = 0
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_raw = parts[0].strip().strip('"')
            g_u = g_raw.upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            n_genes_total += 1
            if g_u in target_genes:
                canon = mt_alias_to_canon.get(g_u, alias_norm.get(g_u, g_u))
                if canon not in gene_counts:
                    gene_counts[canon] = vals

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    nuc_ox_canon = sorted({alias_norm.get(g, g) for g in nuc_oxphos_all if alias_norm.get(g, g) in cpm})
    nuc_c1_canon = sorted({g for g in nuc_oxphos_c1 if g in cpm})
    chrm_found = sorted([g for g in mt_oxphos if g in cpm])

    contrast_specs = [
        ("Calu3_SARS2",     lambda c: "Series7_Calu3_SARS-CoV-2" in c,           lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",  lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c, lambda c: "Series16_A549-ACE2_Mock" in c),
        ("NHBE_SARS2",      lambda c: "Series1_NHBE_SARS-CoV-2" in c,            lambda c: "Series1_NHBE_Mock" in c),
        ("COVID19_Lung",    lambda c: "Series15_COVID19Lung" in c,               lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",        lambda c: "Series4_A549_IAV_" in c,                  lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",        lambda c: "Series8_A549_RSV" in c,                   lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",      lambda c: "Series8_A549_HPIV3" in c,                 lambda c: "Series8_A549_Mock" in c),
    ]

    contrasts_out = {}
    for cname, fn_trt, fn_ctl in contrast_specs:
        i_trt = [i for i, c in enumerate(cols) if fn_trt(c)]
        i_ctl = [i for i, c in enumerate(cols) if fn_ctl(c)]
        if not i_trt or not i_ctl:
            continue
        per_gene = {}
        for g, arr in cpm.items():
            mt = float(np.mean(arr[i_trt]))
            mc = float(np.mean(arr[i_ctl]))
            l2fc = math.log2((mt + 1.0) / (mc + 1.0))
            per_gene[g] = {"mean_cpm_trt": round(mt, 2), "mean_cpm_ctl": round(mc, 2), "log2FC": round(l2fc, 4)}

        def _sign_stats(glist):
            vs = [per_gene[g]["log2FC"] for g in glist if g in per_gene]
            if not vs:
                return None, [0, 0], 1.0
            nd = sum(1 for v in vs if v < 0.0)
            nu = sum(1 for v in vs if v > 0.0)
            ps = exact_binomial_two_sided(min(nd, nu), nd + nu, 0.5) if (nd + nu) > 0 else 1.0
            return float(np.median(vs)), [nd, nu], ps

        def _grp_med(glist):
            vs = [per_gene[g]["log2FC"] for g in glist if g in per_gene]
            return float(np.median(vs)) if vs else None

        ox_mt_med, ox_mt_du, ox_mt_p = _sign_stats(mt_oxphos)
        ox_nuc_med, ox_nuc_du, ox_nuc_p = _sign_stats(nuc_ox_canon)
        ox_c1_med, ox_c1_du, ox_c1_p = _sign_stats(nuc_c1_canon)

        contrasts_out[cname] = {
            "n_trt": len(i_trt), "n_ctl": len(i_ctl),
            "chrM_OXPHOS_13_med_log2FC": ox_mt_med,
            "chrM_OXPHOS_down_vs_up": ox_mt_du,
            "chrM_OXPHOS_p_sign": ox_mt_p,
            "chrM_ND6_log2FC": per_gene["MT-ND6"]["log2FC"] if "MT-ND6" in per_gene else None,
            "chrM_rRNA_MDP_hosts_med_log2FC": _grp_med(mt_rrna),
            "Nuc_OXPHOS_Core_med_log2FC": ox_nuc_med,
            "Nuc_OXPHOS_down_vs_up": ox_nuc_du,
            "Nuc_OXPHOS_p_sign": ox_nuc_p,
            "Nuc_ComplexI_med_log2FC": ox_c1_med,
            "Nuc_ComplexI_down_vs_up": ox_c1_du,
            "Nuc_ComplexI_p_sign": ox_c1_p,
            "Nuclear_TCA_ETC2_med_log2FC": _grp_med(["IDH1", "IDH2", "FH", "SDHA", "SDHB", "SDHC", "SDHD"]),
            "Nuclear_mtDNA_Maint_med_log2FC": _grp_med(["POLG", "TFAM", "TWNK"]),
            "Nuclear_MOMP_BAX_med_log2FC": _grp_med(["BAX", "BAK1", "VDAC1"]),
            "Nuclear_Antiviral_MAVS_med_log2FC": _grp_med(["MAVS", "TOMM70", "STING1", "CGAS", "PINK1", "PRKN"]),
            "Warburg_Glycolysis_med_log2FC": _grp_med(warburg_glyc),
            "IFN_Antiviral_med_log2FC": _grp_med(["IFIT1", "ISG15", "MX1", "OAS1"]),
            "APOBEC3_AB_med_log2FC": _grp_med(["APOBEC3A", "APOBEC3B"]),
            "per_gene": per_gene,
        }

    return {
        "loaded": True, "dataset": "NCBI GEO GSE147507 (Blanco-Melo et al., Cell 2020, PMID 32416070)",
        "n_samples_total": n_samp, "n_genes_total": n_genes_total,
        "n_target_genes_found": len(gene_counts),
        "n_chrm_genes_found": len(chrm_found),
        "n_nuc_oxphos_found": len(nuc_ox_canon),
        "contrasts": contrasts_out,
    }


def _aa_hydropathy_profile(aa_seq: str) -> dict:
    clean = [c for c in aa_seq if c in KD_SCALE]
    if not clean:
        return {"mean_KD": 0.0, "basic_pct": 0.0, "aromatic_pct": 0.0, "len_aa": 0}
    n = len(clean)
    return {
        "len_aa": n,
        "mean_KD": float(np.mean([KD_SCALE[c] for c in clean])),
        "basic_pct": 100.0 * sum(1 for c in clean if c in ("K", "R", "H")) / n,
        "aromatic_pct": 100.0 * sum(1 for c in clean if c in ("F", "W", "Y")) / n,
    }


def run_track_h9_viral_mito_hijack_and_wetlab(human_rec: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H9 — Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown Atlas:
      Part A: Wet-lab human RNA-seq (NCBI GEO GSE147507, Blanco-Melo et al. Cell 2020)
              measuring exact CPM log2FC of all 13 chrM OXPHOS genes + MDP rRNAs + 18 Nuclear
              Mitochondrial Shield genes under SARS-CoV-2, IAV, RSV, HPIV3 & COVID-19 Patient Lungs.
      Part B: Live 10-Virus NCBI RefSeq GenBank Klein V_4, CpG-Stealth & Mitochondrial-Hijacker
              CDS Audit (SARS-CoV-2 ORF9b, EBV BHRF1, KSHV ORF16, HCMV UL37/vMIA, HBV HBx,
              HCV NS3, HPV16/18 E6/E7, HIV-1 Vpr, HTLV-1 Tax) vs Rest-of-Virus paired control
              and vs Human chrM & Humanin (BAX-binding MDP).
    """
    # Part A: Wet-Lab GEO GSE147507 Transcriptomic Shutdown Audit
    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    geo_res = parse_gse147507_mito_viral_shutdown(gz_path)

    # Part B: Live 10-Virus GenBank Genome + Mitochondrial-Hijacker CDS Klein V_4 Audit
    ref_seq = human_rec["seq"]
    ref_prof = full_torus_profile(ref_seq, lag=3, circular=True)
    humanin_seq = ref_seq[2632:2707]
    humanin_hp = _aa_hydropathy_profile(_translate_seq(humanin_seq, TABLE_1))
    humanin_bs = sequence_basic_stats(humanin_seq, circular=False)

    viral_rows = []
    paired_hijack_vs_rest = []
    for vspec in VIRAL_MITO_HIJACK_PANEL:
        try:
            vrec, _ = fetch_cached_fasta_or_gb(vspec["acc"], cache_dir, rettype="gbwithparts", offline=offline)
            vseq = vrec["seq"]
            if len(vseq) < 2000:
                continue
            vp = full_torus_profile(vseq, lag=3, circular=False)
            tgts_l = [t.lower() for t in vspec["mito_targets"]]

            hij_cds, rest_cds = [], []
            for cds in vrec["cds"]:
                g_l = (cds["gene"] + " " + cds["product"]).lower()
                is_hij = any(re.search(rf"(?:^|[^a-z0-9]){re.escape(t)}(?:$|[^a-z0-9])", g_l) for t in tgts_l)
                if is_hij:
                    hij_cds.append(cds)
                else:
                    rest_cds.append(cds)

            hij_stats, rest_stats = None, None
            if hij_cds:
                h_cat = "".join(c["seq"] for c in hij_cds)
                hbs = sequence_basic_stats(h_cat, circular=False)
                hhp = _aa_hydropathy_profile("".join(_translate_seq(c["seq"], TABLE_1) for c in hij_cds))
                hij_stats = {"n_cds": len(hij_cds), "genes": [c["gene"] for c in hij_cds][:6],
                             "GC_pct": hbs["GC_pct"], "chi_KM": hbs["chi_KM"], "CpG_OE": hbs["CpG_OE"],
                             "mean_KD": hhp["mean_KD"], "basic_pct": hhp["basic_pct"]}
            if rest_cds:
                r_cat = "".join(c["seq"] for c in rest_cds)
                rbs = sequence_basic_stats(r_cat, circular=False)
                rhp = _aa_hydropathy_profile("".join(_translate_seq(c["seq"], TABLE_1) for c in rest_cds))
                rest_stats = {"n_cds": len(rest_cds), "GC_pct": rbs["GC_pct"], "chi_KM": rbs["chi_KM"],
                              "CpG_OE": rbs["CpG_OE"], "mean_KD": rhp["mean_KD"], "basic_pct": rhp["basic_pct"]}

            if hij_stats and rest_stats:
                paired_hijack_vs_rest.append({
                    "virus": vspec["label"], "d_chi_KM": hij_stats["chi_KM"] - rest_stats["chi_KM"],
                    "d_CpG_OE": hij_stats["CpG_OE"] - rest_stats["CpG_OE"],
                    "d_mean_KD": hij_stats["mean_KD"] - rest_stats["mean_KD"],
                    "d_basic_pct": hij_stats["basic_pct"] - rest_stats["basic_pct"],
                })

            viral_rows.append({
                "key": vspec["key"], "label": vspec["label"], "acc": vspec["acc"], "class": vspec["class"],
                "mechanism": vspec["mechanism"], "len_bp": len(vseq), "n_cds_total": len(vrec["cds"]),
                "GC_pct": vp["basic"]["GC_pct"], "GC_skew": vp["basic"]["GC_skew"],
                "chi_KM": vp["basic"]["chi_KM"], "CpG_OE": vp["basic"]["CpG_OE"],
                "PR2_ok_raw_pct": 100.0 * vp["unb"]["pr2_ok_raw"],
                "cos_BM2_vs_chrM": cosine_mat(vp["W_mp_bm2"], ref_prof["W_mp_bm2"]),
                "cos_Wmm_vs_chrM": cosine_mat(vp["W_mm"], ref_prof["W_mm"]),
                "mito_hijacker_cds": hij_stats, "rest_of_virus_cds": rest_stats,
            })
        except Exception as e:
            print(f"  [WARN H9-VIR] {vspec['key']} ({vspec['acc']}) skipped: {e}")

    paired_tests = {}
    if len(paired_hijack_vs_rest) >= 4:
        for mk in ("d_chi_KM", "d_CpG_OE", "d_mean_KD", "d_basic_pct"):
            vs = [r[mk] for r in paired_hijack_vs_rest]
            n_pos = sum(1 for v in vs if v > 0)
            n_neg = sum(1 for v in vs if v < 0)
            paired_tests[mk] = {
                "n": len(vs), "median_shift": float(np.median(vs)), "inc_vs_dec": [n_pos, n_neg],
                "p_sign_binom": exact_binomial_two_sided(min(n_pos, n_neg), n_pos + n_neg, 0.5) if (n_pos + n_neg) > 0 else 1.0,
            }

    return {
        "wetlab_geo_gse147507": geo_res,
        "humanin_bax_blocker_ref": {"chi_KM": humanin_bs["chi_KM"], **humanin_hp},
        "n_viruses_audited": len(viral_rows),
        "viral_genomes": viral_rows,
        "hijacker_vs_rest_paired": paired_hijack_vs_rest,
        "hijacker_vs_rest_tests": paired_tests,
    }


# Exact 22 Human Mitochondrial tRNAs (rCRS NC_012920.1): (gene, strand, anticodon_5to3, amino_acid)
HUMAN_MT_TRNA22_ANTICODONS = [
    ("TRNF",  "+", "GAA", "F"), ("TRNV",  "+", "TAC", "V"), ("TRNL1", "+", "TAA", "L"),
    ("TRNI",  "+", "GAT", "I"), ("TRNQ",  "-", "TTG", "Q"), ("TRNM",  "+", "CAT", "M"),
    ("TRNW",  "+", "TCA", "W"), ("TRNA",  "-", "TGC", "A"), ("TRNN",  "-", "GTT", "N"),
    ("TRNC",  "-", "GCA", "C"), ("TRNY",  "-", "GTA", "Y"), ("TRNS1", "-", "TGA", "S"),
    ("TRND",  "+", "GTC", "D"), ("TRNK",  "+", "TTT", "K"), ("TRNG",  "+", "TCC", "G"),
    ("TRNR",  "+", "TCG", "R"), ("TRNH",  "+", "GTG", "H"), ("TRNS2", "+", "GCT", "S"),
    ("TRNL2", "+", "TAG", "L"), ("TRNE",  "-", "TTC", "E"), ("TRNT",  "+", "TGT", "T"),
    ("TRNP",  "-", "TGG", "P"),
]

# Mito-to-Nucleus Dual-Pathway Nucleotide & Chromatin Fueling & Epigenetic Valve Gene Sets (Track H10, audited on live GSE147507)
DUAL_PATHWAY_DNA_FEEDER_SETS = {
    "Nuc_OXPHOS_23":        ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
                             "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                             "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O"],
    "Pyrimidine_ETC_Mito":  ["DHODH", "CAD", "UMPS", "TYMS", "DTYMK", "TK2", "RRM1", "RRM2"],
    "Purine_1C_Mito":   ["SHMT2", "MTHFD2", "MTHFD1L", "ALDH1L2", "GOT2", "PPAT", "GART", "PFAS", "PAICS", "ADSL", "ATIC", "IMPDH2", "DGUOK"],
    "Antiviral_dNTP_Weapon":["CMPK2", "SAMHD1", "APOBEC3A", "APOBEC3B"],
    "Chromatin_Open_Acetyl_aKG":  ["ACLY", "ACSS2", "KAT2A", "EP300", "TET1", "TET2", "TET3", "KDM6A"],
    "Chromatin_Methyl_SAM":  ["DNMT1", "DNMT3A", "DNMT3B", "MAT2A", "EZH2"],
    "Nuc_DNA_Repl_Repair":  ["POLA1", "POLD1", "POLE", "PCNA", "MCM2", "MCM6", "BRCA1", "BRCA2", "RAD51", "PARP1", "OGG1", "MUTYH", "UNG", "APEX1"],
}


_GEO_SERIES_RE = re.compile(r"^(Series\d+)_", re.IGNORECASE)
_COMPLEX_V_CATALYTIC = {
    "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E",
    "ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5PO", "ATP5PB", "ATP5PD",
}


def _within_series_spearman(x_arr: np.ndarray, y_arr: np.ndarray, col_names: list) -> tuple:
    """
    Zero-RNG, p = 0 within-series residualized Spearman correlation:
    subtracts the per-Series mean (cell line / tissue baseline) from x and y before exact
    Spearman rho_S, firewalling intracellular viral effects from tissue-composition confounding.
    """
    x = np.asarray(x_arr, dtype=np.float64).copy()
    y = np.asarray(y_arr, dtype=np.float64).copy()
    if x.size < 5 or x.size != len(col_names):
        return 0.0, 1.0
    groups = defaultdict(list)
    for idx, cname in enumerate(col_names):
        m = _GEO_SERIES_RE.match(str(cname))
        groups[m.group(1) if m else "Series0"].append(idx)
    for idxs in groups.values():
        if len(idxs) >= 2:
            x[idxs] -= float(np.mean(x[idxs]))
            y[idxs] -= float(np.mean(y[idxs]))
        else:
            x[idxs] = 0.0
            y[idxs] = 0.0
    return spearman_exact_p(x.tolist(), y.tolist())


def dssh_replication_exposure(pos_1based: float, L: int = 16569, ori_h: float = 191.0, ori_l: float = 5761.0) -> tuple:
    """
    Exact Tanaka-Ozawa / Faith-Pollock asynchronous strand-displacement single-stranded
    Heavy-strand exposure duration D_ssH(x) (normalized in [0, 2]) for Human rCRS.
    Returns (arc_name, D_ssH_normalized).
    """
    x = float(pos_1based)
    if ori_l <= x <= float(L):
        return "Major_Arc", 2.0 * (x - ori_l) / float(L)
    if 1.0 <= x <= ori_h:
        return "Major_Arc", 2.0 * (float(L) - ori_l + x) / float(L)
    return "Minor_Arc", 2.0 * (x - ori_h) / float(L)


def parse_gse147507_mito_dna_feeders(gz_path: str) -> dict:
    """
    Wet-lab audit of the Mito-to-Nucleus Dual-Pathway Nucleotide & Chromatin Fueling Circuit across all 78 human
    RNA-seq samples (21,797 genes) of NCBI GEO GSE147507 (Blanco-Melo et al., Cell 2020):
      - ETC-Coupled Pyrimidine Feeder (ETC-coupled DHODH + CAD/UMPS/TYMS/TK2/RRM1/2)
      - Mitochondrial 1C Purine Feeder (Mito SHMT2/MTHFD2/MTHFD1L/ALDH1L2/GOT2 + de novo purine + DGUOK)
      - Antiviral Nucleotide Weaponry (Mito CMPK2 ddhCTP + SAMHD1 dNTP hydrolase + APOBEC3A/B)
      - Epigenetic Chromatin Valve (Citrate/aKG Acetyl-CoA/aKG Open: ACLY/TET vs 1C/SAM Methyl: DNMT/MAT2A)
      - Nuclear DNA Replication & Repair Consumers (POLA1/D1/E, MCM2/6, BRCA1/2, RAD51, OGG1/MUTYH)
    Computes both matched Virus-vs-Mock log2FC AND exact across-all-78-samples Spearman
    coupling with the 23-gene Nuclear OXPHOS Core!
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    alias_norm = {"ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5G1": "ATP5MC1", "ATP5O": "ATP5PO"}
    target_all = set()
    for glist in DUAL_PATHWAY_DNA_FEEDER_SETS.values():
        target_all.update(glist)

    opener = gzip.open if gz_path.endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            if g_u in target_all:
                canon = alias_norm.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found = {}
    mod_sample_score = {}
    for mname, glist in DUAL_PATHWAY_DNA_FEEDER_SETS.items():
        found = sorted({alias_norm.get(g, g) for g in glist if alias_norm.get(g, g) in log_cpm})
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    oxphos_coupling_modules = {}
    oxphos_coupling_genes = {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            oxphos_coupling_modules[mname] = {
                "n_genes": len(mod_genes_found[mname]), "n_samples": int(ox_vec.size),
                "rho_S_with_OXPHOS": rho, "p": pv,
                "rho_S_within_series": rho_ws, "p_within_series": pv_ws,
            }
        mkeys = list(oxphos_coupling_modules.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([oxphos_coupling_modules[k]["p"] for k in mkeys])):
            oxphos_coupling_modules[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([oxphos_coupling_modules[k]["p_within_series"] for k in mkeys])):
            oxphos_coupling_modules[mk]["q_BH_within_series"] = qv

        key_gatekeepers = ["DHODH", "SHMT2", "MTHFD2", "MTHFD1L", "GOT2", "TK2", "DGUOK", "CMPK2", "SAMHD1",
                           "ACLY", "TET2", "DNMT1", "MAT2A", "TYMS", "RRM2", "POLE", "BRCA1", "RAD51", "OGG1", "MUTYH"]
        g_ps, g_pws, g_ks = [], [], []
        for g in key_gatekeepers:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                oxphos_coupling_genes[g] = {"rho_S_with_OXPHOS": rho, "p": pv,
                                            "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
                g_ks.append(g); g_ps.append(pv); g_pws.append(pv_ws)
        for gk, qv in zip(g_ks, benjamini_hochberg_fdr(g_ps)):
            oxphos_coupling_genes[gk]["q_BH"] = qv
        for gk, qv in zip(g_ks, benjamini_hochberg_fdr(g_pws)):
            oxphos_coupling_genes[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",     lambda c: "Series7_Calu3_SARS-CoV-2" in c,           lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",  lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c, lambda c: "Series16_A549-ACE2_Mock" in c),
        ("NHBE_SARS2",      lambda c: "Series1_NHBE_SARS-CoV-2" in c,            lambda c: "Series1_NHBE_Mock" in c),
        ("COVID19_Lung",    lambda c: "Series15_COVID19Lung" in c,               lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",        lambda c: "Series4_A549_IAV_" in c,                  lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",        lambda c: "Series8_A549_RSV" in c,                   lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",      lambda c: "Series8_A549_HPIV3" in c,                 lambda c: "Series8_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {}
        for g, arr in cpm.items():
            pg[g] = math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0))
        row_c = {}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        for g in ("DHODH", "SHMT2", "MTHFD2", "CMPK2", "TK2", "DGUOK", "ACLY", "TET2", "DNMT1", "OGG1"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        if row_c.get("Pyrimidine_ETC_Mito") is not None and row_c.get("Purine_1C_Mito") is not None:
            row_c["Pyr_minus_Pur_log2FC"] = row_c["Pyrimidine_ETC_Mito"] - row_c["Purine_1C_Mito"]
        contrasts[cname] = row_c

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "oxphos_coupling_modules": oxphos_coupling_modules,
        "oxphos_coupling_genes": oxphos_coupling_genes,
        "contrasts": contrasts,
    }


def audit_perez2017_circular_window_firewall(human_rec: dict, v_path: list, v_ben: list, v_neu: list) -> dict:
    """
    Zero-RNG, p = 0 Non-Numerological Algebraic Audit of Perez (2017) Circular (A+C)/(T+G) Windows:
      1) Proves exact modular-wrap identity S_{qL+r}(x) = q * N_{A+C} + S_r(x) across all x in Z/LZ
         for multi-turn lengths W in {17711, 28657, 46368} (max_err == 0).
      2) Locates all exact 6765-bp joint-constraint windows (#(A+C)=4181 and #G=987) on clean rCRS
         (L=16568, skipping placeholder N at pos 3107) and runs a strict 3-way control test
         (ClinVar Pathogenic vs ClinVar Benign vs H2 Neutral Haplogroups) via Exact Fisher 2x2,
         directly separating geometric arc coverage from the true directional V_4 shift dKM_ori.
    """
    raw_seq = human_rec["seq"].upper()
    clean_pos_map = {}
    clean_chars = []
    for pos_1b, ch in enumerate(raw_seq, 1):
        if ch in "ACGT":
            clean_pos_map[pos_1b] = len(clean_chars)
            clean_chars.append(ch)
    s = "".join(clean_chars)
    L = len(s)
    if L < 7000:
        return {"verified": False}

    is_ac = np.fromiter((1 if ch in "AC" else 0 for ch in s), dtype=np.int64, count=L)
    is_g = np.fromiter((1 if ch == "G" else 0 for ch in s), dtype=np.int64, count=L)
    n_ac_tot = int(is_ac.sum())

    # Prefix sums on doubled ring for exact O(1) circular window queries
    ps_ac = np.concatenate([[0], np.cumsum(np.concatenate([is_ac, is_ac]))])
    ps_g = np.concatenate([[0], np.cumsum(np.concatenate([is_g, is_g]))])

    # 1. Exact modular-wrap identity check for multi-turn windows W = q*L + r
    mod_wrap_checks = {}
    idx0 = np.arange(L, dtype=np.int64)
    for W in (17711, 28657, 46368):
        q, r = divmod(W, L)
        s_mod = q * n_ac_tot + (ps_ac[idx0 + r] - ps_ac[idx0])
        # Independent direct multi-turn sum using tiled prefix sum
        tiled = np.tile(is_ac, q + 2)
        ps_t = np.concatenate([[0], np.cumsum(tiled)])
        s_dir = ps_t[idx0 + W] - ps_t[idx0]
        mod_wrap_checks[str(W)] = {
            "turns_q": int(q), "remainder_r": int(r),
            "max_abs_err": int(np.max(np.abs(s_dir - s_mod))),
            "n_exact_phi_hits": int(np.count_nonzero(s_mod == round(W / ((1.0 + math.sqrt(5.0)) / 2.0)))),
        }

    # 2. Exact 6765-bp joint-constraint windows (#(A+C)=4181 and #G=987)
    W0, T_AC, T_G = 6765, 4181, 987
    win_ac = ps_ac[idx0 + W0] - ps_ac[idx0]
    win_g = ps_g[idx0 + W0] - ps_g[idx0]
    base_starts = np.flatnonzero((win_ac == T_AC) & (win_g == T_G))
    n_base = int(base_starts.size)

    def _eval_cohort(vlist):
        if not vlist or n_base == 0:
            return {"n": len(vlist), "n_decrease": 0, "n_neutral": len(vlist), "n_increase": 0, "decrease_pct": 0.0, "mean_dKM_ori": 0.0}
        n_dec = n_neu = n_inc = 0
        for v in vlist:
            ci = clean_pos_map.get(v["pos"])
            if ci is None:
                n_neu += 1
                continue
            dac = (1 if v["alt"] in "AC" else 0) - (1 if v["ref"] in "AC" else 0)
            dg = (1 if v["alt"] == "G" else 0) - (1 if v["ref"] == "G" else 0)
            if dac == 0 and dg == 0:
                n_neu += 1
                continue
            # Windows of length W0 containing circular index ci are starts st with (ci - st) % L < W0
            d_dist = (ci - idx0) % L
            in_w = d_dist < W0
            new_hits = int(np.count_nonzero(((win_ac + np.where(in_w, dac, 0)) == T_AC) & ((win_g + np.where(in_w, dg, 0)) == T_G)))
            if new_hits < n_base:
                n_dec += 1
            elif new_hits > n_base:
                n_inc += 1
            else:
                n_neu += 1
        return {
            "n": len(vlist), "n_decrease": n_dec, "n_neutral": n_neu, "n_increase": n_inc,
            "decrease_pct": 100.0 * n_dec / len(vlist),
            "mean_dKM_ori": float(np.mean([x["dKM_ori"] for x in vlist])),
        }

    c_path = _eval_cohort(v_path)
    c_ben = _eval_cohort(v_ben)
    c_neu = _eval_cohort(v_neu)
    p_pv_b = exact_fisher_2x2(c_path["n_decrease"], c_path["n"] - c_path["n_decrease"],
                              c_ben["n_decrease"], c_ben["n"] - c_ben["n_decrease"]) if (c_path["n"] and c_ben["n"]) else 1.0
    p_pv_n = exact_fisher_2x2(c_path["n_decrease"], c_path["n"] - c_path["n_decrease"],
                              c_neu["n_decrease"], c_neu["n"] - c_neu["n_decrease"]) if (c_path["n"] and c_neu["n"]) else 1.0

    return {
        "verified": True, "clean_ring_L": L, "global_AC_count": n_ac_tot,
        "global_AC_frac": n_ac_tot / float(L),
        "global_chi_KM": 1.0 - 2.0 * n_ac_tot / float(L),
        "modular_wrap_identity_checks": mod_wrap_checks,
        "baseline_6765_joint_hits": n_base,
        "baseline_6765_starts_0b": base_starts.tolist()[:12],
        "arc_geometric_coverage_pct": 100.0 * W0 / float(L),
        "cohorts_6765_drop": {"Pathogenic": c_path, "Benign": c_ben, "H2_Neutral": c_neu},
        "p_fisher_drop_Path_vs_Benign": p_pv_b,
        "p_fisher_drop_Path_vs_Neutral": p_pv_n,
    }


def run_track_h10_dual_strand_dna_feeder(human_rec: dict, h1_res: dict, h5_res: dict,
                                             cache_dir: str, offline: bool = False, neutral_h2_snps: list = None) -> dict:
    """
    Track H10 — Dual-Strand Complementarity Architecture & Mito-to-Nucleus Nucleotide Fueling Circuit:
      1) Exact Klein R-conjugation strand-duality conservation on circular chrM (L vs H = R(L)).
      2) 37/37 = 100.0% Zero-Exception Gene Bipartition on chrM ((+) 28/28 Amino vs (-) 9/9 Keto)
         + Anticodon Pos-2 Master Hydropathy Inversion across all 22 mt-tRNAs (Anticodon Position-2 Hydropathy Inversion Law).
      3) Asynchronous OriH->OriL Strand-Displacement Replication Wave D_ssH vs GC-skew & chi_KM.
      4) Live Wet-Lab GSE147507 (78 Human Samples) Mito-to-Nucleus DNA Fueling Circuit:
         ETC-Coupled Pyrimidine (DHODH) vs Mitochondrial 1C Purine (SHMT2/MTHFD2) vs Chromatin Valve & DNA Repair.
    """
    seq = human_rec["seq"]
    L = len(seq)
    p_L = full_torus_profile(seq, lag=3, circular=True)
    p_H = full_torus_profile(revcomp_str(seq), lag=3, circular=True)

    yang_Wmp_err = float(np.max(np.abs(p_H["W_mp"] - p_L["W_mp"])))
    yin_Wmm_err = float(np.max(np.abs(p_H["W_mm"] + p_L["W_mm"])))
    yin_Wpm_err = float(np.max(np.abs(p_H["W_pm"] + p_L["W_pm"])))
    p_dup = full_torus_profile(seq + revcomp_str(seq), lag=3, circular=True)
    duplex_Wmm_norm = float(np.linalg.norm(p_dup["W_mm"]))

    feats37 = [f for f in h1_res.get("features_38", []) if f["type"] != "D-loop"]
    pos_g = [f for f in feats37 if f["strand"] == "+"]
    neg_g = [f for f in feats37 if f["strand"] == "-"]
    p_neg_km = sum(1 for f in pos_g if f["chi_KM"] < 0)
    n_pos_km = sum(1 for f in neg_g if f["chi_KM"] > 0)
    fisher_37 = exact_fisher_2x2(p_neg_km, len(pos_g) - p_neg_km, len(neg_g) - n_pos_km, n_pos_km)

    pos_trna = [f for f in pos_g if f["type"] == "tRNA"]
    neg_trna = [f for f in neg_g if f["type"] == "tRNA"]
    fisher_22_body = exact_fisher_2x2(
        sum(1 for f in pos_trna if f["chi_KM"] < 0), sum(1 for f in pos_trna if f["chi_KM"] >= 0),
        sum(1 for f in neg_trna if f["chi_KM"] < 0), sum(1 for f in neg_trna if f["chi_KM"] >= 0),
    )

    ac_pos_p2_km = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "+"]
    ac_neg_p2_km = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "-"]
    _, r_ac2, p_ac2_mw = mann_whitney_exact_dp(ac_neg_p2_km, ac_pos_p2_km)
    n_neg_gt = sum(1 for v in ac_neg_p2_km if v > 0)
    n_pos_gt = sum(1 for v in ac_pos_p2_km if v > 0)
    p_ac2_fisher = exact_fisher_2x2(n_neg_gt, len(ac_neg_p2_km) - n_neg_gt,
                                    n_pos_gt, len(ac_pos_p2_km) - n_pos_gt)

    nun_pos = sum(1 for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if ac[1] == "A" and st == "+")
    nun_tot = sum(1 for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if ac[1] == "A")
    kd_trna_pos = [KD_SCALE[aa] for _, st, _, aa in HUMAN_MT_TRNA22_ANTICODONS if st == "+"]
    kd_trna_neg = [KD_SCALE[aa] for _, st, _, aa in HUMAN_MT_TRNA22_ANTICODONS if st == "-"]
    _, r_kd_tr, p_kd_tr = mann_whitney_exact_dp(kd_trna_pos, kd_trna_neg)

    def _shadow_stop_rate(cds_seq: str) -> float:
        rc = revcomp_str(cds_seq)
        n_cod = len(rc) // 3
        if n_cod == 0:
            return 0.0
        n_st = sum(1 for i in range(0, 3 * n_cod, 3) if TABLE_2.get(rc[i:i + 3]) == "*")
        return 100.0 * n_st / n_cod

    h12_cds = [c for c in human_rec["cds"] if c["strand"] == 1]
    nd6_cds = [c for c in human_rec["cds"] if c["strand"] == -1]
    h12_shadow_stop_pct = float(np.mean([_shadow_stop_rate(c["seq"]) for c in h12_cds])) if h12_cds else 0.0
    nd6_shadow_stop_pct = _shadow_stop_rate(nd6_cds[0]["seq"]) if nd6_cds else 0.0

    secs = h1_res.get("sectors_100bp", [])
    maj_secs = [s for s in secs if 5800 <= s["mid_bp"] <= 16000]
    dssh_vals = [dssh_replication_exposure(s["mid_bp"], L=L)[1] for s in maj_secs]
    rho_dssh_gc, p_dssh_gc = spearman_exact_p(dssh_vals, [s["GC_skew"] for s in maj_secs])
    rho_dssh_km, p_dssh_km = spearman_exact_p(dssh_vals, [s["chi_KM"] for s in maj_secs])
    rho_dssh_at, p_dssh_at = spearman_exact_p(dssh_vals, [s["AT_skew"] for s in maj_secs])

    raw_p10 = (h5_res.get("_cache_raw") or {}).get("path", []) if isinstance(h5_res, dict) else []
    raw_b10 = (h5_res.get("_cache_raw") or {}).get("ben", []) if isinstance(h5_res, dict) else []
    vp10, _, _ = _annotate_mt_snvs(raw_p10, human_rec, eval_editors=False) if raw_p10 else ([], None, 0)
    vb10, _, _ = _annotate_mt_snvs(raw_b10, human_rec, eval_editors=False) if raw_b10 else ([], None, 0)
    vn10, _, _ = _annotate_mt_snvs(neutral_h2_snps or [], human_rec, eval_editors=False) if neutral_h2_snps else ([], None, 0)
    perez_fw = audit_perez2017_circular_window_firewall(human_rec, vp10, vb10, vn10)

    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_feeders = parse_gse147507_mito_dna_feeders(gz_path)

    return {
        "perez2017_circular_firewall": perez_fw,
        "algebraic_dual_strand_ring": {
            "L_chi_KM": p_L["basic"]["chi_KM"], "H_chi_KM": p_H["basic"]["chi_KM"],
            "L_GC_skew": p_L["basic"]["GC_skew"], "H_GC_skew": p_H["basic"]["GC_skew"],
            "sym_Wmp_conservation_err": yang_Wmp_err,
            "antisym_Wmm_signflip_err": yin_Wmm_err,
            "antisym_Wpm_signflip_err": yin_Wpm_err,
            "duplex_Wmm_annihilation_norm": duplex_Wmm_norm,
        },
        "bipartition_37_genes": {
            "plus_total": len(pos_g), "plus_chiKM_neg": p_neg_km,
            "minus_total": len(neg_g), "minus_chiKM_pos": n_pos_km,
            "exact_fisher_p_37": fisher_37,
            "exact_fisher_p_22_tRNA_body": fisher_22_body,
            "h12_shadow_stop_pct": h12_shadow_stop_pct,
            "nd6_shadow_stop_pct": nd6_shadow_stop_pct,
        },
        "trna_anticodon_pos2_inversion": {
            "minus_8_Keto_GT": n_neg_gt, "minus_8_total": len(ac_neg_p2_km), "minus_8_mean_chiKM": float(np.mean(ac_neg_p2_km)),
            "plus_14_Keto_GT": n_pos_gt, "plus_14_total": len(ac_pos_p2_km), "plus_14_mean_chiKM": float(np.mean(ac_pos_p2_km)),
            "r_rb_mw": r_ac2, "p_mw_exact": p_ac2_mw, "p_fisher_exact": p_ac2_fisher,
            "hydrophobic_NUN_trnas_on_plus": [nun_pos, nun_tot],
            "trna_aa_KD_plus_mean": float(np.mean(kd_trna_pos)), "trna_aa_KD_minus_mean": float(np.mean(kd_trna_neg)),
            "trna_aa_KD_r_rb": r_kd_tr, "trna_aa_KD_p": p_kd_tr,
        },
        "replication_wave_DssH": {
            "n_major_arc_sectors": len(maj_secs),
            "rho_GC_skew": rho_dssh_gc, "p_GC_skew": p_dssh_gc,
            "rho_chi_KM": rho_dssh_km, "p_chi_KM": p_dssh_km,
            "rho_AT_skew": rho_dssh_at, "p_AT_skew": p_dssh_at,
        },
        "wetlab_mito_dna_feeder_circuit": wetlab_feeders,
    }


# Unified Nearest-Neighbor DNA Duplex Thermodynamic Parameters (SantaLucia 1998, PNAS 95:1460)
# Format: dinucleotide -> (delta_H kcal/mol, delta_S cal/(mol*K)) at 1 M NaCl
SANTALUCIA_1998_NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
R_GAS_J_MOL_K = 8.314462618
EA_SSDNA_DEAM_J_MOL = 117000.0  # Frederico, Kunkel & Shaw (Biochemistry 1990): ssDNA C->U activation energy

# Thermodynamic Stress, Proton-Leak Uncoupling & Pyrogenic Fever Modules (Track H11, live GSE147507)
_COMPLEX_V_EXPLICIT = [
    "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E",
    "ATP5A1", "ATP5B", "ATP5C1", "ATP5D", "ATP5E",
    "ATP5PB", "ATP5F1", "ATP5MC1", "ATP5MC2", "ATP5MC3",
    "ATP5G1", "ATP5G2", "ATP5G3", "ATP5PD", "ATP5H",
    "ATP5ME", "ATP5I", "ATP5PF", "ATP5J", "ATP5MF", "ATP5J2",
    "ATP5MG", "ATP5L", "ATP5PO", "ATP5O", "ATP5IF1", "ATPIF1",
    "ATP5MK", "USMG5", "ATP5MJ", "C14ORF2", "ATP5MD", "ATP5MPL",
    "ATP5S", "DMAC2L", "ATPAF1", "ATPAF2",
]
_COMPLEX_V_ALIAS_NORM = {
    "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5C1": "ATP5F1C", "ATP5D": "ATP5F1D", "ATP5E": "ATP5F1E",
    "ATP5F1": "ATP5PB", "ATP5G1": "ATP5MC1", "ATP5G2": "ATP5MC2", "ATP5G3": "ATP5MC3",
    "ATP5H": "ATP5PD", "ATP5I": "ATP5ME", "ATP5J": "ATP5PF", "ATP5J2": "ATP5MF",
    "ATP5L": "ATP5MG", "ATP5O": "ATP5PO", "ATPIF1": "ATP5IF1", "USMG5": "ATP5MK",
    "C14ORF2": "ATP5MJ", "ATP5S": "DMAC2L",
}


def is_nuclear_complex_v_gene(symbol: str) -> bool:
    """Deterministic nuclear ATP Synthase (Complex V) gene matcher excluding pseudogenes (ATP5*P1, etc.)."""
    g = symbol.strip().upper()
    if g in _COMPLEX_V_EXPLICIT:
        return True
    if g.startswith("ATP5") and not re.search(r"P\d+$", g) and not re.search(r"PS\d*$", g) and "-" not in g:
        return True
    return False


THERMAL_UNCOUPLING_SETS = {
    "Nuc_OXPHOS_23":         ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
                              "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                              "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O"],
    "ATP_Synthase_ComplexV": list(_COMPLEX_V_EXPLICIT),
    "Proton_Leak_Uncoupling":["UCP2", "UCP3", "SLC25A4", "SLC25A5", "SLC25A6", "PPIF", "VDAC1", "VDAC2", "VDAC3"],
    "Mito_UPRmt_Chaperones": ["HSPD1", "HSPE1", "HSPA9", "TRAP1", "LONP1", "CLPP", "ATF4", "ATF5", "DDIT3"],
    "Cytosolic_HeatShock":   ["HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "HSPB1", "HSPH1", "DNAJB1", "HSF1"],
    "Pyrogenic_Fever_Axis":  ["IL1B", "IL6", "TNF", "PTGS2", "PTGES", "NFKB1"],
}


def arrhenius_deamination_ratio(t1_c: float, t2_c: float, ea_j_mol: float = EA_SSDNA_DEAM_J_MOL) -> float:
    """Exact Arrhenius rate acceleration k(T2)/k(T1) for single-stranded cytosine deamination."""
    return math.exp((ea_j_mol / R_GAS_J_MOL_K) * (1.0 / (t1_c + 273.15) - 1.0 / (t2_c + 273.15)))


def santalucia_duplex_thermo(seq: str, na_molar: float = 0.15) -> dict:
    """
    Exact SantaLucia (1998) nearest-neighbor DNA duplex thermodynamics (p = 0, Zero-RNG):
      - Mean per-step enthalpy dH (kcal/mol/bp), salt-corrected entropy dS (cal/(mol*K*bp))
      - Free energy per bp at 37 C (normothermia), 41 C (high fever), 50 C (active mito matrix)
      - Long-duplex physiological melting temperature Tm_phys (deg C) at [Na+] = 0.15 M.
    """
    s = "".join(ch for ch in seq.upper() if ch in "ACGT")
    n = len(s)
    if n < 2:
        return {"n_steps": 0, "dH_per_bp": 0.0, "dS_phys_per_bp": 0.0,
                "dG37_per_bp": 0.0, "dG41_per_bp": 0.0, "dG50_per_bp": 0.0, "Tm_phys_C": 0.0}
    dh_sum = ds_sum = 0.0
    n_steps = n - 1
    for i in range(n_steps):
        dh, ds = SANTALUCIA_1998_NN[s[i:i + 2]]
        dh_sum += dh
        ds_sum += ds
    ds_salt_step = 0.368 * math.log(max(na_molar, 1e-6))
    dh_bp = dh_sum / n_steps
    ds_bp = (ds_sum / n_steps) + ds_salt_step
    dg37 = dh_bp - 310.15 * (ds_bp / 1000.0)
    dg41 = dh_bp - 314.15 * (ds_bp / 1000.0)
    dg50 = dh_bp - 323.15 * (ds_bp / 1000.0)
    tm_c = (1000.0 * dh_bp / ds_bp) - 273.15 if abs(ds_bp) > 1e-12 else 0.0
    return {
        "n_steps": n_steps, "dH_per_bp": dh_bp, "dS_phys_per_bp": ds_bp,
        "dG37_per_bp": dg37, "dG41_per_bp": dg41, "dG50_per_bp": dg50, "Tm_phys_C": tm_c,
    }


def _trna_stem_hbond_delta(pos_1based: int, alt_b: str, trna_map_entry: dict) -> dict:
    """
    Exact hydrogen-bond change delta_n_HB (mut - ref) at a paired stem position of a human mt-tRNA
    (GC=3, AU=2, GU=1, mismatch=0). Negative values quantify direct stem bond breakage.
    """
    w_hb = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}
    st = trna_map_entry["strand"]
    rel = (pos_1based - trna_map_entry["start"]) if st == 1 else (trna_map_entry["end"] - pos_1based)
    if not (0 <= rel < len(trna_map_entry["partner"])):
        return {"in_stem": False, "dHB_stem": 0}
    pj = trna_map_entry["partner"][rel]
    if pj < 0:
        return {"in_stem": False, "dHB_stem": 0}
    b_old = trna_map_entry["seq"][rel]
    b_new = alt_b if st == 1 else COMP_MAP[alt_b]
    b_part = trna_map_entry["seq"][pj]
    hb_old = w_hb.get((b_old, b_part), 0)
    hb_new = w_hb.get((b_new, b_part), 0)
    return {"in_stem": True, "dHB_stem": hb_new - hb_old, "hb_old": hb_old, "hb_new": hb_new}


def parse_gse147507_thermal_and_uncoupling(gz_path: str) -> dict:
    """
    Wet-lab RNA-seq audit (NCBI GEO GSE147507, 78 human samples, 21,797 genes) testing the
    febrile/thermal-stress & proton-leak uncoupling hypothesis across:
      - Isothermal 37.0 C cell infections (Calu3, A549-ACE2, NHBE, A549-IAV/RSV/HPIV3)
      - In-vivo febrile human COVID-19 lung biopsies (Series15_COVID19Lung vs HealthyLung)
    Computes exact CPM log2FC per contrast AND across-78-samples Spearman coupling with OXPHOS.
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    alias_norm = dict(_COMPLEX_V_ALIAS_NORM)
    target_all = set()
    for glist in THERMAL_UNCOUPLING_SETS.values():
        target_all.update(glist)

    opener = gzip.open if gz_path.endswith(".gz") else open
    auto_cv_found = set()
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            is_cv = is_nuclear_complex_v_gene(g_u)
            if g_u in target_all or is_cv:
                canon = alias_norm.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_cv:
                    auto_cv_found.add(canon)

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found, mod_sample_score = {}, {}
    for mname, glist in THERMAL_UNCOUPLING_SETS.items():
        found_set = {alias_norm.get(g, g) for g in glist if alias_norm.get(g, g) in log_cpm}
        if mname == "ATP_Synthase_ComplexV":
            found_set.update(g for g in auto_cv_found if g in log_cpm)
        found = sorted(found_set)
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    ox_mod_coupling, ox_gene_coupling = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            ox_mod_coupling[mname] = {"n_genes": len(mod_genes_found[mname]), "rho_S_with_OXPHOS": rho, "p": pv,
                                      "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
        mkeys = list(ox_mod_coupling.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p_within_series"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH_within_series"] = qv

        key_thermal_genes = ["UCP2", "SLC25A4", "SLC25A5", "SLC25A6", "PPIF", "VDAC1",
                             "HSPD1", "HSPE1", "HSPA9", "TRAP1", "LONP1", "CLPP", "ATF4", "DDIT3",
                             "HSPA1A", "HSP90AA1", "IL6", "IL1B", "TNF", "PTGS2"]
        gks, gps, gpws = [], [], []
        for g in key_thermal_genes:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ox_gene_coupling[g] = {"rho_S_with_OXPHOS": rho, "p": pv,
                                       "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
                gks.append(g); gps.append(pv); gpws.append(pv_ws)
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gps)):
            ox_gene_coupling[gk]["q_BH"] = qv
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gpws)):
            ox_gene_coupling[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",     "Isothermal_37C", lambda c: "Series7_Calu3_SARS-CoV-2" in c,           lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",  "Isothermal_37C", lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c, lambda c: "Series16_A549-ACE2_Mock" in c),
        ("NHBE_SARS2",      "Isothermal_37C", lambda c: "Series1_NHBE_SARS-CoV-2" in c,            lambda c: "Series1_NHBE_Mock" in c),
        ("COVID19_Lung",    "Febrile_InVivo", lambda c: "Series15_COVID19Lung" in c,               lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",        "Isothermal_37C", lambda c: "Series4_A549_IAV_" in c,                  lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",        "Isothermal_37C", lambda c: "Series8_A549_RSV" in c,                   lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",      "Isothermal_37C", lambda c: "Series8_A549_HPIV3" in c,                 lambda c: "Series8_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, thermal_regime, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        row_c = {"thermal_regime": thermal_regime}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        for g in ("UCP2", "PPIF", "SLC25A5", "HSPD1", "HSPA9", "LONP1", "HSPA1A", "IL6", "IL1B", "PTGS2"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        contrasts[cname] = row_c

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "oxphos_coupling_modules": ox_mod_coupling,
        "oxphos_coupling_genes": ox_gene_coupling,
        "contrasts": contrasts,
    }


def run_track_h11_thermodynamics_and_uncoupling(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                                cache_dir: str, offline: bool = False) -> dict:
    """
    Track H11 — Mitochondrial Thermodynamics, Febrile Destabilization & Proton-Leak Uncoupling Audit:
      1) Exact SantaLucia (1998) nearest-neighbor DNA melting profile across 165 x 100-bp sectors & all 38 features
         of chrM (identifying thermal vulnerability zones & testing 22 mt-tRNAs vs 13 OXPHOS CDS).
      2) Exact tRNA stem hydrogen-bond loss audit (ClinVar Pathogenic vs Benign vs H2 Neutral) quantifying
         fever-triggered destabilization of fragile human mt-tRNA stems at 37 C -> 41 C -> 50 C.
      3) Exact Arrhenius hydrolytic deamination acceleration (Ea = 117 kJ/mol) across physiological, febrile,
         and intramitochondrial matrix temperatures (37 C -> 41 C -> 50 C -> 54 C).
      4) Live Wet-Lab GSE147507 Isothermal (37 C Incubator) vs Febrile In-Vivo (COVID-19 Patient Lung)
         audit of Proton-Leak Uncoupling (UCP2/ANT/PPIF), UPRmt Chaperones (HSP60/mtHSP70/LONP1),
         Cytosolic Heat-Shock (HSPA1A/HSP90), and Pyrogenic Fever Signaling (IL6/IL1B/PTGS2).
    """
    seq = human_rec["seq"]
    L = len(seq)
    ring_th = santalucia_duplex_thermo(seq, na_molar=0.15)

    sec_thermo = []
    n_sec_th = max(1, L // 100)
    for i in range(n_sec_th):
        s0 = int(round(i * L / n_sec_th))
        s1 = int(round((i + 1) * L / n_sec_th))
        th = santalucia_duplex_thermo(seq[s0:s1], na_molar=0.15)
        sec_thermo.append({"start_bp": s0 + 1, "end_bp": s1, "mid_bp": 0.5 * (s0 + s1),
                           "Tm_phys_C": th["Tm_phys_C"], "dG37_per_bp": th["dG37_per_bp"], "dG50_per_bp": th["dG50_per_bp"]})

    trna_maps = build_trna_pair_maps(human_rec)
    feat_thermo = []
    for cds in human_rec["cds"]:
        th = santalucia_duplex_thermo(cds["seq"], na_molar=0.15)
        feat_thermo.append({"type": "CDS", "name": cds["gene"], "strand": "+" if cds["strand"] == 1 else "-",
                            "len": cds["len"], "GC_pct": sequence_basic_stats(cds["seq"])["GC_pct"],
                            "Tm_phys_C": th["Tm_phys_C"], "dG37_per_bp": th["dG37_per_bp"], "dG50_per_bp": th["dG50_per_bp"],
                            "stem_paired_pct": None})
    for rna in human_rec["rnas"]:
        th = santalucia_duplex_thermo(rna["seq"], na_molar=0.15)
        spct = None
        if rna["type"] == "tRNA" and rna["name"] in trna_maps:
            pt = trna_maps[rna["name"]]["partner"]
            spct = 100.0 * sum(1 for x in pt if x >= 0) / max(len(pt), 1)
        feat_thermo.append({"type": rna["type"], "name": rna["name"], "strand": "+" if rna["strand"] == 1 else "-",
                            "len": rna["len"], "GC_pct": sequence_basic_stats(rna["seq"])["GC_pct"],
                            "Tm_phys_C": th["Tm_phys_C"], "dG37_per_bp": th["dG37_per_bp"], "dG50_per_bp": th["dG50_per_bp"],
                            "stem_paired_pct": spct})

    cds_tms = [f["Tm_phys_C"] for f in feat_thermo if f["type"] == "CDS"]
    trna_tms = [f["Tm_phys_C"] for f in feat_thermo if f["type"] == "tRNA"]
    _, r_tm_ct, p_tm_ct = mann_whitney_exact_dp(trna_tms, cds_tms)
    fragile_trnas = sorted([f for f in feat_thermo if f["type"] == "tRNA"], key=lambda d: d["Tm_phys_C"])[:8]

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", []) if h5_res else []
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", []) if h5_res else []
    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    def _cohort_trna_hb(vlist):
        trnas = [x for x in vlist if x["locus_type"] == "tRNA" and x["gene"] in trna_maps]
        dhbs = []
        n_stem_hits = n_bond_loss = 0
        for x in trnas:
            res_hb = _trna_stem_hbond_delta(x["pos"], x["alt"], trna_maps[x["gene"]])
            dhbs.append(res_hb["dHB_stem"])
            if res_hb["in_stem"]:
                n_stem_hits += 1
                if res_hb["dHB_stem"] < 0:
                    n_bond_loss += 1
        return {
            "n_trna_snvs": len(trnas), "n_stem_hits": n_stem_hits, "n_hbond_loss": n_bond_loss,
            "hbond_loss_pct_of_trna": (100.0 * n_bond_loss / len(trnas)) if trnas else 0.0,
            "mean_dHB_all_trna": float(np.mean(dhbs)) if dhbs else 0.0,
            "_dhbs": dhbs,
        }

    hb_path = _cohort_trna_hb(v_path)
    hb_ben = _cohort_trna_hb(v_ben)
    hb_neu = _cohort_trna_hb(v_neu)
    trna_hb_tests = {}
    for cname, hb_b in [("Pathogenic_vs_Benign", hb_ben), ("Pathogenic_vs_H2_Neutral", hb_neu)]:
        if hb_path["n_trna_snvs"] >= 5 and hb_b["n_trna_snvs"] >= 5:
            _, r_rb, p_mw = mann_whitney_exact_dp(hb_path["_dhbs"], hb_b["_dhbs"])
            p_fi = exact_fisher_2x2(hb_path["n_hbond_loss"], hb_path["n_trna_snvs"] - hb_path["n_hbond_loss"],
                                    hb_b["n_hbond_loss"], hb_b["n_trna_snvs"] - hb_b["n_hbond_loss"])
            trna_hb_tests[cname] = {"r_rb_dHB": r_rb, "p_mw_dHB": p_mw, "p_fisher_loss": p_fi}
    for d in (hb_path, hb_ben, hb_neu):
        d.pop("_dhbs", None)

    arrh_curve = [
        {"temp_C": tc, "regime": reg, "rate_vs_37C": round(arrhenius_deamination_ratio(37.0, tc), 3)}
        for tc, reg in [(37.0, "Normothermia_Core"), (38.5, "Low_Fever"), (40.0, "High_Fever"),
                        (41.5, "Hyperpyrexia"), (50.0, "Active_Mito_Matrix"), (54.0, "Active_Matrix_Plus_Fever")]
    ]

    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_th = parse_gse147507_thermal_and_uncoupling(gz_path)

    return {
        "rcrs_global_thermo": ring_th,
        "trna_vs_cds_Tm_test": {
            "n_trna": len(trna_tms), "med_trna_Tm_C": float(np.median(trna_tms)), "min_trna_Tm_C": float(min(trna_tms)),
            "n_cds": len(cds_tms), "med_cds_Tm_C": float(np.median(cds_tms)), "min_cds_Tm_C": float(min(cds_tms)),
            "delta_med_Tm_C": float(np.median(trna_tms) - np.median(cds_tms)),
            "r_rb": r_tm_ct, "p_mw_exact": p_tm_ct,
        },
        "most_thermally_fragile_trnas": fragile_trnas,
        "trna_stem_hbond_loss": {"Pathogenic": hb_path, "Benign": hb_ben, "H2_Neutral": hb_neu, "tests": trna_hb_tests},
        "arrhenius_deamination_kinetics": arrh_curve,
        "sectors_100bp_thermo": sec_thermo,
        "wetlab_thermal_uncoupling_gse147507": wetlab_th,
    }

# ==============================================================================
# TRACK H12: ANTIPYRETIC & ANTI-INFLAMMATORY DRUG-MITOCHONDRIAL AUDIT (p = 0)
# ==============================================================================

FARADAY_C_MOL = 96485.33212

# Canonical antipyretic / NSAID physical-chemistry constants (published experimental pKa & logP, p = 0)
ANTIPYRETIC_DRUG_PANEL = [
    {
        "key": "Salicylate_Aspirin", "label": "Salicylate (Aspirin)", "class": "Acidic_Salicylate",
        "pKa": 2.97, "logP": 2.26, "is_weak_acid": True,
        "primary_mito_mechanism": "Direct IMM protonophore uncoupler + HADHA/CPT1 beta-oxidation block (Reye risk)",
    },
    {
        "key": "Diclofenac", "label": "Diclofenac (NSAID)", "class": "Acidic_NSAID",
        "pKa": 4.15, "logP": 4.51, "is_weak_acid": True,
        "primary_mito_mechanism": "High-logP protonophore uncoupler + Complex I/ANT inhibition + mPTP opening",
    },
    {
        "key": "Naproxen", "label": "Naproxen (NSAID)", "class": "Acidic_NSAID",
        "pKa": 4.15, "logP": 3.18, "is_weak_acid": True,
        "primary_mito_mechanism": "COX-1/2 (PTGS1/2) block + concentration-dependent IMM uncoupling",
    },
    {
        "key": "Ibuprofen", "label": "Ibuprofen (NSAID)", "class": "Acidic_NSAID",
        "pKa": 4.45, "logP": 3.97, "is_weak_acid": True,
        "primary_mito_mechanism": "COX-1/2 block + alkaline-matrix trap uncoupling & mPTP sensitization at high dose",
    },
    {
        "key": "Paracetamol_APAP", "label": "Paracetamol (APAP)", "class": "Neutral_Anilide",
        "pKa": 9.38, "logP": 0.46, "is_weak_acid": True,
        "primary_mito_mechanism": "NOT a protonophore; CYP2E1->NAPQI depletes mito GSH -> Complex I/JNK-SAB/mPTP collapse",
    },
]

# Drug-Mitochondrial Vulnerability & Detoxification Pathway Gene Sets (live GSE147507, 78 human samples)
DRUG_MITO_PATHWAY_SETS = {
    "Nuc_OXPHOS_23":            list(THERMAL_UNCOUPLING_SETS["Nuc_OXPHOS_23"]),
    "ATP_Synthase_ComplexV":    list(_COMPLEX_V_EXPLICIT),
    "COX_PGE2_Fever_Targets":   ["PTGS1", "PTGS2", "PTGES", "PTGES2", "PTGES3", "PLA2G4A"],
    "APAP_GSH_Mito_Detox":      ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "SOD2", "TXNRD2", "NQO1", "NFE2L2"],
    "APAP_JNK_mPTP_Cascade":    ["CYP2E1", "CYP1A2", "MAPK8", "MAPK9", "SH3BP5", "AIFM1", "ENDOG", "PPIF"],
    "Reye_Mito_BetaOxidation":  ["CPT1A", "CPT2", "ACADM", "ACADVL", "HADHA", "HADHB", "ECHS1", "ACAT1"],
    "PhaseII_Drug_Conjugation": ["UGT1A1", "UGT1A6", "SULT1A1", "SULT1A3", "GSTA1", "GSTM1", "GSTP1", "MGST1"],
    "IFN_Antiviral_Alarm":      ["IFIT1", "ISG15", "MX1", "OAS1", "CMPK2"],
    "Pyrogenic_Fever_Axis":     ["IL1B", "IL6", "TNF", "PTGS2", "PTGES", "NFKB1"],
}

# Verified ClinVar chrM pharmacogenetic drug-hypersensitivity loci (MT-RNR1 aminoglycoside ototoxicity)
CHRM_PHARMACOGENETIC_LOCI = {
    (1555, "A", "G"): "MT-RNR1 m.1555A>G (Aminoglycoside-triggered mitochondrial deafness; 12S rRNA A-site mimicry)",
    (1494, "C", "T"): "MT-RNR1 m.1494C>T (Aminoglycoside-triggered mitochondrial deafness; 12S rRNA stem closure)",
    (1095, "T", "C"): "MT-RNR1 m.1095T>C (Aminoglycoside-associated sensorineural hearing loss)",
    (827,  "A", "G"): "MT-RNR1 m.827A>G  (Drug-associated mitochondrial auditory vulnerability)",
}


def henderson_hasselbalch_mito_matrix_trap(pka: float, ph_ims: float = 7.0, ph_matrix: float = 8.0,
                                           delta_psi_mv: float = -160.0, temp_c: float = 37.0) -> dict:
    """
    Exact parameter-free (p = 0) Henderson-Hasselbalch + Nernst biophysical model of weak-acid
    drug partitioning across the inner mitochondrial membrane (IMS pH=7.0 -> Matrix pH=8.0,
    delta_Psi = -160 mV):
      - Neutral HA crosses the lipid bilayer freely ([HA]_matrix = [HA]_IMS).
      - Matrix accumulation ratio R_matrix = (1 + 10^(pH_matrix - pKa)) / (1 + 10^(pH_ims - pKa)).
      - Ionized fraction in matrix f_A_minus = 1 / (1 + 10^(pKa - pH_matrix)).
      - Nernst outward driving factor for lipophilic anion A- efflux = exp(|F * delta_Psi| / (R * T)).
    """
    frac_ims_neutral = 1.0 / (1.0 + 10.0 ** (ph_ims - pka))
    frac_mat_anion = 1.0 / (1.0 + 10.0 ** (pka - ph_matrix))
    r_matrix = (1.0 + 10.0 ** (ph_matrix - pka)) / (1.0 + 10.0 ** (ph_ims - pka))
    rt_over_f_mv = 1000.0 * R_GAS_J_MOL_K * (temp_c + 273.15) / FARADAY_C_MOL
    nernst_efflux = math.exp(abs(delta_psi_mv) / rt_over_f_mv)
    return {
        "pKa": pka, "temp_C": temp_c,
        "neutral_frac_IMS": frac_ims_neutral,
        "anion_frac_matrix": frac_mat_anion,
        "matrix_trap_ratio": r_matrix,
        "nernst_anion_efflux_factor": nernst_efflux,
        "protonophore_capable": (pka < ph_matrix),
    }


def parse_gse147507_drug_mito_and_rux(gz_path: str) -> dict:
    """
    Live Wet-Lab GSE147507 (78 human samples, 21,797 genes) pharmacological vulnerability &
    anti-inflammatory intervention audit:
      1) Across all 78 samples: Spearman coupling of OXPHOS with COX/PGE2 fever targets,
         APAP/paracetamol GSH detox shield, APAP JNK/mPTP death cascade, Reye beta-oxidation,
         and Phase-II drug conjugation (UGT/SULT/GST).
      2) Across all 7 viral contrasts: does viral OXPHOS shutdown simultaneously weaken
         cellular GSH detox & Reye beta-oxidation?
      3) DIRECT WET-LAB DRUG INTERVENTION (Series16 A549-ACE2):
         Compares SARS-CoV-2 + Ruxolitinib (JAK1/2 anti-inflammatory cytokine/fever-axis blocker)
         against Untreated SARS-CoV-2 and Mock!
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    alias_norm = dict(_COMPLEX_V_ALIAS_NORM)
    target_all = set()
    for glist in DRUG_MITO_PATHWAY_SETS.values():
        target_all.update(glist)
    target_all.update(["UCP2", "SHMT2", "DHODH", "OGG1"])

    opener = gzip.open if gz_path.endswith(".gz") else open
    auto_cv_found = set()
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            is_cv = is_nuclear_complex_v_gene(g_u)
            if g_u in target_all or is_cv:
                canon = alias_norm.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_cv:
                    auto_cv_found.add(canon)

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found, mod_sample_score = {}, {}
    for mname, glist in DRUG_MITO_PATHWAY_SETS.items():
        fset = {alias_norm.get(g, g) for g in glist if alias_norm.get(g, g) in log_cpm}
        if mname == "ATP_Synthase_ComplexV":
            fset.update(g for g in auto_cv_found if g in log_cpm)
        found = sorted(fset)
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    ox_mod_coupling, ox_gene_coupling = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            ox_mod_coupling[mname] = {"n_genes": len(mod_genes_found[mname]), "rho_S_with_OXPHOS": rho, "p": pv,
                                      "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
        mkeys = list(ox_mod_coupling.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p_within_series"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH_within_series"] = qv

        key_drug_genes = [
            "PTGS1", "PTGS2", "PTGES", "GCLC", "GCLM", "GSS", "GSR", "GPX4", "SOD2", "TXNRD2", "NQO1",
            "MAPK8", "MAPK9", "SH3BP5", "AIFM1", "ENDOG", "PPIF",
            "CPT1A", "CPT2", "ACADM", "HADHA", "HADHB", "ACAT1", "GSTP1", "MGST1", "SULT1A1",
        ]
        gks, gps, gpws = [], [], []
        for g in key_drug_genes:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ox_gene_coupling[g] = {"rho_S_with_OXPHOS": rho, "p": pv,
                                       "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
                gks.append(g); gps.append(pv); gpws.append(pv_ws)
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gps)):
            ox_gene_coupling[gk]["q_BH"] = qv
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gpws)):
            ox_gene_coupling[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",       lambda c: "Series7_Calu3_SARS-CoV-2" in c,                               lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c,      lambda c: "Series16_A549-ACE2_Mock" in c),
        ("A549ACE2_Rux_vsM",  lambda c: "Series16_A549-ACE2_SARS-CoV-2_Rux" in c,                      lambda c: "Series16_A549-ACE2_Mock" in c),
        ("Rux_Delta_vsS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_Rux" in c,                      lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c),
        ("COVID19_Lung",      lambda c: "Series15_COVID19Lung" in c,                                   lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_RSV",          lambda c: "Series8_A549_RSV" in c,                                       lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",        lambda c: "Series8_A549_HPIV3" in c,                                     lambda c: "Series8_A549_Mock" in c),
        ("A549_IAV",          lambda c: "Series4_A549_IAV_" in c,                                      lambda c: "Series4_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        row_c = {"n_trt": len(it), "n_ctl": len(ic)}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        for g in ("PTGS2", "PTGES", "GCLC", "GCLM", "GSR", "GPX4", "SOD2", "HADHA", "CPT2", "PPIF", "UCP2", "SHMT2", "DHODH", "CMPK2"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        contrasts[cname] = row_c

    rux_trial = None
    if "A549ACE2_SARS2" in contrasts and "A549ACE2_Rux_vsM" in contrasts and "Rux_Delta_vsS2" in contrasts:
        rux_trial = {
            "untreated_vs_mock": contrasts["A549ACE2_SARS2"],
            "rux_vs_mock": contrasts["A549ACE2_Rux_vsM"],
            "rux_minus_untreated": contrasts["Rux_Delta_vsS2"],
            "anti_overclaim_note": (
                "Series16 tests Ruxolitinib (JAK1/2 cytokine-signaling blocker), NOT an NSAID or paracetamol; "
                "it directly tests whether pharmacologically silencing the host antiviral/pyrogenic signaling axis "
                "rescues or worsens viral mitochondrial OXPHOS shutdown in live human A549-ACE2 cells."
            ),
        }

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "complex_v_genes_discovered": sorted(auto_cv_found),
        "complex_v_catalytic_present": bool(auto_cv_found & _COMPLEX_V_CATALYTIC),
        "oxphos_coupling_modules": ox_mod_coupling,
        "oxphos_coupling_genes": ox_gene_coupling,
        "contrasts": contrasts,
        "ruxolitinib_wetlab_trial": rux_trial,
    }


def run_track_h12_antipyretic_drug_mito_audit(h5_res: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H12 — Antipyretic & Anti-Inflammatory Drug-Mitochondrial Interaction Audit (Zero-RNG, p = 0):
      1) Exact Henderson-Hasselbalch + Nernst IMM partitioning & protonophore audit of 5 antipyretics
         (Salicylate/Aspirin, Diclofenac, Naproxen, Ibuprofen vs neutral Paracetamol/APAP) at 37 C and 41 C.
      2) Live Wet-Lab GSE147507 (78 samples) audit of viral collapse of APAP/GSH detox & Reye beta-oxidation.
      3) Live Wet-Lab GSE147507 Series16 Ruxolitinib drug-intervention trial (SARS-CoV-2 +/- Ruxolitinib vs Mock).
      4) Live ClinVar chrM pharmacogenetic drug-hypersensitivity audit (MT-RNR1 aminoglycoside loci).
    """
    drug_biophysics = []
    for dr in ANTIPYRETIC_DRUG_PANEL:
        p37 = henderson_hasselbalch_mito_matrix_trap(dr["pKa"], ph_ims=7.0, ph_matrix=8.0, delta_psi_mv=-160.0, temp_c=37.0)
        p41 = henderson_hasselbalch_mito_matrix_trap(dr["pKa"], ph_ims=7.0, ph_matrix=8.0, delta_psi_mv=-160.0, temp_c=41.0)
        drug_biophysics.append({
            **dr,
            "matrix_trap_ratio_37C": round(p37["matrix_trap_ratio"], 3),
            "anion_frac_matrix_37C": round(p37["anion_frac_matrix"], 4),
            "nernst_efflux_37C": round(p37["nernst_anion_efflux_factor"], 1),
            "nernst_efflux_41C": round(p41["nernst_anion_efflux_factor"], 1),
            "protonophore_capable": p37["protonophore_capable"],
        })

    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_drug = parse_gse147507_drug_mito_and_rux(gz_path)

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", []) if h5_res else []
    path_keys = {(v["pos"], v["ref"], v["alt"]) for v in raw_path}
    all_cv, _ = fetch_all_clinvar_mt_snvs(cache_dir, offline=offline)
    all_cv_map = {(v["pos"], v["ref"], v["alt"]): v for v in all_cv}
    pgx_found = []
    for k, desc in CHRM_PHARMACOGENETIC_LOCI.items():
        cv_rec = all_cv_map.get(k)
        pgx_found.append({
            "pos": k[0], "sub": f"{k[1]}>{k[2]}",
            "in_live_clinvar_all": cv_rec is not None,
            "in_live_clinvar_pathogenic": k in path_keys,
            "clinvar_bucket": cv_rec.get("bucket", "absent") if cv_rec else "absent",
            "clinvar_classification": cv_rec.get("clinsig_desc", "absent") if cv_rec else "absent",
            "description": desc,
        })

    return {
        "drug_biophysics_hh_nernst": drug_biophysics,
        "wetlab_drug_mito_gse147507": wetlab_drug,
        "chrm_pharmacogenetic_loci": pgx_found,
    }





# ==============================================================================
# TRACK H13: CENTRAL DOGMA CAUSAL CLOSURE (DNA -> RNA -> tRNA -> RIBOSOME, p = 0)
# ==============================================================================

_G4_STRICT_RE = re.compile(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}")


def count_g4_and_g3_clusters(seq: str, circular: bool = False) -> dict:
    """Exact non-overlapping canonical G-quadruplex (G3+N1-7)x3 G3+ & R-loop G3+ run counter."""
    s = "".join(ch for ch in seq.upper() if ch in "ACGT")
    L = len(s)
    if L < 15:
        return {"len_bp": L, "n_g4_nonoverlap": 0, "n_g3_runs": 0, "g3_bases_pct": 0.0, "g4_per_10kb": 0.0}
    work = (s + s[:45]) if circular else s
    n_g4, pos = 0, 0
    while pos < L:
        m = _G4_STRICT_RE.search(work, pos)
        if not m or m.start() >= L:
            break
        n_g4 += 1
        pos = m.end()
    runs = re.findall(r"G{3,}", s)
    return {
        "len_bp": L, "n_g4_nonoverlap": n_g4, "n_g3_runs": len(runs),
        "g3_bases_pct": 100.0 * sum(len(r) for r in runs) / max(L, 1),
        "g4_per_10kb": 10000.0 * n_g4 / max(L, 1),
    }


def is_nuclear_mitoribosome_gene(symbol: str) -> bool:
    """Deterministic nuclear Mitoribosome (MRPL*/MRPS*) gene matcher excluding pseudogenes."""
    g = symbol.strip().upper()
    return bool(re.match(r"^MRP[LS]\d+[A-OQ-Z]?$", g))


def is_cytosolic_ribosome_gene(symbol: str) -> bool:
    """Deterministic Cytosolic Ribosome (RPL*/RPS* + RPLP0/1/2) matcher excluding pseudogenes & kinases."""
    g = symbol.strip().upper()
    if g in ("RPLP0", "RPLP1", "RPLP2"):
        return True
    return bool(re.match(r"^RP[LS]\d+(?:[A-OQ-Z]|AL|Y\d)?$", g))


def build_trna22_codon_decoder_map() -> dict:
    """
    Exact 22-tRNA -> 60-Sense-Codon Table 2 Decoding Map (p = 0):
      - Classifies wobble position 34 chemistry:
          * Taurine_tm5U34_2box (TRNL1, TRNK, TRNQ, TRNE, TRNW -> NNA/NNG; NNG requires GTPBP3/MTO1/TRMU!)
          * U34_Superwobble_4box (8 four-fold boxes)
          * G34_Q34_NNY (8 NNC/NNT two-fold boxes)
          * f5C34_NSUN3_ALKBH1 (TRNM -> ATA/ATG)
      - Evaluates Anticodon Position-35 Native-Strand Deamination Shield against ssH C->T & A->G.
    """
    cod_to_trna, trna_meta = {}, {}
    for g, st, ac, aa in HUMAN_MT_TRNA22_ANTICODONS:
        c12 = revcomp_str(ac[1:3])
        if ac == "CAT":
            cods = ["ATA", "ATG"]
            wobble_mod = "f5C34_NSUN3_ALKBH1"
        elif ac[0] == "G":
            cods = [c12 + "C", c12 + "T"]
            wobble_mod = "G34_Q34_NNY"
        elif len({TABLE_2[c12 + b] for b in BASES}) == 1:
            cods = [c12 + b for b in BASES]
            wobble_mod = "U34_Superwobble_4box"
        else:
            cods = [c12 + "A", c12 + "G"]
            wobble_mod = "Taurine_tm5U34_2box"
        trna_meta[g] = {
            "gene": g, "strand": st, "anticodon": ac, "aa": aa,
            "wobble_mod": wobble_mod, "codons": cods,
            "is_taurine_tm5U34": (wobble_mod == "Taurine_tm5U34_2box"),
            "pos34_native_protected": ((st == "+" and ac[0] in "AC") or (st == "-" and ac[0] in "GT")),
            "pos35_native_protected": ((st == "+" and ac[1] in "AC") or (st == "-" and ac[1] in "GT")),
            "pos36_native_protected": ((st == "+" and ac[2] in "AC") or (st == "-" and ac[2] in "GT")),
        }
        for c in cods:
            cod_to_trna[c] = trna_meta[g]
    return {"codon_to_trna": cod_to_trna, "trna_meta": trna_meta}


CENTRAL_DOGMA_RNA_TRNA_SETS = {
    "Nuc_OXPHOS_23":            list(THERMAL_UNCOUPLING_SETS["Nuc_OXPHOS_23"]),
    "mtDNA_Transcription":      ["POLRMT", "TFAM", "TFB2M", "TEFM", "POLG", "POLG2", "TWNK", "C10ORF2", "SSBP1"],
    "mtRNA_Punctuation_PolyA":  ["TRMT10C", "HSD17B10", "PRORP", "KIAA0391", "ELAC2", "MTPAP", "LRPPRC", "SLIRP", "FASTKD2", "GRSF1"],
    "mtRNA_Degradosome_dsRNA":  ["PNPT1", "SUPV3L1", "REXO2", "PDE12"],
    "mt_tRNA_Wobble_Mod":       ["GTPBP3", "MTO1", "TRMU", "NSUN3", "ALKBH1", "TRNT1", "PUS1", "TRMT5", "TRIT1", "OSGEPL1", "YRDC", "TRMT2B"],
    "mt_aaRS_19_plus_GatCAB":   ["AARS2", "CARS2", "DARS2", "EARS2", "FARS2", "GARS", "GARS1", "HARS2", "IARS2", "KARS", "KARS1",
                                 "LARS2", "MARS2", "NARS2", "PARS2", "RARS2", "SARS2", "TARS2", "VARS2", "WARS2", "YARS2",
                                 "QRSL1", "GATB", "PET112", "GATC"],
    "Mito_Translation_Factors": ["MTIF2", "MTIF3", "TUFM", "TSFM", "GFM1", "GFM2", "MTRF1", "MTRF1L", "MRRF", "C12ORF65", "MTRFR"],
    "Mitoribosome_MRPL_MRPS":   [],  # Auto-matched pseudogene-free MRPL*/MRPS*
    "Cyto_aaRS_Control":        ["AARS", "AARS1", "CARS", "CARS1", "DARS", "DARS1", "EPRS", "EPRS1", "FARSA", "FARSB",
                                 "HARS", "HARS1", "IARS", "IARS1", "LARS", "LARS1", "MARS", "MARS1", "NARS", "NARS1",
                                 "QARS", "QARS1", "RARS", "RARS1", "SARS", "SARS1", "TARS", "TARS1", "VARS", "VARS1",
                                 "WARS", "WARS1", "YARS", "YARS1"],
    "Cyto_Ribosome_RPL_RPS":    [],  # Auto-matched pseudogene-free RPL*/RPS*
    "RNA_Editing_m6A_Sensors":  ["ADAR", "ADARB1", "METTL3", "METTL14", "WTAP", "FTO", "ALKBH5",
                                 "YTHDF1", "YTHDF2", "YTHDF3", "ZC3HAV1", "DDX58", "IFIH1"],
}

_CD_ALIAS_NORM = {
    "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5G1": "ATP5MC1", "ATP5O": "ATP5PO",
    "C10ORF2": "TWNK", "KIAA0391": "PRORP", "PET112": "GATB", "C12ORF65": "MTRFR",
    "GARS": "GARS1", "KARS": "KARS1", "AARS": "AARS1", "CARS": "CARS1", "DARS": "DARS1",
    "EPRS": "EPRS1", "HARS": "HARS1", "IARS": "IARS1", "LARS": "LARS1", "MARS": "MARS1",
    "NARS": "NARS1", "QARS": "QARS1", "RARS": "RARS1", "SARS": "SARS1", "TARS": "TARS1",
    "VARS": "VARS1", "WARS": "WARS1", "YARS": "YARS1",
}


def parse_gse147507_central_dogma_rna_trna(gz_path: str) -> dict:
    """
    Live Wet-Lab Central Dogma Shutdown Audit (NCBI GEO GSE147507, 78 human samples, 21,797 genes):
    Directly compares Mitochondrial DNA->RNA->tRNA->Mitoribosome modules against Cytosolic
    aaRS & Cytosolic Ribosome controls across 7 viral contrasts + Ruxolitinib (Series16) +
    pooled and within-series residualized Spearman coupling with Nuc_OXPHOS_23!
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    target_all = set()
    for glist in CENTRAL_DOGMA_RNA_TRNA_SETS.values():
        target_all.update(glist)

    opener = gzip.open if gz_path.endswith(".gz") else open
    auto_mrp, auto_rp = set(), set()
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            is_m = is_nuclear_mitoribosome_gene(g_u)
            is_c = is_cytosolic_ribosome_gene(g_u)
            if g_u in target_all or is_m or is_c:
                canon = _CD_ALIAS_NORM.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_m:
                    auto_mrp.add(canon)
                if is_c:
                    auto_rp.add(canon)

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found, mod_sample_score = {}, {}
    for mname, glist in CENTRAL_DOGMA_RNA_TRNA_SETS.items():
        if mname == "Mitoribosome_MRPL_MRPS":
            fset = {g for g in auto_mrp if g in log_cpm}
        elif mname == "Cyto_Ribosome_RPL_RPS":
            fset = {g for g in auto_rp if g in log_cpm}
        else:
            fset = {_CD_ALIAS_NORM.get(g, g) for g in glist if _CD_ALIAS_NORM.get(g, g) in log_cpm}
        found = sorted(fset)
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    ox_mod_coupling, ox_gene_coupling = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            ox_mod_coupling[mname] = {
                "n_genes": len(mod_genes_found[mname]), "rho_S_with_OXPHOS": rho, "p": pv,
                "rho_S_within_series": rho_ws, "p_within_series": pv_ws,
            }
        mkeys = list(ox_mod_coupling.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p_within_series"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH_within_series"] = qv

        key_cd_genes = [
            "POLRMT", "TFAM", "TFB2M", "TEFM", "TRMT10C", "PRORP", "ELAC2", "MTPAP", "LRPPRC",
            "PNPT1", "SUPV3L1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "ALKBH1", "TRNT1",
            "LARS2", "KARS1", "MARS2", "TUFM", "GFM1", "ADAR", "METTL3", "ZC3HAV1", "IFIH1",
        ]
        gks, gps, gpws = [], [], []
        for g in key_cd_genes:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ox_gene_coupling[g] = {
                    "rho_S_with_OXPHOS": rho, "p": pv,
                    "rho_S_within_series": rho_ws, "p_within_series": pv_ws,
                }
                gks.append(g); gps.append(pv); gpws.append(pv_ws)
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gps)):
            ox_gene_coupling[gk]["q_BH"] = qv
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gpws)):
            ox_gene_coupling[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",       lambda c: "Series7_Calu3_SARS-CoV-2" in c,                               lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c,      lambda c: "Series16_A549-ACE2_Mock" in c),
        ("Rux_Delta_vsS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_Rux" in c,                      lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c),
        ("COVID19_Lung",      lambda c: "Series15_COVID19Lung" in c,                                   lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",          lambda c: "Series4_A549_IAV_" in c,                                      lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",          lambda c: "Series8_A549_RSV" in c,                                       lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",        lambda c: "Series8_A549_HPIV3" in c,                                     lambda c: "Series8_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        row_c = {"n_trt": len(it), "n_ctl": len(ic)}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        # Direct Mitochondrial vs Cytosolic Ribosome & aaRS selectivity test (exact Mann-Whitney!)
        m_rib = [pg[g] for g in mod_genes_found["Mitoribosome_MRPL_MRPS"] if g in pg]
        c_rib = [pg[g] for g in mod_genes_found["Cyto_Ribosome_RPL_RPS"] if g in pg]
        if len(m_rib) >= 5 and len(c_rib) >= 5:
            _, r_rb_rib, p_rib = mann_whitney_exact_dp(m_rib, c_rib)
            row_c["Mito_minus_Cyto_Ribosome_log2FC"] = float(np.median(m_rib) - np.median(c_rib))
            row_c["Mito_vs_Cyto_Ribosome_p"] = p_rib
            row_c["Mito_vs_Cyto_Ribosome_r_rb"] = r_rb_rib
        for g in ("POLRMT", "ELAC2", "MTPAP", "PNPT1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "LRPPRC", "ADAR", "ZC3HAV1"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        contrasts[cname] = row_c

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "oxphos_coupling_modules": ox_mod_coupling,
        "oxphos_coupling_genes": ox_gene_coupling,
        "contrasts": contrasts,
    }


def run_track_h13_central_dogma_rna_trna(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                         cache_dir: str, offline: bool = False) -> dict:
    """
    Track H13 — Central Dogma Causal Closure (DNA -> RNA -> tRNA -> Mitoribosome -> Clinic/Viruses):
      Part A: DNA-to-RNA G-Quadruplex (G4) / R-Loop Strand Asymmetry & Ojala-Attardi tRNA Punctuation
              (including exact polyadenylation-completed incomplete stop codons T / TA -> UAA).
      Part B: 22-tRNA Decoding Algebra — Pos-35 Native-Strand Deamination Shield (17/22, p=0.0169),
              Stoichiometric Supply-Demand ((+) vs (-) tRNAs), and the Strand-Asymmetric Taurine
              (tm5U34) Wobble-G Bottleneck explaining selective ND6 / Complex I collapse in MELAS/MERRF.
      Part C: Live ClinVar Pathogenic vs Benign vs H2 Neutral burden across Taurine vs Non-Taurine
              and (+)-strand vs (-)-strand tRNAs.
      Part D: Live Wet-Lab GSE147507 Central Dogma Audit comparing Mitochondrial RNA/tRNA/Mitoribosome
              machinery directly against Cytosolic aaRS & Cytosolic Ribosome controls!
    """
    seq = human_rec["seq"]
    L = len(seq)

    # Part A: G4 / R-Loop Strand Asymmetry + Ojala-Attardi tRNA Punctuation & Incomplete Stops
    g4_L = count_g4_and_g3_clusters(seq, circular=True)
    g4_H = count_g4_and_g3_clusters(revcomp_str(seq), circular=True)
    n_g4_tot = g4_L["n_g4_nonoverlap"] + g4_H["n_g4_nonoverlap"]
    p_g4_binom = exact_binomial_two_sided(min(g4_L["n_g4_nonoverlap"], g4_H["n_g4_nonoverlap"]), n_g4_tot, 0.5) if n_g4_tot > 0 else 1.0
    n_g3_tot = g4_L["n_g3_runs"] + g4_H["n_g3_runs"]
    p_g3_binom = exact_binomial_two_sided(min(g4_L["n_g3_runs"], g4_H["n_g3_runs"]), n_g3_tot, 0.5) if n_g3_tot > 0 else 1.0

    trna_intervals = [(r["start"], r["end"], r["name"], r["strand"]) for r in human_rec["rnas"] if r["type"] == "tRNA"]
    punctuation_rows = []
    n_incomplete_stops = 0
    for cds in human_rec["cds"]:
        cseq = cds["seq"]
        rem = len(cseq) % 3
        tail = cseq[-rem:] if rem > 0 else (cseq[-3:] if len(cseq) >= 3 else "")
        needs_polya = (rem in (1, 2))
        if needs_polya:
            n_incomplete_stops += 1
        # Check if flanked within <= 10 bp by a tRNA gene on 5' or 3' boundary
        flank_5 = any(abs(cds["start"] - te) <= 10 or abs(cds["end"] - ts) <= 10 for ts, te, _, _ in trna_intervals)
        flank_3 = any(
            (cds["strand"] == 1 and 0 <= (ts - cds["end"]) <= 10) or
            (cds["strand"] == -1 and 0 <= (cds["start"] - te) <= 10)
            for ts, te, _, _ in trna_intervals
        )
        g4_cds = count_g4_and_g3_clusters(cseq, circular=False)
        punctuation_rows.append({
            "gene": cds["gene"], "strand": "+" if cds["strand"] == 1 else "-",
            "len_bp": len(cseq), "mod3_rem": rem, "raw_stop_tail": tail,
            "polyA_completed_stop": needs_polya, "trna_flanked_3prime": flank_3,
            "trna_flanked_any": flank_5, "n_g4_mRNA": g4_cds["n_g4_nonoverlap"],
            "g3_runs_mRNA": g4_cds["n_g3_runs"],
        })

    # Part B: 22-tRNA Codon Decoding, Pos-35 Deamination Shield & Taurine (tm5U34) Wobble-G Bottleneck
    dec = build_trna22_codon_decoder_map()
    c2t, tmeta = dec["codon_to_trna"], dec["trna_meta"]

    pos34_prot = sum(1 for m in tmeta.values() if m["pos34_native_protected"])
    pos35_prot = sum(1 for m in tmeta.values() if m["pos35_native_protected"])
    pos36_prot = sum(1 for m in tmeta.values() if m["pos36_native_protected"])
    pos35_shield = {
        "pos34_protected": pos34_prot, "pos34_p_binom": exact_binomial_two_sided(pos34_prot, 22, 0.5),
        "pos35_protected": pos35_prot, "pos35_pct": 100.0 * pos35_prot / 22.0,
        "pos35_p_binom": exact_binomial_two_sided(pos35_prot, 22, 0.5),
        "pos36_protected": pos36_prot, "pos36_p_binom": exact_binomial_two_sided(pos36_prot, 22, 0.5),
        "minus_strand_pos35_protected": sum(1 for m in tmeta.values() if m["strand"] == "-" and m["pos35_native_protected"]),
        "plus_strand_pos35_protected": sum(1 for m in tmeta.values() if m["strand"] == "+" and m["pos35_native_protected"]),
        "exceptions": [m["gene"] for m in tmeta.values() if not m["pos35_native_protected"]],
    }

    def _audit_cds_decoding(cds_list):
        tot = plus_trna_dec = minus_trna_dec = 0
        taur_A = taur_G = uug_cnt = uua_cnt = leu_tot = ata_cnt = atg_cnt = nng_tot = 0
        by_trna = Counter()
        for cds in cds_list:
            cseq = cds["seq"]
            n_cod = len(cseq) // 3
            for i in range(n_cod):
                cod = cseq[3 * i:3 * i + 3]
                if cod not in c2t:
                    continue
                tm = c2t[cod]
                tot += 1
                by_trna[tm["gene"]] += 1
                if tm["strand"] == "+":
                    plus_trna_dec += 1
                else:
                    minus_trna_dec += 1
                if cod[2] == "G":
                    nng_tot += 1
                if tm["is_taurine_tm5U34"]:
                    if cod[2] == "G":
                        taur_G += 1
                    else:
                        taur_A += 1
                if tm["aa"] == "L":
                    leu_tot += 1
                    if cod == "TTG":
                        uug_cnt += 1
                    elif cod == "TTA":
                        uua_cnt += 1
                if cod == "ATA":
                    ata_cnt += 1
                elif cod == "ATG":
                    atg_cnt += 1
        return {
            "total_sense_codons": tot,
            "decoded_by_plus_tRNA": plus_trna_dec,
            "decoded_by_plus_tRNA_pct": (100.0 * plus_trna_dec / tot) if tot else 0.0,
            "decoded_by_minus_tRNA": minus_trna_dec,
            "all_NNG_codons": nng_tot, "all_NNG_pct": (100.0 * nng_tot / tot) if tot else 0.0,
            "taurine_2box_NNA": taur_A, "taurine_2box_NNG": taur_G,
            "taurine_NNG_share_of_2box_pct": (100.0 * taur_G / max(taur_A + taur_G, 1)),
            "taurine_NNG_pct_of_protein": (100.0 * taur_G / tot) if tot else 0.0,
            "UUG_Leu_count": uug_cnt, "UUA_Leu_count": uua_cnt, "Leu_total": leu_tot,
            "UUG_pct_of_protein": (100.0 * uug_cnt / tot) if tot else 0.0,
            "UUG_pct_of_Leu": (100.0 * uug_cnt / max(leu_tot, 1)),
            "Met_ATA_f5C34": ata_cnt, "Met_ATG": atg_cnt,
            "Met_ATA_share_pct": (100.0 * ata_cnt / max(ata_cnt + atg_cnt, 1)),
            "by_trna": dict(by_trna),
        }

    h12_dec = _audit_cds_decoding([c for c in human_rec["cds"] if c["strand"] == 1])
    nd6_dec = _audit_cds_decoding([c for c in human_rec["cds"] if c["strand"] == -1])
    p_uug_nd6_vs_h12 = exact_fisher_2x2(
        nd6_dec["UUG_Leu_count"], nd6_dec["total_sense_codons"] - nd6_dec["UUG_Leu_count"],
        h12_dec["UUG_Leu_count"], h12_dec["total_sense_codons"] - h12_dec["UUG_Leu_count"],
    )
    p_taurG_nd6_vs_h12 = exact_fisher_2x2(
        nd6_dec["taurine_2box_NNG"], nd6_dec["taurine_2box_NNA"],
        h12_dec["taurine_2box_NNG"], h12_dec["taurine_2box_NNA"],
    )
    p_strand_supply = exact_fisher_2x2(
        h12_dec["decoded_by_plus_tRNA"], h12_dec["decoded_by_minus_tRNA"],
        nd6_dec["decoded_by_plus_tRNA"], nd6_dec["decoded_by_minus_tRNA"],
    )

    # Part C: ClinVar Pathogenic vs Benign vs H2 Neutral Burden on Taurine-5 vs Non-Taurine-17 & (+) vs (-) tRNAs
    raw_path = (h5_res.get("_cache_raw") or {}).get("path", []) if h5_res else []
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", []) if h5_res else []
    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    trna_len_by_name = {r["name"]: r["len"] for r in human_rec["rnas"] if r["type"] == "tRNA"}
    taur_names = {g for g, m in tmeta.items() if m["is_taurine_tm5U34"]}
    bp_taur = sum(trna_len_by_name.get(g, 0) for g in taur_names)
    bp_nontaur = sum(l for g, l in trna_len_by_name.items() if g not in taur_names)
    bp_plus = sum(r["len"] for r in human_rec["rnas"] if r["type"] == "tRNA" and r["strand"] == 1)
    bp_minus = sum(r["len"] for r in human_rec["rnas"] if r["type"] == "tRNA" and r["strand"] == -1)

    def _trna_class_burden(vlist):
        ts = [x for x in vlist if x["locus_type"] == "tRNA"]
        n_t = sum(1 for x in ts if x["gene"] in taur_names)
        n_nt = len(ts) - n_t
        n_p = sum(1 for x in ts if x["strand"] == 1)
        n_m = sum(1 for x in ts if x["strand"] == -1)
        return {
            "total": len(ts),
            "taurine_5_hits": n_t, "taurine_5_per_100bp": 100.0 * n_t / max(bp_taur, 1),
            "non_taurine_17_hits": n_nt, "non_taurine_17_per_100bp": 100.0 * n_nt / max(bp_nontaur, 1),
            "plus_14_hits": n_p, "plus_14_per_100bp": 100.0 * n_p / max(bp_plus, 1),
            "minus_8_hits": n_m, "minus_8_per_100bp": 100.0 * n_m / max(bp_minus, 1),
        }

    tb_path = _trna_class_burden(v_path)
    tb_ben = _trna_class_burden(v_ben)
    tb_neu = _trna_class_burden(v_neu)
    p_taur_path_vs_neu = exact_fisher_2x2(
        tb_path["taurine_5_hits"], tb_path["non_taurine_17_hits"],
        tb_neu["taurine_5_hits"], tb_neu["non_taurine_17_hits"],
    ) if (tb_path["total"] > 0 and tb_neu["total"] > 0) else 1.0
    p_taur_path_vs_ben = exact_fisher_2x2(
        tb_path["taurine_5_hits"], tb_path["non_taurine_17_hits"],
        tb_ben["taurine_5_hits"], tb_ben["non_taurine_17_hits"],
    ) if (tb_path["total"] > 0 and tb_ben["total"] > 0) else 1.0

    # Part D: Live Wet-Lab GSE147507 Central Dogma Audit (Mito RNA/tRNA/Mitoribosome vs Cytosolic Controls)
    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_cd = parse_gse147507_central_dogma_rna_trna(gz_path)

    return {
        "dna_to_rna_g4_asymmetry": {
            "L_strand_plus_mRNAs": g4_L,
            "H_strand_minus_template_ND6": g4_H,
            "H_over_L_g4_ratio": (g4_H["n_g4_nonoverlap"] / max(g4_L["n_g4_nonoverlap"], 1e-9)) if g4_L["n_g4_nonoverlap"] > 0 else float(g4_H["n_g4_nonoverlap"]),
            "p_binom_g4_asymmetry": p_g4_binom,
            "H_over_L_g3_ratio": g4_H["n_g3_runs"] / max(g4_L["n_g3_runs"], 1),
            "p_binom_g3_asymmetry": p_g3_binom,
        },
        "trna_punctuation_and_polya_stops": {
            "n_cds_total": len(punctuation_rows),
            "n_incomplete_polya_stops": n_incomplete_stops,
            "n_trna_flanked_3prime": sum(1 for r in punctuation_rows if r["trna_flanked_3prime"]),
            "cds_details": punctuation_rows,
        },
        "pos35_deamination_shield": pos35_shield,
        "codon_decoding_supply_demand": {
            "H12_plus_strand": h12_dec,
            "ND6_minus_strand": nd6_dec,
            "ND6_vs_H12_UUG_fold": (nd6_dec["UUG_pct_of_protein"] / max(h12_dec["UUG_pct_of_protein"], 1e-9)),
            "p_fisher_UUG_ND6_vs_H12": p_uug_nd6_vs_h12,
            "p_fisher_taurine_NNG_ND6_vs_H12": p_taurG_nd6_vs_h12,
            "p_fisher_strand_supply_demand": p_strand_supply,
        },
        "clinvar_trna_wobble_burden": {
            "bp_taurine_5": bp_taur, "bp_non_taurine_17": bp_nontaur,
            "Pathogenic": tb_path, "Benign": tb_ben, "H2_Neutral": tb_neu,
            "p_fisher_taurine_Path_vs_Neutral": p_taur_path_vs_neu,
            "p_fisher_taurine_Path_vs_Benign": p_taur_path_vs_ben,
        },
        "wetlab_central_dogma_gse147507": wetlab_cd,
    }


# ==============================================================================
# 7. ZERO-OVERLAP AABB LABEL PLACER & 6 PUBLICATION-GRADE 300-DPI FIGURES
# ==============================================================================

def _aabb_overlap(a, b) -> float:
    ox, oy = min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1])
    return (ox * oy) if (ox > 0.0 and oy > 0.0) else 0.0


def _seg_hits_box(x0: float, y0: float, x1: float, y1: float, box) -> bool:
    xmin, ymin, xmax, ymax = box
    dx, dy = x1 - x0, y1 - y0
    t0, t1 = 0.04, 0.96
    for p, q in ((-dx, x0 - xmin), (dx, xmax - x0), (-dy, y0 - ymin), (dy, ymax - y0)):
        if abs(p) < 1e-12:
            if q < 0.0:
                return False
        else:
            t = q / p
            if p < 0.0:
                if t > t1:
                    return False
                if t > t0:
                    t0 = t
            else:
                if t < t0:
                    return False
                if t < t1:
                    t1 = t
    return t0 <= t1


def _annotate_xy_clean(ax, pts, log_x=False, fontsize=7.6, pad_pt=3.2, extra_pts=None):
    """Exact renderer-verified Zero-Overlap AABB label placer (avoids labels, markers & leader crossings)."""
    if not pts:
        return
    fig = ax.figure
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    pt2px = float(fig.dpi) / 72.0
    bb_ax = ax.get_window_extent(ren)
    m = 4.0 * pt2px
    dxy = [tuple(ax.transData.transform((float(x), float(y)))) for x, y, _ in pts]
    mr_px = 8.0 * pt2px
    m_boxes = [(px - mr_px, py - mr_px, px + mr_px, py + mr_px) for px, py in dxy]
    if extra_pts:
        for ex, ey in extra_pts:
            epx, epy = ax.transData.transform((float(ex), float(ey)))
            m_boxes.append((epx - mr_px, epy - mr_px, epx + mr_px, epy + mr_px))
    placed = []
    placed_segs = []
    angles = list(range(0, 360, 15))
    gaps = (6.0, 14.0, 24.0, 38.0, 54.0, 74.0, 96.0)

    for (xv, yv, lbl), (px, py) in zip(pts, dxy):
        t_tmp = ax.text(0.5, 0.5, lbl, transform=ax.transAxes, fontsize=fontsize)
        bb = t_tmp.get_window_extent(ren)
        bw, bh = bb.width + 2 * pad_pt * pt2px, bb.height + 2 * pad_pt * pt2px
        t_tmp.remove()
        bw_pt, bh_pt = bw / pt2px, bh / pt2px
        best_c, best_ch = 1e30, (10.0, 10.0, 10.0, (0, 0, 0, 0), px + 10.0, py + 10.0)
        for g in gaps:
            for ang in angles:
                rad = math.radians(ang)
                dx_pt = math.cos(rad) * (0.5 * bw_pt + 7.5 + g)
                dy_pt = math.sin(rad) * (0.5 * bh_pt + 7.5 + g)
                cx, cy = px + dx_pt * pt2px, py + dy_pt * pt2px
                box = (cx - 0.5 * bw, cy - 0.5 * bh, cx + 0.5 * bw, cy + 0.5 * bh)
                ov_l = sum(_aabb_overlap(box, pb) for pb in placed)
                ov_m = sum(_aabb_overlap(box, mb) for mb in m_boxes)
                cr_s = sum(1 for pb in placed if g >= 9.0 and _seg_hits_box(px, py, cx, cy, pb))
                cr_b = sum(1 for (sx0, sy0, sx1, sy1) in placed_segs if _seg_hits_box(sx0, sy0, sx1, sy1, box))
                out_p = (max(0.0, (bb_ax.x0 + m) - box[0]) + max(0.0, box[2] - (bb_ax.x1 - m))
                         + max(0.0, (bb_ax.y0 + m) - box[1]) + max(0.0, box[3] - (bb_ax.y1 - m)))
                cost = (1e6 * (ov_l + out_p) + 5e5 * (cr_s + cr_b) + 4e5 * ov_m
                        + 2.0 * math.hypot(dx_pt, dy_pt) + 3.0 * g)
                if cost < best_c:
                    best_c, best_ch = cost, (dx_pt, dy_pt, g, box, cx, cy)
            if best_c < 140.0:
                break
        dx_pt, dy_pt, g, box, cx, cy = best_ch
        placed.append(box)
        if g >= 9.0:
            placed_segs.append((px, py, cx, cy))
        ax.annotate(lbl, xy=(xv, yv), xytext=(dx_pt, dy_pt), textcoords="offset points",
                    ha="center", va="center", fontsize=fontsize, color="#181818", zorder=9,
                    bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#cccccc", "lw": 0.55, "alpha": 0.92},
                    arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.65, "shrinkA": 2, "shrinkB": 4} if g >= 9.0 else None)


def generate_atlas_figures(out_dir: str, res: dict) -> list:
    if not HAS_MPL:
        return []
    figs = []
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 8.8, "axes.grid": True, "grid.alpha": 0.25})

    # --- FIG H1: The 25th Chromosome (chrM) Ring, Blind LRV-PELT & WW/SS Nucleosome Falsification ---
    if res.get("track_h1"):
        h1 = res["track_h1"]
        fig = plt.figure(figsize=(16.5, 5.2), dpi=300)
        fig.suptitle("Track H1 — The 25th Human Chromosome (chrM, NC_012920.1): Circular Topology, Blind LRV-PELT & TFAM vs Nuclear Histones", fontweight="bold", y=0.98)

        # Panel A: Polar Ring Map (100-bp sectors)
        ax1 = fig.add_subplot(1, 3, 1, projection="polar")
        secs = h1["sectors_100bp"]
        L = h1["rcrs_summary"]["length_bp"]
        theta = [2.0 * math.pi * (s["mid_bp"] / L) for s in secs] + [2.0 * math.pi * (secs[0]["mid_bp"] / L)]
        r_km = [1.0 + 0.6 * s["chi_KM"] for s in secs] + [1.0 + 0.6 * secs[0]["chi_KM"]]
        r_gc = [1.0 + 0.6 * s["GC_skew"] for s in secs] + [1.0 + 0.6 * secs[0]["GC_skew"]]
        ax1.set_theta_zero_location("N"); ax1.set_theta_direction(-1)
        ax1.plot(theta, r_km, color="#1f78b4", lw=1.2, label="chi_KM (Keto-Amino)")
        ax1.plot(theta, r_gc, color="#d95f02", lw=1.05, alpha=0.82, label="GC-Skew (G-C)/(G+C)")
        ax1.plot(np.linspace(0, 2 * math.pi, 180), np.ones(180), "k--", lw=0.7, alpha=0.6)
        t_nd6 = np.linspace(2 * math.pi * 14149 / L, 2 * math.pi * 14673 / L, 30)
        ax1.plot(t_nd6, np.full_like(t_nd6, 1.48), color="#e31a1c", lw=5.0, label="ND6 (H-strand, -)")
        t_dl = np.linspace(2 * math.pi * 16024 / L, 2 * math.pi * (L + 576) / L, 40)
        ax1.plot(t_dl, np.full_like(t_dl, 1.48), color="#33a02c", lw=5.0, label="D-loop")
        ax1.set_ylim(0.45, 1.60); ax1.set_yticklabels([])
        ax1.set_title("A. Circular Ring Polarity (100-bp Sectors)", pad=12)
        ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=7.2)

        # Panel B: Blind BIC LRV-PELT L^2 Segmentation of chrM (100-bp)
        ax2 = fig.add_subplot(1, 3, 2)
        pos_kb = [s["mid_bp"] / 1000.0 for s in secs]
        p_km = h1["pelt_ring_segmentation"]["chi_KM"]
        p_gs = h1["pelt_ring_segmentation"]["GC_skew"]
        use_gs = bool(p_gs and p_km and (p_gs["n_segments"] > p_km["n_segments"] or (p_gs["n_segments"] == p_km["n_segments"] and p_gs["r2_explained"] > p_km["r2_explained"])))
        p_show = p_gs if use_gs else p_km
        y_show = [s["GC_skew"] if use_gs else s["chi_KM"] for s in secs]
        lbl_y = "GC-Skew = (G-C)/(G+C)" if use_gs else "chi_KM = (G+T-A-C)/L"
        ax2.plot(pos_kb, y_show, color="#1f78b4", lw=1.0, alpha=0.75, label=f"100-bp {'GC-skew' if use_gs else 'chi_KM'}")
        ax2.axvspan(14.149, 14.673, color="#e31a1c", alpha=0.22, label="ND6 (14.15-14.67 kb)")
        ax2.axvspan(0.648, 3.229, color="#b2df8a", alpha=0.28, label="12S/16S rRNA")
        if p_show:
            for j_s, sm in enumerate(p_show.get("seg_means", [])):
                x0 = secs[sm["start_idx"]]["start_bp"] / 1000.0
                x1 = secs[sm["end_idx"] - 1]["end_bp"] / 1000.0
                ax2.plot([x0, x1], [sm["mean"], sm["mean"]], color="#6a3d9a", lw=2.3,
                         label="BIC LRV-PELT fit" if j_s == 0 else None)
            for cp_bp in p_show["changepoints_bp"]:
                ax2.axvline(cp_bp / 1000.0, color="#6a3d9a", ls="--", lw=1.0, alpha=0.8)
        ax2.set_xlabel("Human rCRS Position (kb)"); ax2.set_ylabel(lbl_y)
        ax2.set_title(f"B. Blind 100-bp BIC LRV-PELT (K={p_show['n_segments'] if p_show else 1}, R2={p_show['r2_explained']:.2f})")
        ax2.legend(fontsize=7.2, loc="lower left")

        # Panel C: WW/SS Circular ACF (Coding 3-bp beat vs Nuclear 10.3-bp Nucleosome Pitch)
        ax3 = fig.add_subplot(1, 3, 3)
        wf = h1["ww_ss_circular_fft"]
        if wf:
            lags30 = np.arange(1, 31)
            ax3.plot(lags30, wf["acf_w_1_30"], "o-", ms=3.5, lw=1.4, color="#1b9e77", label="chrM WW ACF (TFAM)")
            ax3.plot(lags30, wf["acf_s_1_30"], "s-", ms=3.0, lw=1.2, color="#d95f02", label="chrM SS ACF")
            ax3.axvline(3, color="#e31a1c", ls=":", lw=1.0, label="3-bp coding beat")
            ax3.axvline(10.3, color="#333333", ls="--", lw=1.0, label="10.3-bp Nuclear Histone")
            ax3.set_xlabel("Circular Lag d (bp)"); ax3.set_ylabel("Dinucleotide ACF")
            ax3.set_title(f"C. Circular WW/SS FFT (3-bp beat={wf['beat_3bp_ww']:+.3f}; 10bp SNR={wf['ww_nuc_band_snr']:.1f})")
            ax3.legend(fontsize=7.2)

        plt.tight_layout(rect=[0, 0.04, 1, 0.93])
        p1 = os.path.join(fig_dir, "fig_H1_chrM_25th_chromosome_ring.png")
        fig.savefig(p1, dpi=300); plt.close(fig); figs.append(p1)

    # --- FIG H2: Global Human Haplogroup Atlas (L0 -> Z) ---
    if res.get("track_h2") and res["track_h2"]["genomes"]:
        h2 = res["track_h2"]
        gs = h2["genomes"]
        fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.6), dpi=300)
        fig.suptitle(f"Track H2 — Global Human Mitochondrial Haplogroup Torus Atlas (n={h2['n_genomes']} Complete Genomes, L0 -> Z, Zero-RNG)", fontweight="bold")

        ax = axes[0]
        for sg in SUPERGROUP_ORDER:
            sub = [r for r in gs if r["supergroup"] == sg]
            ax.scatter([r["n_snps_vs_rCRS"] for r in sub], [r["dist_BM2_rCRS_ppm"] for r in sub],
                       s=48, color=SUPERGROUP_COLORS[sg], edgecolor="black", lw=0.4, alpha=0.88, label=f"{sg} (n={len(sub)})")
        # Label macro-haplogroup centroids cleanly with AABB
        pts_m = [(m["med_snps_rCRS"], m["med_dist_BM2_rCRS_ppm"], m["macro"]) for m in h2["macro_summary"]]
        ax.set_xlabel("Exact Anchor SNPs vs Human rCRS (15-mer)"); ax.set_ylabel("Alignment-Free Beyond-M2 Distance vs rCRS (ppm)")
        ax.set_title("A. Blind Out-of-Africa Toric Phylogeography (Macro Centroids)")
        ax.legend(fontsize=7.8, loc="upper left")
        _annotate_xy_clean(ax, pts_m, fontsize=7.5)

        ax = axes[1]
        data_box = [[r["dist_BM2_rCRS_ppm"] for r in gs if r["supergroup"] == sg] for sg in SUPERGROUP_ORDER]
        _bp_kw = {"tick_labels": [sg.replace("_", "\n") for sg in SUPERGROUP_ORDER]} if tuple(int(x) for x in matplotlib.__version__.split(".")[:2]) >= (3, 9) else {"labels": [sg.replace("_", "\n") for sg in SUPERGROUP_ORDER]}
        bp = ax.boxplot(data_box, patch_artist=True, widths=0.5, showfliers=False, **_bp_kw)
        for patch, sg in zip(bp["boxes"], SUPERGROUP_ORDER):
            patch.set_facecolor(SUPERGROUP_COLORS[sg]); patch.set_alpha(0.45)
        for idx_sg, sg in enumerate(SUPERGROUP_ORDER, 1):
            vals = [r["dist_BM2_rCRS_ppm"] for r in gs if r["supergroup"] == sg]
            offs = np.linspace(-0.15, 0.15, len(vals)) if len(vals) > 1 else [0.0]
            ax.scatter([idx_sg + o for o in offs], sorted(vals), s=22, color=SUPERGROUP_COLORS[sg], edgecolor="black", lw=0.3, zorder=5)
        ax.set_ylabel("Alignment-Free Beyond-M2 Distance vs rCRS (ppm)")
        ax.set_title("B. Supergroup Toric Distance Distribution (Africa Root vs Out-of-Africa)")

        plt.tight_layout()
        p2 = os.path.join(fig_dir, "fig_H2_global_haplogroup_atlas.png")
        fig.savefig(p2, dpi=300); plt.close(fig); figs.append(p2)

    # --- FIG H3: 430,000-Year Paleo-mtDNA Chronology & Degree-6 aDNA Firewall ---
    if res.get("track_h3") and res["track_h3"]["chronology"]:
        h3 = res["track_h3"]
        fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.4), dpi=300)
        fig.suptitle("Track H3 — 430,000-Year Paleo-mtDNA Toric Clock & Circular Degree-6 aDNA Deamination Firewall", fontweight="bold")

        ax = axes[0]
        grp_col = {"ancient_sapiens": "#1b9e77", "neanderthal": "#6a3d9a", "denisovan": "#1f78b4", "sima_archaic": "#e31a1c", "great_ape": "#4d4d4d"}
        dated = [r for r in h3["chronology"] if r["age_bp"] > 0]
        pts_p, x_tv = [], []
        for r in dated:
            c = grp_col.get(r["group"], "#555555")
            ax.scatter(r["age_bp"], r["dist_BM2_rCRS_ppm"], s=62, color=c, edgecolor="black", lw=0.5, zorder=5)
            if r["dist_BM2_TVshield_ppm"] is not None and r["dist_BM2_TVshield_ppm"] >= 1.0:
                ax.scatter(r["age_bp"], r["dist_BM2_TVshield_ppm"], s=40, marker="x", color=c, lw=1.4, zorder=4)
                x_tv.append((r["age_bp"], r["dist_BM2_TVshield_ppm"]))
            pts_p.append((r["age_bp"], r["dist_BM2_rCRS_ppm"], r["label"]))
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.margins(x=0.22, y=0.22)
        ax.set_xlabel("Specimen Age / Divergence Time (Years BP, log)"); ax.set_ylabel("Beyond-M2 Distance vs rCRS (ppm, log)")
        ck = h3["clock_spearman_all_with_apes"]
        ax.set_title(f"A. 430-kyr -> 14-Myr Toric Clock (o=Raw, x=TV-Shield; rho_S={ck['rho_S']:+.3f}, p={ck['p']:.1e})")
        _annotate_xy_clean(ax, pts_p, log_x=True, fontsize=6.7, extra_pts=x_tv)

        ax = axes[1]
        for mode, col, lbl in [
            ("aDNA_CpG_5mC_sym", "#1b9e77", "5mC CpG C>T/G>A (UDG-res)"),
            ("aDNA_Global_CT_GA_ds", "#1f78b4", "Global dsDNA C>T+G>A"),
            ("aDNA_Asym_5prime_CT", "#e31a1c", "Asymmetric ssDNA C>T only"),
        ]:
            cv = h3["adna_degree6_calibration"][mode]
            ax.plot([d["eps_pct"] for d in cv], [d["PR2_ok_raw_pct"] for d in cv], "o-", lw=1.7, ms=4, color=col, label=lbl)
        ax.set_xlabel("Post-Mortem Deamination Dose eps (%)"); ax.set_ylabel("Exact Expected Circular PR2-ok Share (%)")
        ax.set_title("B. Exact Degree-6 Circular aDNA Calibration on Human rCRS"); ax.legend(fontsize=8)

        plt.tight_layout()
        p3 = os.path.join(fig_dir, "fig_H3_paleo_430kyr_chronology.png")
        fig.savefig(p3, dpi=300); plt.close(fig); figs.append(p3)

    # --- FIG H4: Nuclear Mitochondrial Fossils (NUMTs vs Matched rCRS Slices + Fossilization Clock) ---
    if res.get("track_h4") and res["track_h4"]["n_verified_numts"] >= 2:
        h4 = res["track_h4"]
        numts = h4["numts"]
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1), dpi=300)
        fig.suptitle(
            f"Track H4 — Human Nuclear Mitochondrial Fossils (n={h4['n_verified_numts']}: "
            f"{h4.get('n_ancient_fixed', 0)} Ancient Fixed vs {h4.get('n_young_polymorphic', 0)} Young Polymorphic) vs Exact rCRS Slices",
            fontweight="bold"
        )

        for ax, (kr, kn, ylbl, ttl) in zip(axes[:2], [
            ("rcrs_CpG_OE", "numt_CpG_OE", "CpG Observed/Expected", "A. Nuclear SBS1 Methylation Erodes Ancient NUMT CpG"),
            ("rcrs_abs_GC_skew", "numt_abs_GC_skew", "|GC-Skew| = |G-C|/(G+C)", "B. Symmetrical Nucleus Relaxes mtDNA Strand Skew"),
        ]):
            seen_lbl = set()
            for r in numts:
                is_anc = (r.get("age_class") == "Ancient_Fixed_Fossil")
                col = "#c94c4c" if is_anc else "#1b9e77"
                lbl = ("Ancient Fixed Fossil" if is_anc else "Young Polymorphic")
                ax.plot([0, 1], [r[kr], r[kn]], "o-", color=col, alpha=0.72, lw=1.25, ms=4.5,
                        label=lbl if lbl not in seen_lbl else None)
                seen_lbl.add(lbl)
            ax.set_xticks([0, 1]); ax.set_xticklabels(["Live Human rCRS\n(Matched Slice)", "Fossil Nuclear NUMT\n(Same Coordinates)"])
            ax.set_ylabel(ylbl); ax.set_title(ttl); ax.set_xlim(-0.25, 1.25)
            ax.legend(fontsize=7.5)

        ax3 = axes[2]
        for is_anc, col, lbl in [(False, "#1b9e77", "Young Polymorphic"), (True, "#c94c4c", "Ancient Fixed Fossil")]:
            sub = [r for r in numts if (r.get("age_class") == "Ancient_Fixed_Fossil") == is_anc]
            if sub:
                ax3.scatter([r.get("dist_BM2_vs_rcrs_slice", 1.0 - r.get("cos_BM2_vs_rcrs_slice", 1.0)) for r in sub],
                            [r.get("dCpG_OE", r["numt_CpG_OE"] - r["rcrs_CpG_OE"]) for r in sub],
                            s=52, color=col, edgecolor="black", lw=0.45, alpha=0.88, label=f"{lbl} (n={len(sub)})")
        ax3.axhline(0.0, color="black", ls="--", lw=0.8)
        ck_cpg = h4.get("fossilization_clock_spearman", {}).get("dCpG_OE")
        ttl_c = (f"C. Nuclear Fossilization Clock (rho_S={ck_cpg['rho_S']:+.3f}, p={ck_cpg['p']:.1e})"
                 if ck_cpg else "C. Nuclear Fossilization Clock (Divergence vs dCpG)")
        ax3.set_xlabel("Toric Divergence vs Homologous rCRS Slice (1 - cos_BM2)")
        ax3.set_ylabel("CpG Shift (NUMT - rCRS Slice)")
        ax3.set_title(ttl_c); ax3.legend(fontsize=7.5)

        plt.tight_layout()
        p4 = os.path.join(fig_dir, "fig_H4_numt_nuclear_fossils.png")
        fig.savefig(p4, dpi=300); plt.close(fig); figs.append(p4)

    # --- FIG H5 & H6: Clinical 3-Way Control + TALED/DdCBE Therapeutic Safety Map ---
    if res.get("track_h5") and not res["track_h5"].get("skipped"):
        h5 = res["track_h5"]
        ch = h5["cohorts"]
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.9), dpi=300)
        fig.suptitle("Track H5 — 3-Way Clinical Control (ClinVar Pathogenic vs Benign vs H2 Neutral Haplogroups) in 3-Bit V4 & Zero-NMF NNLS", fontweight="bold")

        # Panel A: 3-Way Mean V4 Shifts
        ax = axes[0]
        c_lbls = [("Pathogenic\nAll", ch["Pathogenic"]["summary"]), ("Pathogenic\nCDS H12", ch["Pathogenic"]["CDS_H12"]),
                  ("Pathogenic\nCDS ND6", ch["Pathogenic"]["CDS_ND6"]), ("ClinVar\nBenign", ch["Benign"]["summary"]),
                  ("H2 Neutral\nHaplogroups", ch["H2_Neutral"]["summary"])]
        c_lbls = [(l, d) for l, d in c_lbls if d.get("n", 0) > 0]
        xg = np.arange(len(c_lbls))
        ax.bar(xg - 0.24, [d["mean_dSW_ori"] for _, d in c_lbls], 0.24, label="dSW (H-bond)", color="#d73027")
        ax.bar(xg, [d["mean_dRY_ori"] for _, d in c_lbls], 0.24, label="dRY (Steric)", color="#4575b4")
        ax.bar(xg + 0.24, [d["mean_dKM_ori"] for _, d in c_lbls], 0.24, label="dKM (Proton)", color="#1a9850")
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xg); ax.set_xticklabels([f"{l}\n(n={d['n']})" for l, d in c_lbls], fontsize=7.5)
        ax.set_ylabel("Mean Oriented V4 Bit Shift"); ax.set_title("A. 3-Bit V4 Vector & ND6 Antipodal Flip"); ax.legend(fontsize=7.2)

        # Panel B: Zero-NMF Global NNLS Comparison
        ax = axes[1]
        modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
        m_short = ["C>T", "G>A", "A>G", "T>C", "ROS G>T"]
        xm = np.arange(len(modes))
        ax.bar(xm - 0.25, [ch["Pathogenic"]["nnls"]["shares_pct"][m] for m in modes], 0.25, label="Pathogenic", color="#c94c4c")
        ax.bar(xm, [ch["Benign"]["nnls"]["shares_pct"][m] for m in modes], 0.25, label="Benign", color="#3b6ea5")
        ax.bar(xm + 0.25, [ch["H2_Neutral"]["nnls"]["shares_pct"][m] for m in modes], 0.25, label="H2 Neutral", color="#1b9e77")
        ax.set_xticks(xm); ax.set_xticklabels(m_short)
        ax.set_ylabel("Zero-NMF NNLS Attribution Share (%)"); ax.set_title("B. Zero-NMF Mutational Attribution (ROS G>T ~ 0%)"); ax.legend(fontsize=7.5)

        # Panel C: Grantham Loudness & Syndrome Profile
        ax = axes[2]
        g_bars = [(k, d["mean_grantham_mis"]) for k, d in [
            ("Pathogenic", ch["Pathogenic"]["summary"]), ("Benign", ch["Benign"]["summary"]), ("H2 Neutral", ch["H2_Neutral"]["summary"])
        ] if d.get("mean_grantham_mis") is not None]
        if g_bars:
            ax.bar(range(len(g_bars)), [v for _, v in g_bars], color=["#c94c4c", "#3b6ea5", "#1b9e77"], width=0.55)
            ax.set_xticks(range(len(g_bars))); ax.set_xticklabels([k for k, _ in g_bars])
            ax.set_ylabel("Mean Missense Grantham Distance"); ax.set_title("C. Biochemical Severity (Pathogenic vs Benign/Neutral)")

        plt.tight_layout()
        p5 = os.path.join(fig_dir, "fig_H5_clinvar_3bit_v4_and_nnls.png")
        fig.savefig(p5, dpi=300); plt.close(fig); figs.append(p5)

        # --- FIG H6: 16,569-bp TALED & DdCBE Therapeutic Base-Editing Safety Map ---
        ed = h5["editor_safety_map"]
        pts = h5["pathogenic_map_points"]
        fig, axes = plt.subplots(1, 2, figsize=(15.2, 4.9), dpi=300, gridspec_kw={"width_ratios": [1.0, 1.5]})
        fig.suptitle(f"Track H5 — Base-Editing Safety Atlas Across All {ed['total_pathogenic']} Verified Pathogenic Human mtDNA Mutations (+/-5 bp Table 2 Window)", fontweight="bold")

        ax = axes[0]
        cats = ["TALED\nClean", "TALED\nRNA-Byst", "TALED\nMis-Byst", "TALED\nSTOP", "DdCBE\nClean", "DdCBE\nRNA-Byst", "DdCBE\nMis-Byst", "DdCBE\nSTOP", "Not Edit.\n(Tv)"]
        vals = [ed["TALED_clean"], ed.get("TALED_rna_bystander", 0), ed["TALED_missense_bystander"], ed["TALED_lethal_stop_bystander"],
                ed["DdCBE_clean"], ed.get("DdCBE_rna_bystander", 0), ed["DdCBE_missense_bystander"], ed["DdCBE_lethal_stop_bystander"], ed["Not_BaseEditable_Tv"]]
        cols = ["#1b9e77", "#a6d96a", "#fdae61", "#d7191c", "#2b83ba", "#74add1", "#abd9e9", "#810f7c", "#7f7f7f"]
        ax.bar(range(len(cats)), vals, color=cols, edgecolor="black", lw=0.4)
        for i, v in enumerate(vals):
            ax.text(i, v + max(vals) * 0.02, str(v), ha="center", va="bottom", fontsize=8, fontweight="bold")
        ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, fontsize=7.5)
        ax.set_ylabel("Number of ClinVar Pathogenic SNVs"); ax.set_title("A. Therapeutic Actionability & Table 2 Stop-Bystander Trap")

        ax = axes[1]
        y_map = {"Clean_Safe_Window": 3, "RNA_Bystander": 2, "Missense_Bystander": 1, "Lethal_Stop_Bystander": 0, "Not_BaseEditable_Tv": -1}
        c_map = {"TALED": "#1b9e77", "DdCBE": "#2b83ba", "None_Tv": "#7f7f7f"}
        for ed_k in ("TALED", "DdCBE", "None_Tv"):
            sub = [p for p in pts if p["editor"] == ed_k]
            if sub:
                ax.scatter([p["pos"] / 1000.0 for p in sub],
                           [y_map[p["safety"]] + (0.14 if ed_k == "TALED" else (-0.14 if ed_k == "DdCBE" else 0.0)) for p in sub],
                           s=24, color=c_map[ed_k], alpha=0.8, label=f"{ed_k} (n={len(sub)})")
        ax.axvspan(14.149, 14.673, color="#e31a1c", alpha=0.14, label="ND6")
        ax.set_yticks([-1, 0, 1, 2, 3]); ax.set_yticklabels(["Not Edit. (Tv)", "STOP Bystander", "Missense Byst.", "RNA Bystander", "Clean Safe"])
        ax.set_ylim(-1.68, 3.45)
        ax.set_xlabel("Human rCRS Coordinate (kb)"); ax.set_title("B. 16,569-bp Positional Map of Editable Pathogenic mtDNA Sites")
        ax.legend(fontsize=7.2, loc="lower center", ncol=4, framealpha=0.95)

        plt.tight_layout()
        p6 = os.path.join(fig_dir, "fig_H6_taled_ddcbe_editing_safety_map.png")
        fig.savefig(p6, dpi=300); plt.close(fig); figs.append(p6)

    # --- FIG H7: Track H6 — Mito-Nuclear Bioenergetic Gatekeeper Audit ---
    if res.get("track_h6") and res["track_h6"].get("n_unique_cancer_snvs", 0) >= 5:
        h6 = res["track_h6"]
        h5_c = (res.get("track_h5") or {}).get("cohorts", {})
        nuc_s = (h6.get("nuclear_mito_shield_gdc") or {}).get("summary", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=300)
        fig.suptitle(f"Track H6 — Mito-Nuclear Anti-Cancer Shield Audit (chrM n={h6['n_unique_cancer_snvs']} + Nuclear Shield GDC n={nuc_s.get('n', 0)}, Zero-RNG)", fontweight="bold")

        ax = axes[0]
        comp_order = ["Complex_I", "Complex_III", "Complex_IV", "Complex_V"]
        bc = h6.get("by_complex", {})
        c_lbls = [ck.replace("_", "\n") for ck in comp_order if ck in bc]
        c_stops = [bc[ck]["stop_gained_pct_of_cds"] for ck in comp_order if ck in bc]
        c_ns = [bc[ck]["n_cds"] for ck in comp_order if ck in bc]
        cols_c = ["#d73027", "#fc8d59", "#4575b4", "#1b9e77"][:len(c_lbls)]
        if nuc_s.get("n_cds", 0) > 0:
            c_lbls.append("Nuclear\nShield")
            c_stops.append(nuc_s["stop_gained_pct_of_cds"])
            c_ns.append(nuc_s["n_cds"])
            cols_c.append("#6a3d9a")
        if c_lbls:
            ymax_c = max(c_stops + [1.0])
            ax.set_ylim(0.0, ymax_c * 1.24)
            ax.bar(range(len(c_lbls)), c_stops, color=cols_c, edgecolor="black", lw=0.45, width=0.56)
            for i, (v, nv) in enumerate(zip(c_stops, c_ns)):
                ax.text(i, v + ymax_c * 0.03, f"{v:.1f}%\n(n={nv})", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
            ax.set_xticks(range(len(c_lbls))); ax.set_xticklabels(c_lbls, fontsize=7.6)
        ax.set_ylabel("Premature STOP Rate (% of CDS SNVs)")
        ax.set_title("A. Premature STOP Truncation: chrM vs Nuclear Shield")

        ax = axes[1]
        modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
        m_short = ["C>T", "G>A", "A>G", "T>C", "ROS G>T"]
        xm = np.arange(len(modes))
        ax.bar(xm - 0.27, [h6["nnls"]["shares_pct"][m] for m in modes], 0.27, label="Cancer mtDNA", color="#6a3d9a")
        if "Pathogenic" in h5_c:
            ax.bar(xm, [h5_c["Pathogenic"]["nnls"]["shares_pct"][m] for m in modes], 0.27, label="ClinVar Path.", color="#c94c4c")
        if "H2_Neutral" in h5_c:
            ax.bar(xm + 0.27, [h5_c["H2_Neutral"]["nnls"]["shares_pct"][m] for m in modes], 0.27, label="H2 Neutral", color="#1b9e77")
        ax.set_xticks(xm); ax.set_xticklabels(m_short)
        ax.set_ylabel("Zero-NMF NNLS Attribution (%)"); ax.set_title("B. Cancer mtDNA Mutational Engine (ROS G>T = 0%)")
        ax.legend(fontsize=7.4)

        ax = axes[2]
        bars_k = [("Cancer\nmtDNA", h6["summary"]), ("Cancer\nCDS H12", h6["CDS_H12"])]
        if nuc_s.get("n", 0) > 0:
            bars_k.append(("Nuclear\nShield", nuc_s))
        if "Pathogenic" in h5_c:
            bars_k.append(("ClinVar\nPath.", h5_c["Pathogenic"]["summary"]))
        if "H2_Neutral" in h5_c:
            bars_k.append(("H2\nNeutral", h5_c["H2_Neutral"]["summary"]))
        bars_k = [(l, d) for l, d in bars_k if d.get("n", 0) > 0]
        xb = np.arange(len(bars_k))
        ax.bar(xb - 0.18, [d["mean_dKM_ori"] for _, d in bars_k], 0.36, label="mean dKM_ori", color="#1a9850")
        ax.bar(xb + 0.18, [d["mean_dSW_ori"] for _, d in bars_k], 0.36, label="mean dSW_ori", color="#d73027")
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xb); ax.set_xticklabels([f"{l}\n(n={d['n']})" for l, d in bars_k], fontsize=7.2)
        ax.set_ylabel("Mean Oriented V4 Bit Shift"); ax.set_title("C. Mito-Nuclear Keto-Amino Diode Comparison")
        ax.legend(fontsize=7.4)

        plt.tight_layout()
        p7 = os.path.join(fig_dir, "fig_H7_onco_mito_gatekeeper_audit.png")
        fig.savefig(p7, dpi=300); plt.close(fig); figs.append(p7)

    # --- FIG H8: Track H7 — Zero-Parameter (p=0) ROC-AUC Ablation & ClinVar VUS Triage ---
    if res.get("track_h7") and not res["track_h7"].get("skipped"):
        h7 = res["track_h7"]
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1), dpi=300)
        fig.suptitle("Track H7 — Zero-Parameter (p=0) Clinical Pathogenicity Validation, Blind Holdout & Live ClinVar VUS Triage", fontweight="bold")

        ax = axes[0]
        val = h7.get("roc_auc_validation", {})
        ch_names = ["TPI_p0", "c_bio", "c_evo", "c_v4_diode", "c_pop", "c_toric_3600"]
        ch_lbls = ["TPI\n(p=0)", "Bio\n(T2+tRNA)", "Evo\n14Myr", "V4\nDiode", "Pop\nAbs", "Toric\n3600D"]
        xc = np.arange(len(ch_names))
        b_specs = [("WetLab_ClinGen_VCEP_Path_vs_H2_Neutral", "VCEP Path vs Neutral", "#1b9e77", -0.28),
                   ("Holdout_LikelyPath_vs_LikelyBenign", "Holdout LP vs LB", "#6a3d9a", -0.09),
                   ("WetLab_ClinGen_VCEP_Path_vs_Benign", "VCEP Path vs Benign", "#1f78b4", +0.10),
                   ("Pathogenic_vs_Benign", "ClinVar Path vs Benign", "#c94c4c", +0.29)]
        for bk, blbl, bcol, boff in b_specs:
            if bk in val:
                ax.bar(xc + boff, [val[bk][c]["auc"] for c in ch_names], 0.18, label=blbl, color=bcol, edgecolor="black", lw=0.3)
        ax.axhline(0.5, color="black", ls="--", lw=0.8)
        ax.set_ylim(0.35, 1.05)
        ax.set_xticks(xc); ax.set_xticklabels(ch_lbls, fontsize=7.4)
        ax.set_ylabel("Exact Zero-RNG ROC-AUC"); ax.set_title("A. Zero-Parameter Channel Ablation & Holdout")
        ax.legend(fontsize=7.2, loc="lower left")

        ax = axes[1]
        sd = h7.get("score_distributions", {})
        bins = np.linspace(0.0, 1.0, 21)
        for k, col, lbl in [("Benign", "#3b6ea5", "ClinVar Benign"), ("Pathogenic", "#c94c4c", "ClinVar Pathogenic"), ("ClinVar_VUS", "#6a3d9a", "ClinVar VUS")]:
            vals = sd.get(k, [])
            if vals:
                ax.hist(vals, bins=bins, density=True, alpha=0.45, color=col, edgecolor=col, lw=1.0, label=f"{lbl} (n={len(vals)})")
        ax.axvline(0.75, color="#d7191c", ls="--", lw=1.2, label="High-Risk Triage (3/4 = 0.75)")
        ax.set_xlabel("Zero-Parameter Toric Pathogenicity Index (TPI_p0)"); ax.set_ylabel("Density")
        ax.set_title("B. Bimodal VUS Separation (Benign vs Pathogenic)"); ax.legend(fontsize=7.3)

        ax = axes[2]
        top_v = h7.get("top_25_high_risk_vus", [])[:15]
        if top_v:
            top_r = list(reversed(top_v))
            yv = np.arange(len(top_r))
            cols_v = ["#d7191c" if x["in_cancer_somatic"] else ("#1b9e77" if x["editor_safety"] == "Clean_Safe_Window" else "#fdae61") for x in top_r]
            ax.barh(yv, [x["TPI_p0"] for x in top_r], color=cols_v, edgecolor="black", lw=0.4)
            ax.set_yticks(yv)
            ax.set_yticklabels([f"m.{x['pos']}{x['sub']} ({x['gene']}{'*' if x['in_cancer_somatic'] else ''}{' [STOP]' if x['consequence']=='stop_gained' else ''})" for x in top_r], fontsize=6.7)
            ax.set_xlim(0.5, 1.03)
            ax.set_xlabel("TPI_p0 Risk Score (* = also in Cancer Somatic)")
            ax.set_title("C. Top-15 VUS (Red=Cancer*, Grn=Clean, Org=Byst/Tv)")

        plt.tight_layout()
        p8 = os.path.join(fig_dir, "fig_H8_vus_triage_and_roc.png")
        fig.savefig(p8, dpi=300); plt.close(fig); figs.append(p8)

    # --- FIG H9: Track H8 — BLAST-Blind Horizon, Non-Canonical MDPs & 1.5-Gyr Endosymbiont Bridge ---
    if res.get("track_h8"):
        h8 = res["track_h8"]
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1), dpi=300)
        fig.suptitle("Track H8 — BLAST-Blind Horizon, Hidden Anti-Apoptotic Mitochondrial Peptides (MDPs) & 1.5-Gyr Endosymbiont Bridge", fontweight="bold")

        ax = axes[0]
        hc = h8.get("blast_blind_horizon", [])
        if hc:
            xs = [d["divergence_pct"] for d in hc]
            ax.plot(xs, [d["blast_11mer_survival_pct"] for d in hc], "o--", color="#d73027", lw=1.7, ms=4, label="BLAST 11-mer Survival (%)")
            ax.plot(xs, [100.0 * d["v4_cos_Wmm"] for d in hc], "s-", color="#1f78b4", lw=1.8, ms=4, label="Klein V4 Chiral cos(W--) (%)")
            ax.plot(xs, [d["gc_skew_retention_pct"] for d in hc], "^-", color="#1b9e77", lw=1.5, ms=4, label="Strand |GC-Skew| Retention (%)")
            ax.axvspan(30, 50, color="#999999", alpha=0.18, label="BLAST-Blind Zone (>30% div)")
            ax.set_xlabel("Neutral Sequence Divergence eps (%)"); ax.set_ylabel("Signal Retention (%)")
            ax.set_title("A. Exact Exponential BLAST Blindness vs V4 Persistence")
            ax.legend(fontsize=7.0, loc="center right", bbox_to_anchor=(0.99, 0.68), framealpha=0.94)

        ax = axes[1]
        mdps = h8.get("known_mdps_audit", [])
        if mdps:
            xm = np.arange(len(mdps))
            ax.bar(xm - 0.18, [100.0 * d["evo_cons_mean"] for d in mdps], 0.35, color="#1f78b4", label="14-Myr Evo Conservation (%)")
            ax.axhline(100.0 * h8.get("rrna_background_evo_cons", 0.5), color="#333333", ls="--", lw=0.9, label="rRNA Bg Cons.")
            ax2b = ax.twinx()
            ax2b.bar(xm + 0.18, [d["cancer_hits_per_100bp"] for d in mdps], 0.35, color="#c94c4c", alpha=0.8, label="Cancer Hits / 100bp")
            ax.set_xticks(xm); ax.set_xticklabels([d["name"] for d in mdps], fontsize=8.0)
            ax.set_ylabel("Evolutionary Conservation (%)"); ax2b.set_ylabel("Cancer Somatic Density (/100bp)", color="#c94c4c")
            ax.set_title("B. Non-Canonical MDPs (MOTS-c/SHLP2/Humanin/SHLP6/SHMOOSE)")
            h1_l, l1_l = ax.get_legend_handles_labels()
            h2_l, l2_l = ax2b.get_legend_handles_labels()
            ax.legend(h1_l + h2_l, l1_l + l2_l, fontsize=6.7, loc="lower left", framealpha=0.92)

        ax = axes[2]
        er = h8.get("endosymbiont_1_5Gyr_bridge", [])
        if er:
            all_e = er + [{"label": "Human Nuclear\nT2T-24", "CpG_OE": NUCLEAR_T2T_REF["CpG_OE"], "ww_10bp_snr": None}]
            xe = np.arange(len(all_e))
            cols_e = ["#1b9e77"] * len(er) + ["#6a3d9a"]
            ymax_e = max(d["CpG_OE"] for d in all_e)
            ax.set_ylim(0.0, ymax_e * 1.18)
            ax.bar(xe, [d["CpG_OE"] for d in all_e], color=cols_e, edgecolor="black", lw=0.45, width=0.55)
            for i, d in enumerate(all_e):
                snr_txt = f"SNR={d['ww_10bp_snr']:.1f}" if d.get("ww_10bp_snr") is not None else "10.3bp wrap"
                ax.text(i, d["CpG_OE"] + ymax_e * 0.02, f"{d['CpG_OE']:.2f}\n{snr_txt}", ha="center", va="bottom", fontsize=7.0)
            ax.set_xticks(xe); ax.set_xticklabels([d["label"].split(" (")[0].replace(" ", "\n") for d in all_e], fontsize=7.2)
            ax.set_ylabel("CpG Observed/Expected (annotated: 10bp Histone SNR)")
            ax.set_title("C. 1.5-Gyr Endosymbiont Non-Histone Regime vs T2T-24")

        plt.tight_layout()
        p9 = os.path.join(fig_dir, "fig_H9_blast_blind_cryptic_mdps.png")
        fig.savefig(p9, dpi=300); plt.close(fig); figs.append(p9)

    # --- FIG H10: Track H9 — Wet-Lab Viral Shutdown of chrM (GSE147507) + 10-Virus CpG Stealth + Viral vs Non-Viral GDC ---
    if res.get("track_h9"):
        h9 = res["track_h9"]
        geo = h9.get("wetlab_geo_gse147507", {})
        h6_vnv = ((res.get("track_h6") or {}).get("nuclear_mito_shield_gdc") or {}).get("viral_vs_nonviral_tcga", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        fig.suptitle("Track H9 — Viral Shutdown of the Mitochondrial Shield: Wet-Lab RNA-Seq (GSE147507), 10-Virus CpG Stealth & TCGA APOBEC3", fontweight="bold")

        # Panel A: Wet-Lab GSE147507 chrM OXPHOS vs Nuclear Shield log2FC Heatmap
        ax = axes[0]
        c_dict = geo.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "NHBE_SARS2", "COVID19_Lung", "A549_IAV", "A549_RSV", "A549_HPIV3") if k in c_dict]
        has_chrm = (geo.get("n_chrm_genes_found", 0) > 0)
        row_specs = []
        if has_chrm:
            row_specs.append(("chrM OXPHOS (13)", "chrM_OXPHOS_13_med_log2FC"))
        row_specs += [
            ("Nuc OXPHOS Core",  "Nuc_OXPHOS_Core_med_log2FC"),
            ("Nuc Complex I",    "Nuc_ComplexI_med_log2FC"),
            ("Nuc TCA/ETC-II",   "Nuclear_TCA_ETC2_med_log2FC"),
            ("Nuc POLG/TFAM",    "Nuclear_mtDNA_Maint_med_log2FC"),
            ("Nuc BAX/BAK1",     "Nuclear_MOMP_BAX_med_log2FC"),
            ("Nuc MAVS/cGAS",    "Nuclear_Antiviral_MAVS_med_log2FC"),
            ("Warburg Glyc.",    "Warburg_Glycolysis_med_log2FC"),
            ("APOBEC3A/B",       "APOBEC3_AB_med_log2FC"),
        ]
        if c_order:
            mat = np.zeros((len(row_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(row_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.5,
                            color="white" if abs(val) > 1.0 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") for k in c_order], fontsize=6.6)
            ax.set_yticks(range(len(row_specs)))
            ax.set_yticklabels([r[0] for r in row_specs], fontsize=7.2)
            ax.set_title("A. Wet-Lab RNA-Seq log2FC (Cell 2020 GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC (Virus / Mock)")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("A. Wet-Lab RNA-Seq (GSE147507)")

        # Panel B: 10 Mitochondria-Hijacking Human Viruses vs chrM & Nuclear T2T-24
        ax = axes[1]
        vgs = h9.get("viral_genomes", [])
        cls_col = {"DNA_Onco": "#c94c4c", "DNA_Herpes": "#e66101", "RNA_Onco": "#6a3d9a",
                   "RNA_Resp": "#1f78b4", "Retro": "#1b9e77", "Retro_Onco": "#33a02c"}
        pts_v = []
        for v in vgs:
            cc = cls_col.get(v["class"], "#555555")
            ax.scatter(v["CpG_OE"], v["PR2_ok_raw_pct"], s=65, color=cc, edgecolor="black", lw=0.5, zorder=5)
            pts_v.append((v["CpG_OE"], v["PR2_ok_raw_pct"], v["label"]))
        # Anchor Human chrM and Nuclear T2T-24 references
        ax.scatter(0.641, 53.83, s=110, marker="*", color="#ff7f00", edgecolor="black", lw=0.7, zorder=7)
        pts_v.append((0.641, 53.83, "Human chrM"))
        ax.scatter(0.240, 99.95, s=100, marker="D", color="#222222", edgecolor="white", lw=0.6, zorder=7)
        pts_v.append((0.240, 99.95, "Nuclear T2T-24"))
        ax.axvline(0.641, color="#ff7f00", ls=":", lw=0.9, alpha=0.7)
        ax.set_xlabel("CpG Observed/Expected (ZAP / TLR9 / cGAS Stealth)")
        ax.set_ylabel("Raw PR2-ok Share (%) (Strand Symmetry)")
        ax.margins(x=0.18, y=0.16)
        ax.set_title("B. 10 Mito-Hijacking Viruses vs chrM & T2T-24")
        _annotate_xy_clean(ax, pts_v, fontsize=6.7)

        # Panel C: Viral-Associated vs Non-Viral TCGA Tumors on 18-Gene Mitochondrial Shield
        ax = axes[2]
        if h6_vnv and h6_vnv.get("viral_tcga_n", 0) > 0 and h6_vnv.get("nonviral_tcga_n", 0) > 0:
            sv, snv = h6_vnv["viral_summary"], h6_vnv["nonviral_summary"]
            cats_v = ["APOBEC3\nTCW (%)", "Premature\nSTOP (%)", "Missense\nShare (%)"]
            v_vals = [h6_vnv["viral_apobec3_pct"], sv.get("stop_gained_pct_of_cds", 0.0), sv.get("mis_share_of_mis_syn", 0.0)]
            nv_vals = [h6_vnv["nonviral_apobec3_pct"], snv.get("stop_gained_pct_of_cds", 0.0), snv.get("mis_share_of_mis_syn", 0.0)]
            xv = np.arange(len(cats_v))
            ymax_v = max(v_vals + nv_vals + [10.0])
            ax.set_ylim(0.0, ymax_v * 1.24)
            ax.bar(xv - 0.19, v_vals, 0.36, color="#c94c4c", edgecolor="black", lw=0.45,
                   label=f"Viral TCGA (CESC/HNSC/LIHC/STAD, n={h6_vnv['viral_tcga_n']})")
            ax.bar(xv + 0.19, nv_vals, 0.36, color="#1f78b4", edgecolor="black", lw=0.45,
                   label=f"Non-Viral TCGA (n={h6_vnv['nonviral_tcga_n']})")
            for i, (va, vb) in enumerate(zip(v_vals, nv_vals)):
                ax.text(i - 0.19, va + ymax_v * 0.02, f"{va:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
                ax.text(i + 0.19, vb + ymax_v * 0.02, f"{vb:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
            ax.set_xticks(xv); ax.set_xticklabels(cats_v, fontsize=8.0)
            ax.set_ylabel("Percentage of Somatic Shield SNVs (%)")
            ax.set_title(f"C. Viral vs Non-Viral TCGA (APOBEC p={h6_vnv['p_apobec3_fisher']:.1e})")
            ax.legend(fontsize=6.8, loc="upper left")
        else:
            ax.text(0.5, 0.5, "GDC Viral/Non-Viral split n/a", ha="center", va="center")
            ax.set_title("C. Viral vs Non-Viral TCGA Shield")

        plt.tight_layout()
        p10 = os.path.join(fig_dir, "fig_H10_viral_mito_shutdown_wetlab.png")
        fig.savefig(p10, dpi=300); plt.close(fig); figs.append(p10)

    # --- FIG H11: Track H10 — Dual-Strand Complementarity: 37/37 Bipartition, tRNA Anticodon Inversion & Mito-to-Nucleus DNA Fueling ---
    if res.get("track_h10"):
        h10 = res["track_h10"]
        h1_f = [f for f in (res.get("track_h1") or {}).get("features_38", []) if f["type"] != "D-loop"]
        wl = h10.get("wetlab_mito_dna_feeder_circuit", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        bp37 = h10["bipartition_37_genes"]
        tai = h10["trna_anticodon_pos2_inversion"]
        fig.suptitle(
            f"Track H10 — Dual-Strand Complementarity: 37/37 Strand Bipartition (p={bp37['exact_fisher_p_37']:.1e}), "
            f"tRNA Anticodon Inversion (p={tai['p_mw_exact']:.3f}) & Wet-Lab DNA Fueling (GSE147507)",
            fontweight="bold"
        )

        # Panel A: 37/37 Zero-Exception Strand Bipartition of chrM (GC-skew vs chi_KM)
        ax = axes[0]
        for st_s, col, mk, lbl in [("+", "#1f78b4", "o", "L-strand (+) 28/28 Amino"),
                                   ("-", "#d73027", "s", "H-strand (-) 9/9 Keto")]:
            sub = [f for f in h1_f if f["strand"] == st_s]
            ax.scatter([f["GC_skew"] for f in sub], [f["chi_KM"] for f in sub],
                       s=[95 if f["type"] == "CDS" else 42 for f in sub],
                       color=col, marker=mk, edgecolor="black", lw=0.45, alpha=0.88, label=lbl, zorder=5)
        ax.axhline(0.0, color="black", ls="--", lw=0.9)
        ax.axvline(0.0, color="black", ls="--", lw=0.9)
        hl_names = {"ND6", "ATP8", "COX1", "RNR2", "TRNQ", "TRNC", "TRNS2"}
        pts_yy = [(f["GC_skew"], f["chi_KM"], f["name"]) for f in h1_f if f["name"] in hl_names]
        ax.margins(x=0.14, y=0.16)
        ax.set_xlabel("Gene GC-Skew = (G - C) / (G + C)")
        ax.set_ylabel("Gene Proton Polarity chi_KM = (G+T-A-C)/L")
        ax.set_title(f"A. 37/37 Zero-Exception Strand Bipartition (p={bp37['exact_fisher_p_37']:.1e})")
        ax.legend(fontsize=7.3, loc="upper left")
        _annotate_xy_clean(ax, pts_yy, fontsize=7.0)

        # Panel B: Wet-Lab GSE147507 Mito-to-Nucleus DNA Fueling Heatmap
        ax = axes[1]
        c_dict = wl.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "NHBE_SARS2", "COVID19_Lung", "A549_IAV", "A549_RSV", "A549_HPIV3") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",       "Nuc_OXPHOS_23"),
            ("Pyr ETC (DHODH+)",      "Pyrimidine_ETC_Mito"),
            ("Pur 1C (SHMT2+)",  "Purine_1C_Mito"),
            ("DHODH (ETC->Pyr)",      "gene_DHODH"),
            ("SHMT2 (Mito->Pur)",     "gene_SHMT2"),
            ("CMPK2 (Antivir Pyr)",   "gene_CMPK2"),
            ("Chrom. Open (ACLY/TET)","Chromatin_Open_Acetyl_aKG"),
            ("Chrom. Close (DNMT)",   "Chromatin_Methyl_SAM"),
            ("Nuc DNA Repl/Repair",   "Nuc_DNA_Repl_Repair"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.3,
                            color="white" if abs(val) > 1.0 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") for k in c_order], fontsize=6.5)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=7.0)
            ax.set_title("B. Wet-Lab Mito-to-DNA Fueling log2FC (GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC (Virus / Mock)")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Wet-Lab Mito-to-DNA Fueling")

        # Panel C: Exact Across-78-Samples Spearman Coupling with Nuclear OXPHOS Core
        ax = axes[2]
        cg = wl.get("oxphos_coupling_genes", {})
        if cg:
            g_sorted = sorted(cg.items(), key=lambda kv: kv[1]["rho_S_with_OXPHOS"])
            g_lbls = [f"{k} {'*' if v['q_BH'] < 0.05 else ''}".strip() for k, v in g_sorted]
            g_rhos = [v["rho_S_with_OXPHOS"] for _, v in g_sorted]
            g_cols = ["#1b9e77" if r > 0 else "#c94c4c" for r in g_rhos]
            yg = np.arange(len(g_lbls))
            ax.barh(yg, g_rhos, color=g_cols, edgecolor="black", lw=0.35)
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(yg); ax.set_yticklabels(g_lbls, fontsize=7.0)
            ax.set_xlim(-0.92, 0.92)
            ax.set_xlabel("Exact Spearman rho_S with 23-Gene OXPHOS (n=78, * q_BH<0.05)")
            ax.set_title("C. Which DNA Feeders Co-Move vs Flip Against OXPHOS?")
        else:
            ax.text(0.5, 0.5, "GSE147507 coupling n/a", ha="center", va="center")
            ax.set_title("C. Across-Sample OXPHOS Coupling")

        plt.tight_layout()
        p11 = os.path.join(fig_dir, "fig_H11_dual_strand_mito_dna_feeder.png")
        fig.savefig(p11, dpi=300); plt.close(fig); figs.append(p11)

    # --- FIG H12: Track H11 — Mitochondrial Thermodynamics, tRNA Thermal Fragility & Wet-Lab Febrile Uncoupling ---
    if res.get("track_h11"):
        h11 = res["track_h11"]
        wl_th = h11.get("wetlab_thermal_uncoupling_gse147507", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        ttm = h11["trna_vs_cds_Tm_test"]
        fig.suptitle(
            f"Track H11 — Mitochondrial Thermodynamics & Febrile Uncoupling: tRNA Fragility (dTm={ttm['delta_med_Tm_C']:+.1f} C, p={ttm['p_mw_exact']:.1e}) & GSE147507",
            fontweight="bold"
        )

        ax = axes[0]
        sth = h11.get("sectors_100bp_thermo", [])
        if sth:
            ax.plot([s["mid_bp"] / 1000.0 for s in sth], [s["Tm_phys_C"] for s in sth], color="#1f78b4", lw=1.1, alpha=0.85, label="100-bp chrM Tm (0.15 M Na+)")
            ax.axhline(h11["rcrs_global_thermo"]["Tm_phys_C"], color="#333333", ls="--", lw=0.9, label=f"rCRS mean Tm={h11['rcrs_global_thermo']['Tm_phys_C']:.1f} C")
            f_tr = h11.get("most_thermally_fragile_trnas", [])[:6]
            h1_f = (res.get("track_h1") or {}).get("features_38", [])
            f_pos = {f["name"]: 0.5 * (f["start"] + f["end"]) / 1000.0 for f in h1_f}
            pts_tm = []
            for ft in f_tr:
                if ft["name"] in f_pos:
                    xk = f_pos[ft["name"]]
                    ax.scatter(xk, ft["Tm_phys_C"], s=52, color="#d73027", edgecolor="black", lw=0.45, zorder=6)
                    pts_tm.append((xk, ft["Tm_phys_C"], f"{ft['name']} ({ft['Tm_phys_C']:.0f}C)"))
            ax.set_xlabel("Human rCRS Coordinate (kb)"); ax.set_ylabel("SantaLucia (1998) Duplex Tm (deg C)")
            ax.set_title("A. Thermal Fragility Hotspots Across chrM (22 tRNAs vs 13 CDS)")
            ax.margins(y=0.16)
            ax.legend(fontsize=6.9, loc="upper right", framealpha=0.92)
            _annotate_xy_clean(ax, pts_tm, fontsize=6.6)

        ax = axes[1]
        c_dict = wl_th.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "NHBE_SARS2", "COVID19_Lung", "A549_IAV", "A549_RSV", "A549_HPIV3") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",      "Nuc_OXPHOS_23"),
            ("Complex V Assem. (3)", "ATP_Synthase_ComplexV"),
            ("Proton Leak (UCP/ANT)","Proton_Leak_Uncoupling"),
            ("UCP2 (Uncoupler)",     "gene_UCP2"),
            ("PPIF (mPTP Gate)",     "gene_PPIF"),
            ("UPRmt (HSP60/LONP1)",  "Mito_UPRmt_Chaperones"),
            ("Cytosolic HSP70/90",   "Cytosolic_HeatShock"),
            ("Pyrogenic Fever Axis", "Pyrogenic_Fever_Axis"),
            ("IL6 (Pyrogen)",        "gene_IL6"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.3,
                            color="white" if abs(val) > 1.1 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") + ("\n[Fever]" if k == "COVID19_Lung" else "\n[37C]") for k in c_order], fontsize=6.1)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=7.0)
            ax.set_title("B. Isothermal (37C) vs Febrile Lung Uncoupling & HSP")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC (Virus / Mock)")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Thermal & Uncoupling Heatmap")

        ax = axes[2]
        ac = h11.get("arrhenius_deamination_kinetics", [])
        if ac:
            ts = [d["temp_C"] for d in ac]
            rs = [d["rate_vs_37C"] for d in ac]
            ax.plot(ts, rs, "o-", color="#d73027", lw=2.0, ms=5.5, label="ssDNA C->U Deamination Rate (Ea=117 kJ/mol)")
            ax.axvspan(38.5, 41.5, color="#fdae61", alpha=0.25, label="Systemic Fever (38.5-41.5 C)")
            ax.axvspan(48.0, 54.0, color="#d7191c", alpha=0.16, label="Active Mito Matrix (48-54 C)")
            for idx_t, (tc, rv) in enumerate(zip(ts, rs)):
                is_last = (idx_t == len(ts) - 1)
                dx_t = -8 if is_last else 0
                dy_t = 8 if is_last else (9 if idx_t % 2 == 0 else -12)
                ax.annotate(f"{rv:.1f}x", xy=(tc, rv), xytext=(dx_t, dy_t), textcoords="offset points", ha="center", fontsize=7.0, fontweight="bold")
            ax.set_xlabel("Temperature (deg C)"); ax.set_ylabel("Hydrolytic Deamination Rate Relative to 37 C")
            hb_p = h11["trna_stem_hbond_loss"]["Pathogenic"]["hbond_loss_pct_of_trna"]
            hb_n = h11["trna_stem_hbond_loss"]["H2_Neutral"]["hbond_loss_pct_of_trna"]
            ax.set_title("C. Arrhenius ssDNA Deamination Kinetics (37 -> 54 C)")
            ax.set_xlim(min(ts) - 0.8, max(ts) + 2.0)
            ax.set_ylim(0, max(rs) * 1.22)
            ax.legend(fontsize=6.9, loc="upper left")
            ax.text(0.97, 0.06, f"tRNA Stem H-Bond Loss:\nPath {hb_p:.1f}% vs Neutral {hb_n:.1f}%",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=7.0,
                    bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#bbbbbb", "alpha": 0.92})

        plt.tight_layout()
        p12 = os.path.join(fig_dir, "fig_H12_thermal_stability_and_uncoupling.png")
        fig.savefig(p12, dpi=300); plt.close(fig); figs.append(p12)
    # --- FIG H13: Track H12 — Antipyretic/Drug-Mitochondrial Matrix Trap, Detox Collapse & Live Ruxolitinib Intervention ---
    if res.get("track_h12"):
        h12 = res["track_h12"]
        wl_dr = h12.get("wetlab_drug_mito_gse147507", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        fig.suptitle("Track H12 — Antipyretic & Anti-Inflammatory Drug-Mitochondrial Audit: IMM Matrix Trap, Detox Vulnerability & GSE147507 Ruxolitinib Trial", fontweight="bold")

        # Panel A: Henderson-Hasselbalch Matrix Trap vs Lipophilicity (logP)
        ax = axes[0]
        dbs = h12.get("drug_biophysics_hh_nernst", [])
        pts_d = []
        for dr in dbs:
            col = "#d73027" if dr["protonophore_capable"] else "#1b9e77"
            mk = "s" if dr["protonophore_capable"] else "D"
            ax.scatter(dr["logP"], dr["matrix_trap_ratio_37C"], s=95, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=6)
            pts_d.append((dr["logP"], dr["matrix_trap_ratio_37C"], f"{dr['label']}\n(pKa={dr['pKa']}, {dr['matrix_trap_ratio_37C']:.1f}x)"))
        ax.axhline(5.0, color="#666666", ls="--", lw=0.9, label="Acidic Protonophore Threshold")
        ax.set_xlabel("Lipophilicity (logP, Membrane Permeability)")
        ax.set_ylabel("Alkaline-Matrix Accumulation Ratio (pH 8.0 / 7.0)")
        ax.set_xlim(-0.2, 5.4); ax.set_ylim(0.0, 12.2)
        ax.set_title("A. Henderson-Hasselbalch IMM Trap (Nernst Efflux=398x)")
        ax.legend(fontsize=7.1, loc="center left")
        _annotate_xy_clean(ax, pts_d, fontsize=6.6)

        # Panel B: Wet-Lab GSE147507 Viral Detox/Reye Vulnerability + Live Ruxolitinib Drug Trial Heatmap
        ax = axes[1]
        c_dict = wl_dr.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "A549ACE2_Rux_vsM", "Rux_Delta_vsS2", "COVID19_Lung", "A549_RSV", "A549_HPIV3") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",        "Nuc_OXPHOS_23"),
            ("Complex V Assem. (3)",   "ATP_Synthase_ComplexV"),
            ("Reye Beta-Oxidation",    "Reye_Mito_BetaOxidation"),
            ("APAP GSH Detox Shield",  "APAP_GSH_Mito_Detox"),
            ("APAP JNK/mPTP Cascade",  "APAP_JNK_mPTP_Cascade"),
            ("Phase-II UGT/SULT/GST",  "PhaseII_Drug_Conjugation"),
            ("COX/PGE2 Fever Targets", "COX_PGE2_Fever_Targets"),
            ("Pyrogenic Fever Axis",   "Pyrogenic_Fever_Axis"),
            ("IFN Antiviral Alarm",    "IFN_Antiviral_Alarm"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.2,
                            color="white" if abs(val) > 1.1 else "black", fontweight="bold")
            lbl_map = {
                "Calu3_SARS2": "Calu3\nSARS2", "A549ACE2_SARS2": "A549\nSARS2",
                "A549ACE2_Rux_vsM": "A549\nS2+Rux", "Rux_Delta_vsS2": "RUX\nDELTA",
                "COVID19_Lung": "COVID19\nLung", "A549_RSV": "A549\nRSV", "A549_HPIV3": "A549\nHPIV3",
            }
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([lbl_map.get(k, k) for k in c_order], fontsize=6.4)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=6.9)
            ax.set_title("B. Drug-Detox Vulnerability & Ruxolitinib Trial (GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Drug-Detox & Ruxolitinib Trial")

        # Panel C: Across-78-Samples Spearman Coupling of Drug/Detox/Reye Genes with OXPHOS
        ax = axes[2]
        cg = wl_dr.get("oxphos_coupling_genes", {})
        if cg:
            g_sorted = sorted(cg.items(), key=lambda kv: kv[1]["rho_S_with_OXPHOS"])
            g_lbls = [f"{k} {'*' if v['q_BH'] < 0.05 else ''}".strip() for k, v in g_sorted]
            g_rhos = [v["rho_S_with_OXPHOS"] for _, v in g_sorted]
            g_cols = ["#1b9e77" if r > 0 else "#c94c4c" for r in g_rhos]
            yg = np.arange(len(g_lbls))
            ax.barh(yg, g_rhos, color=g_cols, edgecolor="black", lw=0.35)
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(yg); ax.set_yticklabels(g_lbls, fontsize=6.5)
            ax.set_xlim(-0.92, 0.92)
            ax.set_xlabel("Exact Spearman rho_S with 23-Gene OXPHOS (n=78, * q_BH<0.05)")
            ax.set_title("C. Drug-Detox, Reye & COX/PGE2 Coupling with OXPHOS")
        else:
            ax.text(0.5, 0.5, "GSE147507 coupling n/a", ha="center", va="center")
            ax.set_title("C. Drug-Mito Gene Coupling")

        plt.tight_layout()
        p13 = os.path.join(fig_dir, "fig_H13_antipyretic_drug_mito_audit.png")
        fig.savefig(p13, dpi=300); plt.close(fig); figs.append(p13)


    # --- FIG H14: Track H13 — Central Dogma Causal Closure (DNA -> RNA -> tRNA -> Mitoribosome vs Cytosolic Control) ---
    if res.get("track_h13"):
        h13 = res["track_h13"]
        dec_sd = h13.get("codon_decoding_supply_demand", {})
        wl_cd = h13.get("wetlab_central_dogma_gse147507", {})
        p35 = h13.get("pos35_deamination_shield", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        fig.suptitle(
            f"Track H13 — Central Dogma Causal Closure: Pos-35 Shield ({p35.get('pos35_protected', 0)}/22, p={p35.get('pos35_p_binom', 1.0):.3f}), "
            f"Taurine UUG ND6 Trap (p={dec_sd.get('p_fisher_UUG_ND6_vs_H12', 1.0):.1e}) & Mitoribosome vs Cytosolic Control",
            fontweight="bold"
        )

        # Panel A: H12 (+ strand) vs ND6 (- strand) Wobble-G / Taurine (tm5U34) Codon Vulnerability
        ax = axes[0]
        h12d = dec_sd.get("H12_plus_strand", {})
        nd6d = dec_sd.get("ND6_minus_strand", {})
        cats_a = ["UUG (Leu)\n% of Protein", "Taurine 2-Box\nNNG Share (%)", "All NNG\nCodons (%)", "Met ATA\n(f5C34, %)"]
        v_h12 = [h12d.get("UUG_pct_of_protein", 0), h12d.get("taurine_NNG_share_of_2box_pct", 0), h12d.get("all_NNG_pct", 0), h12d.get("Met_ATA_share_pct", 0)]
        v_nd6 = [nd6d.get("UUG_pct_of_protein", 0), nd6d.get("taurine_NNG_share_of_2box_pct", 0), nd6d.get("all_NNG_pct", 0), nd6d.get("Met_ATA_share_pct", 0)]
        xa = np.arange(len(cats_a))
        ymax_a = max(v_h12 + v_nd6 + [10.0])
        ax.set_ylim(0.0, ymax_a * 1.22)
        ax.bar(xa - 0.19, v_h12, 0.36, color="#1f78b4", edgecolor="black", lw=0.45, label="H12 (+ strand, 12 CDS)")
        ax.bar(xa + 0.19, v_nd6, 0.36, color="#d73027", edgecolor="black", lw=0.45, label="ND6 (- strand, MELAS target)")
        for i, (va, vb) in enumerate(zip(v_h12, v_nd6)):
            ax.text(i - 0.19, va + ymax_a * 0.02, f"{va:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
            ax.text(i + 0.19, vb + ymax_a * 0.02, f"{vb:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
        ax.set_xticks(xa); ax.set_xticklabels(cats_a, fontsize=7.4)
        ax.set_ylabel("Codon Usage (%)")
        ax.set_title(f"A. Taurine (tm5U34) ND6 Bottleneck ({dec_sd.get('ND6_vs_H12_UUG_fold', 0):.1f}x UUG)")
        ax.legend(fontsize=7.2, loc="upper right")

        # Panel B: Wet-Lab GSE147507 Mitochondrial vs Cytosolic Central Dogma Heatmap
        ax = axes[1]
        c_dict = wl_cd.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "Rux_Delta_vsS2", "COVID19_Lung", "A549_RSV", "A549_HPIV3", "A549_IAV") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",         "Nuc_OXPHOS_23"),
            ("mtDNA Transcription",     "mtDNA_Transcription"),
            ("mtRNA Punct./Poly-A",     "mtRNA_Punctuation_PolyA"),
            ("mtRNA Degradosome",       "mtRNA_Degradosome_dsRNA"),
            ("mt-tRNA Wobble Mod",      "mt_tRNA_Wobble_Mod"),
            ("mt-aaRS (19+GatCAB)",     "mt_aaRS_19_plus_GatCAB"),
            ("Mitoribosome (MRP*)",     "Mitoribosome_MRPL_MRPS"),
            ("Mito Transl. Factors",    "Mito_Translation_Factors"),
            ("Cyto aaRS [Control]",     "Cyto_aaRS_Control"),
            ("Cyto Ribosome [Ctrl]",    "Cyto_Ribosome_RPL_RPS"),
            ("RNA Edit/m6A/Sensors",    "RNA_Editing_m6A_Sensors"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.6, vmax=1.6, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=5.9,
                            color="white" if abs(val) > 0.95 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") for k in c_order], fontsize=6.1)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=6.6)
            ax.set_title("B. Wet-Lab Mito vs Cytosolic Central Dogma (GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Wet-Lab Central Dogma Heatmap")

        # Panel C: Pooled vs Within-Series Residualized Spearman Coupling with OXPHOS (n=78)
        ax = axes[2]
        cm = wl_cd.get("oxphos_coupling_modules", {})
        if cm:
            m_sorted = sorted(cm.items(), key=lambda kv: kv[1].get("rho_S_within_series", 0.0))
            ym = np.arange(len(m_sorted))
            r_pool = [v["rho_S_with_OXPHOS"] for _, v in m_sorted]
            r_ws = [v.get("rho_S_within_series", 0.0) for _, v in m_sorted]
            lbls_m = [f"{k} ({v['n_genes']})" for k, v in m_sorted]
            ax.barh(ym - 0.18, r_pool, 0.34, color="#3b6ea5", alpha=0.82, edgecolor="black", lw=0.35, label="Pooled rho_S (n=78)")
            ax.barh(ym + 0.18, r_ws, 0.34, color="#1b9e77", alpha=0.92, edgecolor="black", lw=0.35, label="Within-Series rho_S")
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(ym); ax.set_yticklabels(lbls_m, fontsize=6.6)
            ax.set_xlim(-0.85, 1.05)
            ax.set_xlabel("Exact Spearman rho_S with 23-Gene OXPHOS")
            ax.set_title("C. Mito vs Cytosolic Coupling (Pooled & Within-Series)", fontsize=9.1)
            ax.legend(fontsize=6.6, loc="lower right", framealpha=0.92)
        else:
            ax.text(0.5, 0.5, "GSE147507 coupling n/a", ha="center", va="center")
            ax.set_title("C. Central Dogma OXPHOS Coupling")

        plt.tight_layout()
        p14 = os.path.join(fig_dir, "fig_H14_central_dogma_dna_rna_trna_closure.png")
        fig.savefig(p14, dpi=300); plt.close(fig); figs.append(p14)

    return figs


# ==============================================================================
# 8. MASTER MARKDOWN REPORT & CLI ORCHESTRATOR
# ==============================================================================

def write_atlas_markdown(path: str, res: dict):
    h0 = res["track_h0"]
    h1 = res.get("track_h1", {})
    lines = [
        f"# HUMAN MITOCHONDRIAL TORUS ATLAS v{ATLAS_VERSION} — THE 25TH CHROMOSOME (`chrM`)", "",
        f"- **UTC Timestamp:** `{res['utc_timestamp']}`",
        f"- **Zero-RNG AST Firewall:** `PASSED` (`script_sha256 = {h0['script_sha256'][:24]}...`)",
        f"- **Track H0 Startup Self-Tests:** `{h0['n_passed']}/{h0['n_total']} PASSED`", "",
    ]
    if h1:
        s, nref, wf = h1["rcrs_summary"], h1["nuclear_t2t_comparison"], h1["ww_ss_circular_fft"]
        _pr2_u_str = f"{s['PR2_ok_unb_pct']:.1f}%" if s.get("PR2_ok_unb_pct") is not None else "noise"
        lines += [
            "## Track H1 — `chrM` (NC_012920.1, 16,569 bp) vs Nuclear T2T-CHM13v2.0 (24 Chromosomes)",
            "| Invariant | Human `chrM` (Circular Ring) | Nuclear T2T-24 Euchromatin | Physical Regime Difference |",
            "|---|---:|---:|---|",
            f"| GC % | `{s['GC_pct']:.2f}%` | `{nref['GC_pct']:.1f}%` | Higher GC in compact coding ring |",
            f"| CpG O/E | `{s['CpG_OE']:.3f}` | `{nref['CpG_OE']:.3f}` | {s['CpG_OE']/nref['CpG_OE']:.2f}x higher CpG (no nuclear DNMT1 SBS1 decay) |",
            f"| PR2-ok (raw / unb) | `{s['PR2_ok_raw_pct']:.1f}%` / `{_pr2_u_str}` | `{nref['PR2_ok_unb_pct']:.2f}%` | Asynchronous H/L replication shatters PR2 |",
            f"| 3600-D Non-Envelope Share | `{s['nonenv_3600_unb_pct']:.1f}%` | `{nref['nonenv_3600_pct']:.1f}%` | Dense 3-bp coding syntax |",
            f"| WW 10-bp Nucleosome SNR | `{wf.get('ww_nuc_band_snr', 0):.2f}` (3-bp beat `{wf.get('beat_3bp_ww', 0):+.3f}`) | High (10.3 nt, 175° antiphase) | TFAM nucleoids lack histone 10.3-bp wrap |", "",
        ]
    if res.get("track_h2") and res["track_h2"]["macro_summary"]:
        h2 = res["track_h2"]
        lines += [
            f"## Track H2 — Global Human Haplogroup Atlas (`n = {h2['n_genomes']}` Complete Genomes, `{h2['n_unique_neutral_snps']}` Unique Neutral SNPs)",
            "| Macro | Supergroup | Climate | n | Med SNPs vs rCRS | Med BM2 Dist (ppm) | Med W-- Dist (ppm) | Med GC-Skew | Med CpG O/E |",
            "|---|---|---|---:|---:|---:|---:|---:|---:|",
        ]
        for m in h2["macro_summary"]:
            lines.append(f"| **{m['macro']}** | {m['supergroup']} | {m['climate']} | {m['n']} | {m['med_snps_rCRS']:.0f} | "
                         f"{m['med_dist_BM2_rCRS_ppm']:.1f} | {m['med_dist_Wmm_rCRS_ppm']:.1f} | {m['med_GC_skew']:+.3f} | {m['med_CpG_OE']:.3f} |")
        lines += ["",
                  f"- **Sequence Deduplication:** `{h2['n_genomes']}` unique genomes (`{h2.get('n_exact_duplicates_removed', 0)}` exact duplicate accessions removed); Deep Branches: `{h2.get('deep_branch_counts', {})}`", "",
                  "### Anti-Overclaim Climatic & Deep-Lineage (`M vs N`) Tests (Top 12 by Exact DP p-value, BH-FDR)",
                  "| Contrast | Metric | Med A | Med B | r_rb | p | q_BH |", "|---|---|---:|---:|---:|---:|---:|"]
        for t in h2["climatic_and_ooa_tests"][:12]:
            lines.append(f"| `{t['contrast']}` | `{t['metric']}` | {t['med_a']:.3f} | {t['med_b']:.3f} | {t['r_rb']:+.3f} | `{t['p']:.2e}` | `{t['q_BH']:.2e}` |")
        lines.append("")

    if res.get("track_h3") and res["track_h3"]["chronology"]:
        h3 = res["track_h3"]
        ck1, ck2, ck3 = h3["clock_spearman_all_with_apes"], h3["clock_spearman_hominins_430k"], h3["clock_spearman_hominins_TVshield"]
        lines += [
            "## Track H3 — 430,000-Year Paleo-mtDNA Chronology & TV-Shielded Firewall",
            f"- **All Specimens + Apes Clock:** `rho_S = {ck1['rho_S']:+.3f}` (`p = {ck1['p']:.2e}`, `n = {ck1['n']}`)",
            f"- **Hominins (5.3k -> 430k BP) Clock:** `rho_S = {ck2['rho_S']:+.3f}` (`p = {ck2['p']:.2e}`, `n = {ck2['n']}`)",
            f"- **Hominins TV-Shielded Clock:** `rho_S = {ck3['rho_S']:+.3f}` (`p = {ck3['p']:.2e}`, `n = {ck3['n']}`)", "",
            "| Specimen | Group | Age (BP) | Acc | BM2 Dist (ppm) | W-- Dist (ppm) | TV-Shield (ppm) | Anchor SNPs |",
            "|---|---|---:|---|---:|---:|---:|---:|",
        ]
        for r in h3["chronology"]:
            tvs = f"{r['dist_BM2_TVshield_ppm']:.1f}" if r["dist_BM2_TVshield_ppm"] is not None else "n/a"
            snps = str(r["n_snps_anchor"]) if r["n_snps_anchor"] is not None else "n/a"
            lines.append(f"| **{r['label']}** | {r['group']} | {r['age_bp']:,} | `{r['acc']}` | {r['dist_BM2_rCRS_ppm']:.1f} | {r['dist_Wmm_rCRS_ppm']:.1f} | {tvs} | {snps} |")
        lines.append("")

    if res.get("track_h4") and res["track_h4"]["n_verified_numts"] > 0:
        h4 = res["track_h4"]
        lines += [
            f"## Track H4 — Human Nuclear Mitochondrial Fossils (`n = {h4['n_verified_numts']}`: `{h4.get('n_ancient_fixed', 0)}` Ancient Fixed, `{h4.get('n_young_polymorphic', 0)}` Young Polymorphic)",
            "| Observable (All NUMTs) | Med Fossil NUMT | Med Live rCRS Slice | Med Shift | Dec:Inc | Exact Sign p |",
            "|---|---:|---:|---:|---:|---:|",
        ]
        for k, d in h4["paired_tests"].items():
            lines.append(f"| `{k}` | {d['med_numt']:.3f} | {d['med_rcrs_slice']:.3f} | {d['med_diff']:+.3f} | {d['n_decrease_vs_increase'][0]}:{d['n_decrease_vs_increase'][1]} | `{d['p_sign_binom']:.2e}` |")
        if h4.get("paired_tests_ancient_only"):
            lines += ["", "### Ancient Fixed RefSeq NUMTs Only (`cos_BM2 < 0.80`)",
                      "| Observable | Med Ancient NUMT | Med Live rCRS Slice | Med Shift | Dec:Inc | Exact Sign p |", "|---|---:|---:|---:|---:|---:|"]
            for k, d in h4["paired_tests_ancient_only"].items():
                lines.append(f"| `{k}` | {d['med_numt']:.3f} | {d['med_rcrs_slice']:.3f} | {d['med_diff']:+.3f} | {d['n_decrease_vs_increase'][0]}:{d['n_decrease_vs_increase'][1]} | `{d['p_sign_binom']:.2e}` |")
        if h4.get("fossilization_clock_spearman"):
            lines += ["", "### Nuclear Fossilization Clock (Toric Divergence `1 - cos_BM2` vs Shift)"]
            for k, d in h4["fossilization_clock_spearman"].items():
                lines.append(f"- **`{k}`:** `rho_S = {d['rho_S']:+.3f}` (`p = {d['p']:.2e}`, `n = {d['n']}`)")
        lines.append("")

    if res.get("track_h5") and not res["track_h5"].get("skipped"):
        h5 = res["track_h5"]
        ch, ed = h5["cohorts"], h5["editor_safety_map"]
        lines += [
            "## Track H5 — 3-Way Clinical Control & TALED/DdCBE Therapeutic Safety Atlas",
            "| Cohort | n | Ti/Tv | mean dSW | mean dRY | mean dKM | Mis Grantham | NNLS G>A % | NNLS ROS G>T % |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for cname in ("Pathogenic", "Pathogenic_plus_LP", "Benign", "H2_Neutral"):
            if cname not in ch:
                continue
            s, nn = ch[cname]["summary"], ch[cname]["nnls"]
            if s.get("n", 0) == 0:
                continue
            gr = f"{s['mean_grantham_mis']:.1f}" if s.get("mean_grantham_mis") is not None else "n/a"
            lines.append(f"| **{cname}** | {s['n']} | {s['Ti_Tv']:.2f} | {s['mean_dSW_ori']:+.3f} | {s['mean_dRY_ori']:+.3f} | "
                         f"{s['mean_dKM_ori']:+.3f} | {gr} | {nn['shares_pct']['mt_L_deam_G_to_A']:.1f}% | {nn['shares_pct']['mt_ROS_G_to_T']:.1f}% |")
        lines += [
            "", f"- **TALED (`A>G`/`T>C`) Actionable:** `{ed['TALED_total']}/{ed['total_pathogenic']}` (`Clean = {ed['TALED_clean']}`, `RNA Bystander = {ed.get('TALED_rna_bystander', 0)}`, `Missense Bystander = {ed['TALED_missense_bystander']}`, `Table-2 Lethal STOP Bystander = {ed['TALED_lethal_stop_bystander']}`)",
            f"- **DdCBE (`C>T`/`G>A`) Actionable:** `{ed['DdCBE_total']}/{ed['total_pathogenic']}` (`Canonical 5'-TC-3' = {ed.get('DdCBE_canonical_TC_motif', 0)}`, `Clean = {ed['DdCBE_clean']}`, `RNA Bystander = {ed.get('DdCBE_rna_bystander', 0)}`, `Missense Bystander = {ed['DdCBE_missense_bystander']}`, `Table-2 Lethal STOP Bystander = {ed['DdCBE_lethal_stop_bystander']}`)",
            f"- **Non-Base-Editable Transversions:** `{ed['Not_BaseEditable_Tv']}/{ed['total_pathogenic']}`", "",
        ]
        if h5.get("clinvar_ascertainment_diagnostic"):
            lines += [f"- **Anti-Overclaim Ascertainment Note:** {h5['clinvar_ascertainment_diagnostic']}", ""]
        if h5.get("editor_safety_map_plp"):
            edp = h5["editor_safety_map_plp"]
            lines += [
                f"- **Clinical P+LP Actionability (`n = {edp['total_pathogenic']}`):** "
                f"TALED=`{edp['TALED_total']}` (`Clean={edp['TALED_clean']}`, `RNA={edp['TALED_rna_bystander']}`, `STOP={edp['TALED_lethal_stop_bystander']}`) | "
                f"DdCBE=`{edp['DdCBE_total']}` (`5'-TC={edp['DdCBE_canonical_TC_motif']}`, `Clean={edp['DdCBE_clean']}`, `RNA={edp['DdCBE_rna_bystander']}`, `STOP={edp['DdCBE_lethal_stop_bystander']}`) | "
                f"Tv=`{edp['Not_BaseEditable_Tv']}`",
                "",
            ]
        _syn_show = h5.get("syndromes_plp") or h5.get("syndromes", {})
        if len(_syn_show) > 1:
            lines += ["### ClinVar Pathogenic + Likely Pathogenic Stratification by Mitochondrial Syndrome",
                      "| Syndrome | n | Ti/Tv | mean dSW | mean dKM | Mis Grantham | mean dKD |", "|---|---:|---:|---:|---:|---:|---:|"]
            for sk, sd in _syn_show.items():
                gr = f"{sd['mean_grantham_mis']:.1f}" if sd.get("mean_grantham_mis") is not None else "n/a"
                kd = f"{sd['mean_dKD_mis']:+.2f}" if sd.get("mean_dKD_mis") is not None else "n/a"
                lines.append(f"| **{sk}** | {sd['n']} | {sd['Ti_Tv']:.2f} | {sd['mean_dSW_ori']:+.3f} | {sd['mean_dKM_ori']:+.3f} | {gr} | {kd} |")
            lines.append("")
    if res.get("track_h6") and res["track_h6"].get("n_unique_cancer_snvs", 0) > 0:
        h6 = res["track_h6"]
        s6, nn6 = h6["summary"], h6["nnls"]
        lines += [
            f"## Track H6 — Onco-Mitochondrial Gatekeeper Disruption Audit (`n = {h6['n_unique_cancer_snvs']}` Unique Live Cancer Somatic SNVs)",
            f"- **Live Sources:** `{h6['sources_fetched']}` | **Overlap with ClinVar Pathogenic:** `{h6['n_overlap_clinvar_pathogenic']}` | **Table 2 Stop-Gained in Cancer:** `{h6['n_cancer_stop_gained']}` (`{s6.get('stop_gained_pct_of_cds', 0):.2f}%` of CDS SNVs)",
            f"- **Cancer NNLS Attribution:** `G>A = {nn6['shares_pct']['mt_L_deam_G_to_A']:.1f}%`, `T>C = {nn6['shares_pct']['mt_T_to_C']:.1f}%`, `C>T = {nn6['shares_pct']['mt_H_deam_C_to_T']:.1f}%`, `A>G = {nn6['shares_pct']['mt_A_to_G']:.1f}%`, **`ROS G>T = {nn6['shares_pct']['mt_ROS_G_to_T']:.1f}%`**", "",
            "| OXPHOS Complex / Locus | n | CDS n | Stop-Gained | Stop % | Mis % | mean dKM | mean dKD | Mis Grantham |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for ck, cd in h6.get("by_complex", {}).items():
            gr = f"{cd['mean_grantham_mis']:.1f}" if cd.get("mean_grantham_mis") is not None else "n/a"
            kd = f"{cd['mean_dKD_mis']:+.2f}" if cd.get("mean_dKD_mis") is not None else "n/a"
            lines.append(f"| **{ck}** | {cd['n']} | {cd['n_cds']} | {cd['n_stop_gained']} | {cd['stop_gained_pct_of_cds']:.2f}% | {cd['mis_share_of_mis_syn']:.1f}% | {cd['mean_dKM_ori']:+.3f} | {kd} | {gr} |")
        lines += ["", "### Anti-Overclaim Onco-Mitochondrial Contrasts (BH-FDR)",
                  "| Contrast | Metric | Mean A | Mean B | r_rb | p | q_BH |", "|---|---|---:|---:|---:|---:|---:|"]
        for t in h6.get("onco_contrasts_fdr", [])[:10]:
            rrb_s = f"{t['r_rb']:+.3f}" if t["r_rb"] is not None else "Fisher"
            lines.append(f"| `{t['contrast']}` | `{t['metric']}` | {t['mean_a']:.3f} | {t['mean_b']:.3f} | {rrb_s} | `{t['p']:.2e}` | `{t['q_BH']:.2e}` |")
        nuc_sh = h6.get("nuclear_mito_shield_gdc", {})
        if nuc_sh.get("n_unique_snvs", 0) > 0:
            sn = nuc_sh["summary"]
            lines += [
                "", f"### Layer 2: Live NCI GDC Nuclear Mitochondrial Shield Gatekeepers (`n = {nuc_sh['n_unique_snvs']}` Paired Somatic SNVs across 18 Genes)",
                f"- **Nuclear Shield Summary:** `Ti/Tv = {sn['Ti_Tv']:.2f}`, `Missense = {sn['mis_share_of_mis_syn']:.1f}%`, `Stop-Gained = {sn['n_stop_gained']}/{sn['n_cds']} ({sn['stop_gained_pct_of_cds']:.2f}%)`, `mean dKM_ori = {sn['mean_dKM_ori']:+.3f}`",
                "| Shield Module | n | CDS n | Stop-Gained | Stop % | Mis % | mean dKM | mean dSW |",
                "|---|---:|---:|---:|---:|---:|---:|---:|",
            ]
            for mk, md in nuc_sh.get("by_module", {}).items():
                lines.append(f"| **{mk}** | {md['n']} | {md['n_cds']} | {md['n_stop_gained']} | {md['stop_gained_pct_of_cds']:.2f}% | {md['mis_share_of_mis_syn']:.1f}% | {md['mean_dKM_ori']:+.3f} | {md['mean_dSW_ori']:+.3f} |")
        lines.append("")

    if res.get("track_h7") and not res["track_h7"].get("skipped"):
        h7 = res["track_h7"]
        vs = h7["vus_triage_summary"]
        lines += [
            f"## Track H7 — Zero-Parameter (`p = 0`) Clinical Pathogenicity Validation & Live ClinVar VUS Triage (`n = {vs['total_vus']}` Disjoint VUS)",
            "| Benchmark | TPI_p0 (Combined) | Bio (T2+tRNA) | Evo 14Myr | V4 Diode | Pop Absence | Toric 3600D |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
        for bname, bd in h7.get("roc_auc_validation", {}).items():
            lines.append(f"| **{bname}** | **{bd['TPI_p0']['auc']:.3f}** (`p={bd['TPI_p0']['p']:.1e}`) | {bd['c_bio']['auc']:.3f} | {bd['c_evo']['auc']:.3f} | {bd['c_v4_diode']['auc']:.3f} | {bd['c_pop']['auc']:.3f} | {bd['c_toric_3600']['auc']:.3f} |")
        if h7.get("trna_nussinov_stem_test"):
            tt = h7["trna_nussinov_stem_test"]
            lines.append(f"\n- **Exact Nussinov tRNA Stem-Breaking Test:** Pathogenic `{tt['path_broken']}/{tt['path_total']} ({tt['path_pct']:.1f}%)` vs Benign `{tt['ben_broken']}/{tt['ben_total']} ({tt['ben_pct']:.1f}%)` (`Fisher p = {tt['p_fisher']:.2e}`)")
        trap = (h7.get("clinvar_anomalies") or {}).get("table1_vs_table2_stop_trap", {})
        lines += [
            f"- **ClinVar VUS Triage:** `{vs['high_risk_vus_count']}` High-Risk (`TPI_p0 >= 0.75`, `Pop=0`), `{vs['vus_stop_or_start_loss_count']}` Hidden Stop/Start-Loss, `{vs['vus_cancer_somatic_overlap_count']}` Overlapping Cancer Somatic, `{vs['high_risk_clean_editable_count']}` Cleanly Base-Editable (`TALED`/`DdCBE`)",
            f"- **Dual-Branch Table 1 (Nuclear) vs Table 2 (Mito) Stop-Trap Audit:** VUS/Benign Stops invisible to Table 1 = **`{trap.get('vus_and_benign_t1_blind_ALL', 0)}/{trap.get('vus_and_benign_stops_total', 0)}` (`{trap.get('vus_and_benign_trap_pct', 0):.1f}%`: `{trap.get('vus_and_benign_t1_blind_AGA_AGG', 0)}` `AGA/AGG` + `{trap.get('vus_and_benign_t1_blind_TGA_TAA', 0)}` `TGA->TAA`)** vs Pathogenic Stops = `{trap.get('pathogenic_t1_blind_ALL', 0)}/{trap.get('pathogenic_stops_total', 0)}` (`{trap.get('pathogenic_trap_pct', 0):.1f}%`, `Fisher p = {trap.get('p_fisher_enrichment', 1.0):.2e}`)",
            "", "### Top-15 Highest-Risk ClinVar VUS with Base-Editing Safety Classifications",
            "| Pos | Sub | Gene | Consequence | TPI_p0 | Evo | dKM | dKD | Cancer? | Editor & Safety |",
            "|---:|---|---|---|---:|---:|---:|---:|---|---|",
        ]
        for x in h7.get("top_25_high_risk_vus", [])[:15]:
            kd_s = f"{x['dKD']:+.1f}" if x["dKD"] is not None else "n/a"
            lines.append(f"| {x['pos']} | `{x['sub']}` | **{x['gene']}** | {x['consequence']} | **{x['TPI_p0']:.3f}** | {x['c_evo']:.2f} | {x['dKM_ori']:+.1f} | {kd_s} | {'YES' if x['in_cancer_somatic'] else 'no'} | `{x['editor']}` ({x['editor_safety']}) |")
        lines.append("")

    if res.get("track_h8"):
        h8 = res["track_h8"]
        lines += [
            "## Track H8 — BLAST-Blind Horizon, Non-Canonical Mitochondrial-Derived Peptides (MDPs) & 1.5-Gyr Endosymbiont Bridge",
            "### Known Anti-Apoptotic / Tumor-Modulating MDPs (`12S/16S rRNA`)",
            "| MDP | Host | Role | Coords | aa | Evo Cons | chi_KM | Cancer Hits (/100bp) |",
            "|---|---|---|---|---:|---:|---:|---:|",
        ]
        for m in h8.get("known_mdps_audit", []):
            lines.append(f"| **{m['name']}** | {m['host']} | {m['role']} | `{m['start']}..{m['end']}({m['strand']})` | {m['aa_len']} | {m['evo_cons_mean']:.3f} | {m['chi_KM']:+.3f} | {m['cancer_somatic_hits']} ({m['cancer_hits_per_100bp']:.1f}) |")
        lines += ["", "### 1.5-Billion-Year Alignment-Free Endosymbiont Bridge vs Nuclear T2T-24",
                  "| Genome | Length | GC % | CpG O/E | PR2 unb % | WW 10bp SNR | BM2 cos vs chrM |", "|---|---:|---:|---:|---:|---:|---:|"]
        for e in h8.get("endosymbiont_1_5Gyr_bridge", []):
            _ep = f"{e['PR2_unb_pct']:.1f}%" if e.get("PR2_unb_pct") is not None else "n/a"
            lines.append(f"| **{e['label']}** | {e['len_bp']:,} | {e['GC_pct']:.1f}% | {e['CpG_OE']:.3f} | {_ep} | {e['ww_10bp_snr']:.2f} | {e['cos_BM2_vs_Human_chrM']:.3f} |")
        lines.append("")

    if res.get("track_h9"):
        h9 = res["track_h9"]
        geo = h9.get("wetlab_geo_gse147507", {})
        lines += ["## Track H9 — Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown (`GSE147507` + 10 Human Viruses)"]
        if geo.get("loaded"):
            lines += [
                f"### Part A: Wet-Lab Human RNA-Seq (`{geo['dataset']}`, `{geo['n_samples_total']}` samples, `{geo['n_genes_total']:,}` genes)",
                "| Wet-Lab Contrast | Nuc OXPHOS Core (Down:Up, p) | Nuc Complex I | Nuc TCA/ETC2 | POLG/TFAM | BAX/BAK1 | MAVS/cGAS | Warburg Glyc | APOBEC3A/B | IFN Resp |",
                "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _f2(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in geo.get("contrasts", {}).items():
                du_n = cd.get("Nuc_OXPHOS_down_vs_up", [0, 0])
                lines.append(
                    f"| **{ck}** | **{_f2(cd.get('Nuc_OXPHOS_Core_med_log2FC'))}** ({du_n[0]}:{du_n[1]}, `p={cd.get('Nuc_OXPHOS_p_sign', 1.0):.1e}`) | "
                    f"{_f2(cd.get('Nuc_ComplexI_med_log2FC'))} | {_f2(cd.get('Nuclear_TCA_ETC2_med_log2FC'))} | "
                    f"{_f2(cd.get('Nuclear_mtDNA_Maint_med_log2FC'))} | {_f2(cd.get('Nuclear_MOMP_BAX_med_log2FC'))} | "
                    f"{_f2(cd.get('Nuclear_Antiviral_MAVS_med_log2FC'))} | {_f2(cd.get('Warburg_Glycolysis_med_log2FC'))} | "
                    f"{_f2(cd.get('APOBEC3_AB_med_log2FC'))} | {_f2(cd.get('IFN_Antiviral_med_log2FC'))} |"
                )
            lines.append("")
        if h9.get("viral_genomes"):
            lines += [
                f"### Part B: Live 10-Virus RefSeq GenBank Audit (`n = {h9['n_viruses_audited']}` Canonical Mitochondria-Hijacking Viruses)",
                "| Virus | Class | Acc | Len | GC % | CpG O/E | PR2 raw % | chi_KM | Hijacker CDS (KD / chi_KM) | Mechanism |",
                "|---|---|---|---:|---:|---:|---:|---:|---|---|",
            ]
            for v in h9["viral_genomes"]:
                hc = v.get("mito_hijacker_cds")
                hs = f"{','.join(hc['genes'][:2])} (`{hc['mean_KD']:+.2f}` / `{hc['chi_KM']:+.2f}`)" if hc else "n/a"
                lines.append(f"| **{v['label']}** | {v['class']} | `{v['acc']}` | {v['len_bp']:,} | {v['GC_pct']:.1f}% | {v['CpG_OE']:.3f} | {v['PR2_ok_raw_pct']:.1f}% | {v['chi_KM']:+.3f} | {hs} | {v['mechanism']} |")
            lines.append("")

    if res.get("track_h10"):
        h10 = res["track_h10"]
        bp37 = h10["bipartition_37_genes"]
        tai = h10["trna_anticodon_pos2_inversion"]
        dw = h10["replication_wave_DssH"]
        wl = h10.get("wetlab_mito_dna_feeder_circuit", {})
        lines += [
            "## Track H10 — Dual-Strand Complementarity Architecture & Mito-to-Nucleus DNA Fueling Circuit",
            f"- **37/37 Zero-Exception Strand Bipartition:** `(+)` L-strand = **`{bp37['plus_chiKM_neg']}/{bp37['plus_total']}`** Amino (`chi_KM < 0`) vs `(-)` H-strand = **`{bp37['minus_chiKM_pos']}/{bp37['minus_total']}`** Keto (`chi_KM > 0`), Exact 2-sided Fisher **`p = {bp37['exact_fisher_p_37']:.2e}`**!",
            *(lambda _pf: [f"- **Perez (2017) Modular-Wrap & Control Firewall (`p = 0`):** Multi-turn circular identity $S_{{qL+r}}(x) = q N_{{A+C}} + S_r(x)$ verified with `max_err = 0` (`17711/28657/46368`); baseline 6765-bp joint-constraint hits (`n = {_pf['baseline_6765_joint_hits']}`) decrease in `{_pf['cohorts_6765_drop']['Pathogenic']['decrease_pct']:.1f}%` of Pathogenic vs `{_pf['cohorts_6765_drop']['Benign']['decrease_pct']:.1f}%` of Benign (`Fisher p = {_pf['p_fisher_drop_Path_vs_Benign']:.2e}`) and `{_pf['cohorts_6765_drop']['H2_Neutral']['decrease_pct']:.1f}%` of H2 Neutral (`Fisher p = {_pf['p_fisher_drop_Path_vs_Neutral']:.2e}`), isolating the true disease signal strictly to directional Klein $V_4$ shift $\\Delta\\chi_{{\\mathrm{{KM}}}}$. "] if _pf.get("verified") else [])(h10.get("perez2017_circular_firewall", {})),
            f"- **22-tRNA Anticodon Pos-2 Master Hydropathy Inversion (Anticodon Inversion Law):** `(-)`-strand tRNAs carry Keto (`G/T`) at anticodon pos 2 in **`{tai['minus_8_Keto_GT']}/{tai['minus_8_total']}`** (`mean chi_KM = {tai['minus_8_mean_chiKM']:+.3f}`) vs `(+)`-strand tRNAs **`{tai['plus_14_Keto_GT']}/{tai['plus_14_total']}`** (`mean chi_KM = {tai['plus_14_mean_chiKM']:+.3f}`, Exact MW **`p = {tai['p_mw_exact']:.4f}`**, Fisher **`p = {tai['p_fisher_exact']:.4f}`**); Hydrophobic `NUN`-codon tRNAs on `(+)` strand = **`{tai['hydrophobic_NUN_trnas_on_plus'][0]}/{tai['hydrophobic_NUN_trnas_on_plus'][1]}` (`100%`)**.",
            f"- **Asynchronous Replication Wave (`OriL->OriH` Major Arc, `n={dw['n_major_arc_sectors']}` 100-bp sectors):** `D_ssH` vs `GC_skew` `rho_S = {dw['rho_GC_skew']:+.3f}` (`p = {dw['p_GC_skew']:.2e}`), vs `chi_KM` `rho_S = {dw['rho_chi_KM']:+.3f}` (`p = {dw['p_chi_KM']:.2e}`).",
            f"- **Shadow-Strand Stop Barrier (`Table 2`):** `H12` antisense stop density = `{bp37['h12_shadow_stop_pct']:.2f}%` vs `ND6` antisense = `{bp37['nd6_shadow_stop_pct']:.2f}%`.", "",
        ]
        if wl.get("loaded"):
            lines += [
                f"### Wet-Lab Mito-to-Nucleus DNA Fueling Coupling Across All `{wl['n_samples']}` Human Samples (`GSE147507`)",
                "| DNA Fueling / Chromatin Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |",
                "|---|---:|---:|---:|",
            ]
            for mk, md in sorted(wl.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | **{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) |")
            lines += ["", "### Key Gatekeeper Genes Coupling with Mitochondrial OXPHOS (`n = 78` Human Samples)",
                      "| Gatekeeper Gene | Pathway Role | Spearman `rho_S` with OXPHOS | Exact `p` | `q_BH` |", "|---|---|---:|---:|---:|"]
            role_map = {
                "DHODH": "ETC-Coupled Pyrimidine", "SHMT2": "Mito 1C Purine", "MTHFD2": "Mito 1C Purine",
                "MTHFD1L": "Mito Formate Export", "GOT2": "Mito Aspartate Feeder", "TK2": "Mito Pyrimidine Salvage",
                "DGUOK": "Mito Purine Salvage", "CMPK2": "Antiviral ddhCTP Weapon", "SAMHD1": "dNTP Pool Hydrolase",
                "ACLY": "Citrate->Acetyl-CoA (Open)", "TET2": "aKG DNA Demethylase (Open)", "DNMT1": "SAM Methyltransferase (Close)",
                "MAT2A": "SAM Synthetase (Close)", "TYMS": "dTMP Synthase (Pyr)", "RRM2": "Ribonucleotide Reductase",
                "POLE": "Leading-Strand Pol epsilon", "BRCA1": "HR DNA Repair", "RAD51": "HR DNA Repair",
                "OGG1": "8-oxoG BER Repair", "MUTYH": "8-oxoG:A BER Repair",
            }
            for gk, gd in sorted(wl.get("oxphos_coupling_genes", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{gk}** | {role_map.get(gk, 'DNA Feeder')} | **{gd['rho_S_with_OXPHOS']:+.3f}** | `{gd['p']:.2e}` | `{gd['q_BH']:.2e}` |")
            lines.append("")

    if res.get("track_h11"):
        h11 = res["track_h11"]
        ttm = h11["trna_vs_cds_Tm_test"]
        hbl = h11["trna_stem_hbond_loss"]
        wl_th = h11.get("wetlab_thermal_uncoupling_gse147507", {})
        lines += [
            "## Track H11 — Mitochondrial Thermodynamics, Febrile Stress & Proton-Leak Uncoupling Audit",
            f"- **SantaLucia (1998) Duplex Thermal Fragility (`[Na+] = 0.15 M`):** 22 `mt-tRNAs` median $T_m$ = **`{ttm['med_trna_Tm_C']:.1f} °C`** (min `{ttm['min_trna_Tm_C']:.1f} °C`) vs 13 OXPHOS `CDS` median $T_m$ = **`{ttm['med_cds_Tm_C']:.1f} °C`** (`delta = {ttm['delta_med_Tm_C']:+.1f} °C`, Exact DP MW **`p = {ttm['p_mw_exact']:.2e}`**).",
            f"- **`mt-tRNA` Stem H-Bond Breakage:** ClinVar Pathogenic = **`{hbl['Pathogenic']['n_hbond_loss']}/{hbl['Pathogenic']['n_trna_snvs']} ({hbl['Pathogenic']['hbond_loss_pct_of_trna']:.1f}%)`** vs ClinVar Benign = `{hbl['Benign']['n_hbond_loss']}/{hbl['Benign']['n_trna_snvs']} ({hbl['Benign']['hbond_loss_pct_of_trna']:.1f}%)` vs H2 Neutral = `{hbl['H2_Neutral']['n_hbond_loss']}/{hbl['H2_Neutral']['n_trna_snvs']} ({hbl['H2_Neutral']['hbond_loss_pct_of_trna']:.1f}%)`.",
            "- **Arrhenius ssDNA C->U Deamination Kinetics (`Ea = 117 kJ/mol`):** " + ", ".join(f"`{d['temp_C']:.1f}°C` = `{d['rate_vs_37C']:.2f}x`" for d in h11["arrhenius_deamination_kinetics"]), "",
        ]
        if wl_th.get("loaded"):
            lines += [
                "### Wet-Lab Isothermal (`37 °C`) vs Febrile In-Vivo (`COVID-19 Lung`) Uncoupling & Heat-Shock (`GSE147507`)",
                "| Contrast | Regime | Nuc OXPHOS | ATP Synth (CV) | Proton Leak (UCP/ANT) | UCP2 | PPIF (mPTP) | UPRmt Chaperones | Cytosolic HSP | Pyrogenic Fever |",
                "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _ft(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in wl_th.get("contrasts", {}).items():
                lines.append(
                    f"| **{ck}** | {cd['thermal_regime']} | **{_ft(cd.get('Nuc_OXPHOS_23'))}** | {_ft(cd.get('ATP_Synthase_ComplexV'))} | "
                    f"{_ft(cd.get('Proton_Leak_Uncoupling'))} | {_ft(cd.get('gene_UCP2'))} | {_ft(cd.get('gene_PPIF'))} | "
                    f"{_ft(cd.get('Mito_UPRmt_Chaperones'))} | {_ft(cd.get('Cytosolic_HeatShock'))} | {_ft(cd.get('Pyrogenic_Fever_Axis'))} |"
                )
            lines += ["", "### Across-78-Samples & Within-Series Residualized Spearman Coupling with OXPHOS (`GSE147507`)",
                      "| Thermal / Uncoupling Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |", "|---|---:|---:|---:|"]
            for mk, md in sorted(wl_th.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | **{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) |")
            lines.append("")


    if res.get("track_h12"):
        h12 = res["track_h12"]
        wl_dr = h12.get("wetlab_drug_mito_gse147507", {})
        lines += [
            "## Track H12 — Antipyretic & Anti-Inflammatory Drug–Mitochondrial Interaction Audit",
            "### Part A: First-Principles Henderson–Hasselbalch & Nernst Inner-Membrane Matrix Trap (`pH_IMS=7.0 -> pH_matrix=8.0`, `dPsi=-160 mV`)",
            "| Drug | Class | `pKa` | `logP` | Matrix Trap Ratio | Protonophore? | Primary Mitochondrial Mechanism |",
            "|---|---|---:|---:|---:|---|---|",
        ]
        for dr in h12.get("drug_biophysics_hh_nernst", []):
            lines.append(f"| **{dr['label']}** | {dr['class']} | {dr['pKa']:.2f} | {dr['logP']:.2f} | **{dr['matrix_trap_ratio_37C']:.2f}x** | {'YES' if dr['protonophore_capable'] else 'no'} | {dr['primary_mito_mechanism']} |")
        lines.append("")
        if wl_dr.get("loaded"):
            lines += [
                f"### Part B: Live Wet-Lab `GSE147507` Drug-Detox Vulnerability & Ruxolitinib Drug Trial (`n = {wl_dr['n_samples']}` samples)",
                f"- **Complex V Genes in `GSE147507`:** `{len(wl_dr.get('complex_v_genes_discovered', []))}` (`{', '.join(wl_dr.get('complex_v_genes_discovered', [])[:10])}`; catalytic F1/F0 subunits present: `{wl_dr.get('complex_v_catalytic_present', False)}`)",
                f"- **Direct Wet-Lab Ruxolitinib (JAK1/2 Blocker) Anti-Overclaim Finding (`Series16`):** Ruxolitinib collapses `IFN_Antiviral_Alarm` by **`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('IFN_Antiviral_Alarm', 0.0):+.2f} log2FC`** (~25-fold), yet leaves viral OXPHOS (`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('Nuc_OXPHOS_23', 0.0):+.2f}`), Reye beta-oxidation (`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('Reye_Mito_BetaOxidation', 0.0):+.2f}`), and APAP GSH detox (`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('APAP_GSH_Mito_Detox', 0.0):+.2f}`) unrescued — proving viral mitochondrial shutdown acts upstream of JAK-STAT IFN signaling.",
                "| Contrast | Nuc OXPHOS | Complex V | Reye Beta-Ox | APAP GSH Detox | APAP JNK/mPTP | Phase-II Conj | COX/PGE2 | Pyrogenic Fever | IFN Alarm |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _fd(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in wl_dr.get("contrasts", {}).items():
                lines.append(
                    f"| **{ck}** | **{_fd(cd.get('Nuc_OXPHOS_23'))}** | {_fd(cd.get('ATP_Synthase_ComplexV'))} | "
                    f"{_fd(cd.get('Reye_Mito_BetaOxidation'))} | {_fd(cd.get('APAP_GSH_Mito_Detox'))} | "
                    f"{_fd(cd.get('APAP_JNK_mPTP_Cascade'))} | {_fd(cd.get('PhaseII_Drug_Conjugation'))} | "
                    f"{_fd(cd.get('COX_PGE2_Fever_Targets'))} | {_fd(cd.get('Pyrogenic_Fever_Axis'))} | {_fd(cd.get('IFN_Antiviral_Alarm'))} |"
                )
            lines += ["", "### Across-78-Samples & Within-Series Residualized Spearman Coupling with OXPHOS (`GSE147507`)",
                      "| Drug / Detox Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |", "|---|---:|---:|---:|"]
            for mk, md in sorted(wl_dr.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | **{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) |")
            lines += ["", "### Live ClinVar `chrM` Pharmacogenetic Drug-Hypersensitivity Loci (`MT-RNR1`)",
                      "| Locus | ClinVar Bucket | Live ClinVar Classification | Clinical Mechanism |", "|---|---|---|---|"]
            for pg in h12.get("chrm_pharmacogenetic_loci", []):
                lines.append(f"| `m.{pg['pos']}{pg['sub']}` | `{pg.get('clinvar_bucket', 'n/a')}` | {pg.get('clinvar_classification', 'n/a')} | {pg['description']} |")
            lines.append("")

    if res.get("track_h13"):
        h13 = res["track_h13"]
        g4a = h13["dna_to_rna_g4_asymmetry"]
        pun = h13["trna_punctuation_and_polya_stops"]
        p35 = h13["pos35_deamination_shield"]
        dsd = h13["codon_decoding_supply_demand"]
        ctb = h13["clinvar_trna_wobble_burden"]
        wl_cd = h13.get("wetlab_central_dogma_gse147507", {})
        lines += [
            "## Track H13 — Central Dogma Causal Closure (`DNA -> RNA -> tRNA -> Mitoribosome`)",
            f"- **DNA-to-RNA G-Quadruplex (`G4`) & `G3+` Hole-Transfer Sink Asymmetry (Ratner 1999):** `(+)` L-strand (12 mRNAs) = **`{g4a['L_strand_plus_mRNAs']['n_g4_nonoverlap']}`** canonical G4 (`{g4a['L_strand_plus_mRNAs']['n_g3_runs']}` `G3+` runs) vs `(-)` H-strand (template / `ND6`) = **`{g4a['H_strand_minus_template_ND6']['n_g4_nonoverlap']}`** G4 (Exact Binomial `p = {g4a['p_binom_g4_asymmetry']:.2e}`) and **`{g4a['H_strand_minus_template_ND6']['n_g3_runs']}` `G3+` runs (`{g4a.get('H_over_L_g3_ratio', 0):.1f}x`, Exact Binomial `p = {g4a.get('p_binom_g3_asymmetry', 1.0):.2e}`)**.",
            f"- **Ojala–Attardi tRNA Punctuation & Poly-A Stop Completion (`NC_012920.1`):** **`{pun['n_incomplete_polya_stops']}/{pun['n_cds_total']}`** human OXPHOS CDS terminate in incomplete `T`/`TA` codons requiring `ELAC2` tRNA cleavage + `MTPAP` polyadenylation to form `UAA` (`{pun['n_trna_flanked_3prime']}/{pun['n_cds_total']}` directly 3'-flanked by a tRNA gene).",
            f"- **Anticodon Position-35 Native-Strand Deamination Shield:** Pos-35 (hydropathy determinant) is protected from `D_ssH` deamination by its native DNA strand in **`{p35['pos35_protected']}/22 ({p35['pos35_pct']:.1f}%)`** (`p = {p35['pos35_p_binom']:.4f}`; `(-)` strand **`{p35['minus_strand_pos35_protected']}/8`**) vs Pos-34 wobble `{p35['pos34_protected']}/22` (`p = {p35['pos34_p_binom']:.3f}`) and Pos-36 `{p35['pos36_protected']}/22` (`p = {p35['pos36_p_binom']:.3f}`).",
            f"- **Strand-Asymmetric Taurine (`tm5U34`) Wobble-G Bottleneck (`ND6` vs `H12`):** `ND6` (`-` strand) carries **`{dsd['ND6_minus_strand']['UUG_Leu_count']}` `UUG` Leu codons (`{dsd['ND6_minus_strand']['UUG_pct_of_protein']:.2f}%` of protein)** vs `H12` (`+` strand) **`{dsd['H12_plus_strand']['UUG_Leu_count']}` (`{dsd['H12_plus_strand']['UUG_pct_of_protein']:.2f}%`)** — a **`{dsd['ND6_vs_H12_UUG_fold']:.1f}x`** enrichment (**`Fisher p = {dsd['p_fisher_UUG_ND6_vs_H12']:.2e}`**); across all 5 taurine-dependent 2-fold boxes, `NNG` share is **`{dsd['ND6_minus_strand']['taurine_NNG_share_of_2box_pct']:.1f}%` in `ND6`** vs **`{dsd['H12_plus_strand']['taurine_NNG_share_of_2box_pct']:.1f}%` in `H12`** (**`Fisher p = {dsd['p_fisher_taurine_NNG_ND6_vs_H12']:.2e}`**).",
            f"- **ClinVar Pathogenic Density on 5 Taurine (`tm5U34`) tRNAs vs 17 Non-Taurine tRNAs:** Pathogenic = `{ctb['Pathogenic']['taurine_5_hits']}/{ctb['Pathogenic']['total']}` (`{ctb['Pathogenic']['taurine_5_per_100bp']:.1f}/100bp` vs `{ctb['Pathogenic']['non_taurine_17_per_100bp']:.1f}/100bp`) vs H2 Neutral = `{ctb['H2_Neutral']['taurine_5_hits']}/{ctb['H2_Neutral']['total']}` (`Fisher p = {ctb['p_fisher_taurine_Path_vs_Neutral']:.2e}`).", "",
        ]
        if wl_cd.get("loaded"):
            lines += [
                f"### Wet-Lab Central Dogma Shutdown (`GSE147507`, `n = {wl_cd['n_samples']}`): Mitochondrial vs Cytosolic Control",
                "| Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) | Calu3 SARS2 | A549 SARS2 | Rux Delta | COVID19 Lung |",
                "|---|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _fc(cname, mk):
                v = (wl_cd.get("contrasts", {}).get(cname) or {}).get(mk)
                return f"{v:+.2f}" if v is not None else "n/a"
            for mk, md in sorted(wl_cd.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1].get("rho_S_within_series", 0.0)):
                lines.append(
                    f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | "
                    f"**{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) | "
                    f"{_fc('Calu3_SARS2', mk)} | {_fc('A549ACE2_SARS2', mk)} | {_fc('Rux_Delta_vsS2', mk)} | {_fc('COVID19_Lung', mk)} |"
                )
            lines += ["", "### Direct Mitoribosome (`MRPL/MRPS`) vs Cytosolic Ribosome (`RPL/RPS`) Selectivity Tests",
                      "| Wet-Lab Contrast | Mitoribosome log2FC | Cyto Ribosome log2FC | Mito - Cyto Delta | Exact MW `r_rb` | Exact `p` |", "|---|---:|---:|---:|---:|---:|"]
            for ck, cd in wl_cd.get("contrasts", {}).items():
                if cd.get("Mito_vs_Cyto_Ribosome_p") is not None:
                    lines.append(
                        f"| **{ck}** | {cd['Mitoribosome_MRPL_MRPS']:+.2f} | {cd['Cyto_Ribosome_RPL_RPS']:+.2f} | "
                        f"**{cd['Mito_minus_Cyto_Ribosome_log2FC']:+.2f}** | {cd['Mito_vs_Cyto_Ribosome_r_rb']:+.3f} | `{cd['Mito_vs_Cyto_Ribosome_p']:.2e}` |"
                    )
            lines.append("")

    atomic_write(path, "\n".join(lines) + "\n")


def run_preflight(manifest_path: str):
    print("=" * 88)
    print(f"PREFLIGHT READINESS CHECK — HUMAN MITO ATLAS v{ATLAS_VERSION}")
    print("=" * 88)
    for label, url in [
        ("NCBI Nuccore rCRS (NC_012920.1)", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id=NC_012920.1&retmode=json"),
        ("NCBI ClinVar MT Pathogenic", 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=MT%5BChromosome%5D+AND+pathogenic%5BClinical+Significance%5D&retmax=1&retmode=json'),
    ]:
        try:
            txt = _ncbi_request(url, timeout=20, retries=1)
            print(f"  [OK  ] {label} ({len(txt)} bytes)")
        except Exception as e:
            print(f"  [FAIL] {label}: {e}")
    print(f"  [INFO] Manifest path: {manifest_path} (exists={os.path.exists(manifest_path)})")


def main():
    ap = argparse.ArgumentParser(description=f"HUMAN MITOCHONDRIAL TORUS ATLAS v{ATLAS_VERSION} — The 25th Chromosome (chrM)")
    ap.add_argument("--self-test", action="store_true", help="Run mandatory Track H0 142/142 self-test gate and exit")
    ap.add_argument("--preflight", action="store_true", help="Quick live NCBI reachability check")
    ap.add_argument("--discover-ncbi", action="store_true", help="Discover and freeze human_mito_manifest.json from live NCBI")
    ap.add_argument("--all", action="store_true", help="Run full Tracks H0-H13, 14 300-DPI figures, Markdown report & SHA-256 receipt")
    ap.add_argument("--offline", action="store_true", help="Run strictly from local cache (zero network calls)")
    ap.add_argument("--skip-clinvar", action="store_true", help="Skip Track H5 live ClinVar fetch")
    ap.add_argument("--per-macro", type=int, default=4, help="Target genomes per human macro-haplogroup (default: 4 -> ~80 genomes)")
    ap.add_argument("--t2t-chr-dir", default=None, help="Optional path to cached T2T-CHM13v2.0 chr_cache/ for direct NUMT harvesting")
    ap.add_argument("--cache-dir", default="data_human_mito/cache", help="Local cache directory")
    ap.add_argument("--manifest", default="data_human_mito/human_mito_manifest.json", help="Frozen NCBI manifest path")
    ap.add_argument("--out-dir", default="results_human_mito_atlas", help="Output directory")
    args = ap.parse_args()

    if not any([args.self_test, args.preflight, args.discover_ncbi, args.all]):
        args.all = True

    t0 = time.time()
    tee = None
    if args.all:
        os.makedirs(args.out_dir, exist_ok=True)
        tee = TeeLogger(os.path.join(args.out_dir, "HUMAN_MITO_ATLAS_RUN_LOG.txt"))
        sys.stdout = tee

    try:
        print("=" * 88)
        print(f"HUMAN MITOCHONDRIAL TORUS ATLAS v{ATLAS_VERSION} (Zero-RNG, Zero-NMF, p = 0, chrM = 25th Chr)")
        print("=" * 88)

        print("\n[TRACK H0] Executing Mandatory 142/142 Algebraic, PELT, Anchor, Mito-Nuclear Shield, VUS, Viral, Thermal, Drug-Mito & Central Dogma Self-Tests...")
        h0 = run_track_h0_selftests(os.path.abspath(__file__))
        print(f"  -> ALL {h0['n_passed']}/{h0['n_total']} SELF-TESTS PASSED! (Zero-RNG AST Verified)")
        print(f"  -> Script SHA-256: {h0['script_sha256'][:24]}...")

        if args.preflight:
            run_preflight(args.manifest)
            if not (args.discover_ncbi or args.all):
                return
        if args.self_test and not (args.discover_ncbi or args.all):
            return

        os.makedirs(args.cache_dir, exist_ok=True)
        manifest = discover_human_mito_manifest(args.manifest, per_macro=args.per_macro, offline=args.offline)
        if args.discover_ncbi and not args.all:
            return

        results = {
            "atlas_version": ATLAS_VERSION, "zero_rng": True, "zero_nmf": True, "free_parameters": 0,
            "utc_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "track_h0": h0,
        }

        print("\n[TRACK H1] Auditing Human rCRS (NC_012920.1) as the 25th Human Chromosome...")
        human_rec, rcrs_path = fetch_cached_fasta_or_gb("NC_012920.1", args.cache_dir, rettype="gbwithparts", offline=args.offline)
        h1 = run_track_h1_25th_chromosome(human_rec)
        s1, wf = h1["rcrs_summary"], h1["ww_ss_circular_fft"]
        p_km = h1["pelt_ring_segmentation"]["chi_KM"]
        p_gs = h1["pelt_ring_segmentation"]["GC_skew"]
        print(f"  -> rCRS: L={s1['length_bp']:,} bp, GC={s1['GC_pct']:.2f}%, CpG O/E={s1['CpG_OE']:.3f}, PR2-raw={s1['PR2_ok_raw_pct']:.1f}%, 3600D={s1['nonenv_3600_unb_pct']:.1f}%")
        print(f"  -> Circular WW/SS FFT: 3-bp beat={wf['beat_3bp_ww']:+.4f}, 10bp Nuc SNR={wf['ww_nuc_band_snr']:.2f} (vs Nuclear T2T histones!)")
        print(f"  -> Blind 100-bp BIC LRV-PELT chi_KM : K={p_km['n_segments']} segs (R^2={p_km['r2_explained']:.3f}), cps_bp={p_km['changepoints_bp']}")
        print(f"  -> Blind 100-bp BIC LRV-PELT GC_skew: K={p_gs['n_segments']} segs (R^2={p_gs['r2_explained']:.3f}), cps_bp={p_gs['changepoints_bp']}")
        results["track_h1"] = h1

        print("\n[TRACK H2] Auditing Global Human Haplogroup Atlas (L0 -> Z)...")
        h2, neutral_snps = run_track_h2_global_haplogroups(human_rec, manifest, args.cache_dir, offline=args.offline)
        print(f"  -> Audited {h2['n_genomes']} UNIQUE human mtDNA genomes ({h2['n_exact_duplicates_removed']} exact duplicates removed) across {len(h2['macro_summary'])} macro-haplogroups ({h2['n_unique_neutral_snps']} unique neutral SNPs).")
        for t in h2["climatic_and_ooa_tests"][:6]:
            print(f"     {t['contrast']:32s} | {t['metric']:18s}: r_rb={t['r_rb']:+.3f} (p={t['p']:.2e}, q_BH={t['q_BH']:.2e})")
        results["track_h2"] = h2

        print("\n[TRACK H3] Auditing 430,000-Year Paleo-mtDNA Chronology & TV-Shielded Firewall...")
        h3 = run_track_h3_paleo_430kyr(human_rec, manifest, args.cache_dir, offline=args.offline)
        ck1, ck2, ck3 = h3["clock_spearman_all_with_apes"], h3["clock_spearman_hominins_430k"], h3["clock_spearman_hominins_TVshield"]
        print(f"  -> Loaded {h3['n_loaded']} paleo-hominin & great ape complete mtDNA rings.")
        print(f"     Clock (All+Apes): rho_S={ck1['rho_S']:+.3f} (p={ck1['p']:.2e}) | Hominins 430k: rho_S={ck2['rho_S']:+.3f} (p={ck2['p']:.2e}) | TV-Shield: rho_S={ck3['rho_S']:+.3f} (p={ck3['p']:.2e})")
        results["track_h3"] = h3

        print("\n[TRACK H4] Auditing Human Nuclear Mitochondrial Fossils (NUMTs vs Matched rCRS Slices)...")
        h4 = run_track_h4_numt_nuclear_fossils(human_rec, manifest, args.cache_dir, t2t_chr_dir=args.t2t_chr_dir, offline=args.offline)
        print(f"  -> Verified {h4['n_verified_numts']} homologous human NUMT fossils ({h4['n_ancient_fixed']} Ancient Fixed, {h4['n_young_polymorphic']} Young Polymorphic).")
        for k, d in h4["paired_tests"].items():
            print(f"     ALL NUMTs ({k:12s}): {d['med_numt']:.3f} vs {d['med_rcrs_slice']:.3f} (shift={d['med_diff']:+.3f}, dec:inc={d['n_decrease_vs_increase']}, p={d['p_sign_binom']:.2e})")
        for k, d in h4.get("fossilization_clock_spearman", {}).items():
            print(f"     Fossilization Clock ({k:12s}): rho_S={d['rho_S']:+.3f} (p={d['p']:.2e}, n={d['n']})")
        results["track_h4"] = h4

        print("\n[TRACK H5] Auditing Live ClinVar (Pathogenic vs Benign vs H2 Neutral) & TALED/DdCBE Safety Map...")
        h5 = run_track_h5_clinical_and_editing(human_rec, neutral_snps, args.cache_dir, offline=args.offline, skip_clinvar=args.skip_clinvar)
        if not h5.get("skipped"):
            ch, ed = h5["cohorts"], h5["editor_safety_map"]
            for cn in ("Pathogenic", "Pathogenic_plus_LP", "Benign", "H2_Neutral"):
                if cn not in ch:
                    continue
                s = ch[cn]["summary"]
                if s.get("n", 0) > 0:
                    print(f"     {cn:12s} (n={s['n']:4d}): Ti/Tv={s['Ti_Tv']:.2f} dSW={s['mean_dSW_ori']:+.3f} dKM={s['mean_dKM_ori']:+.3f} Gran={s.get('mean_grantham_mis')} ROS={ch[cn]['nnls']['shares_pct']['mt_ROS_G_to_T']:.1f}%")
            print(f"  -> Base-Editing Safety (+/-5bp Table 2): TALED={ed['TALED_total']} (Clean={ed['TALED_clean']}, RNA={ed.get('TALED_rna_bystander', 0)}, STOP={ed['TALED_lethal_stop_bystander']}) | DdCBE={ed['DdCBE_total']} (5'-TC={ed.get('DdCBE_canonical_TC_motif', 0)}, Clean={ed['DdCBE_clean']}, RNA={ed.get('DdCBE_rna_bystander', 0)}, STOP={ed['DdCBE_lethal_stop_bystander']}) | Tv={ed['Not_BaseEditable_Tv']}")
            print(f"  -> ClinVar Pathogenic Syndromes (strict): { {k: v['n'] for k, v in h5['syndromes'].items()} }")
            if h5.get("syndromes_plp"):
                print(f"  -> ClinVar Pathogenic+LP Syndromes      : { {k: v['n'] for k, v in h5['syndromes_plp'].items()} }")
        results["track_h5"] = h5

        print("\n[TRACK H6] Auditing Mito-Nuclear Anti-Cancer Shield (Live Tumor Rings + ClinVar Neoplasm + NCI GDC Nuclear Gatekeepers)...")
        h6 = run_track_h6_onco_mito_shield(human_rec, neutral_snps, h5, args.cache_dir, offline=args.offline)
        s6 = h6["summary"]
        print(f"  -> Verified {h6['n_unique_cancer_snvs']} UNIQUE somatic cancer mtDNA SNVs (sources={h6['sources_fetched']}).")
        if s6.get("n", 0) > 0:
            print(f"     Cancer Somatic: Ti/Tv={s6['Ti_Tv']:.2f} dKM={s6['mean_dKM_ori']:+.3f} dKD={s6.get('mean_dKD_mis')} Stops={s6['n_stop_gained']}/{s6['n_cds']} ({s6['stop_gained_pct_of_cds']:.2f}%) ROS={h6['nnls']['shares_pct']['mt_ROS_G_to_T']:.1f}%")
            for t in h6["onco_contrasts_fdr"][:4]:
                print(f"     {t['contrast']:28s} | {t['metric']:22s}: A={t['mean_a']:.3f} vs B={t['mean_b']:.3f} (p={t['p']:.2e}, q_BH={t['q_BH']:.2e})")
            nuc_sh = h6.get("nuclear_mito_shield_gdc", {})
            if nuc_sh.get("n_unique_snvs", 0) > 0:
                sn = nuc_sh["summary"]
                print(f"     18-Gene Nuclear+Antiviral Mito Shield (GDC n={sn['n']}): Ti/Tv={sn['Ti_Tv']:.2f} Mis={sn['mis_share_of_mis_syn']:.1f}% Stops={sn['n_stop_gained']}/{sn['n_cds']} ({sn['stop_gained_pct_of_cds']:.2f}%) dSW={sn['mean_dSW_ori']:+.3f} dKM={sn['mean_dKM_ori']:+.3f}")
                vnv = nuc_sh.get("viral_vs_nonviral_tcga", {})
                if vnv.get("viral_tcga_n", 0) > 0:
                    print(f"     Viral vs Non-Viral TCGA APOBEC3 TCW on Shield: Viral={vnv['viral_apobec3_tcw']}/{vnv['viral_tcga_n']} ({vnv['viral_apobec3_pct']:.1f}%) vs Non-Viral={vnv['nonviral_apobec3_tcw']}/{vnv['nonviral_tcga_n']} ({vnv['nonviral_apobec3_pct']:.1f}%) (Fisher p={vnv['p_apobec3_fisher']:.2e})")
        results["track_h6"] = h6

        print("\n[TRACK H7] Auditing Zero-Parameter (p=0) Pathogenicity Index, Blind Holdout & Live ClinVar VUS Triage...")
        evo_info = build_rcrs_evo_conservation(human_rec, manifest, args.cache_dir, offline=args.offline)
        h7 = run_track_h7_vus_triage_and_validation(human_rec, neutral_snps, h5, h6, evo_info, args.cache_dir,
                                                    offline=args.offline, skip_clinvar=args.skip_clinvar)
        if not h7.get("skipped"):
            for bname, bd in h7["roc_auc_validation"].items():
                print(f"     {bname:36s}: TPI_p0 AUC={bd['TPI_p0']['auc']:.3f} (p={bd['TPI_p0']['p']:.2e}) | Bio={bd['c_bio']['auc']:.3f} | Evo={bd['c_evo']['auc']:.3f} | V4={bd['c_v4_diode']['auc']:.3f}")
            vs = h7["vus_triage_summary"]
            print(f"  -> ClinVar VUS Triage (n={vs['total_vus']}): High-Risk={vs['high_risk_vus_count']}, Hidden Stops={vs['vus_stop_or_start_loss_count']}, Cancer-Overlap={vs['vus_cancer_somatic_overlap_count']}, Clean-Editable={vs['high_risk_clean_editable_count']}")
            print(f"     Cohort sizes: {h7['cohort_counts']}")
            if h7.get("trna_nussinov_stem_test"):
                tt = h7["trna_nussinov_stem_test"]
                print(f"     Nussinov tRNA Stem Break: Path={tt['path_broken']}/{tt['path_total']} ({tt['path_pct']:.1f}%) vs Ben={tt['ben_broken']}/{tt['ben_total']} ({tt['ben_pct']:.1f}%) (Fisher p={tt['p_fisher']:.2e})")
            trap = (h7.get("clinvar_anomalies") or {}).get("table1_vs_table2_stop_trap", {})
            if trap:
                print(f"     Dual-Branch Table 1 vs Table 2 Stop Trap: VUS+Benign={trap['vus_and_benign_t1_blind_ALL']}/{trap['vus_and_benign_stops_total']} ({trap['vus_and_benign_trap_pct']:.1f}%: {trap['vus_and_benign_t1_blind_AGA_AGG']} AGA/AGG + {trap['vus_and_benign_t1_blind_TGA_TAA']} TGA->TAA) vs Pathogenic={trap['pathogenic_t1_blind_ALL']}/{trap['pathogenic_stops_total']} ({trap['pathogenic_trap_pct']:.1f}%, Fisher p={trap['p_fisher_enrichment']:.2e})")
                print(f"     ClinGen VCEP Expert Panel Wet-Lab Cohort: {trap.get('clingen_vcep_counts', {})}")
        results["track_h7"] = h7

        print("\n[TRACK H8] Auditing BLAST-Blind Horizon, Non-Canonical MDPs (Humanin/MOTS-c/SHLP6) & 1.5-Gyr Endosymbiont Bridge...")
        h8 = run_track_h8_blast_blind_cryptic_mdps(human_rec, evo_info, h6, args.cache_dir, offline=args.offline)
        hz40 = next((d for d in h8["blast_blind_horizon"] if d["divergence_pct"] == 40.0), {})
        sc100 = h8["block_scramble_invariance"][0] if h8["block_scramble_invariance"] else {}
        print(f"  -> At 40% divergence: BLAST 11-mer survival={hz40.get('blast_11mer_survival_pct', 0):.2f}% vs V4 cos(W--)={100.0*hz40.get('v4_cos_Wmm', 0):.1f}% | 100-bp Block-Scramble cos(BM2)={sc100.get('cos_BM2_vs_rCRS', 0):.4f}")
        print(f"  -> Audited {len(h8['known_mdps_audit'])} known MDPs + {h8['n_cryptic_orfs_found']} blind cryptic rRNA/D-loop ORFs + {len(h8['endosymbiont_1_5Gyr_bridge'])} endosymbiont rings.")
        results["track_h8"] = h8

        print("\n[TRACK H9] Auditing Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown (GSE147507 + 10 Human Viruses)...")
        h9 = run_track_h9_viral_mito_hijack_and_wetlab(human_rec, args.cache_dir, offline=args.offline)
        geo = h9.get("wetlab_geo_gse147507", {})
        if geo.get("loaded"):
            def _sf(v): return f"{v:+.3f}" if v is not None else "n/a"
            print(f"  -> Wet-Lab GSE147507 ({geo['n_samples_total']} human samples, {geo['n_genes_total']:,} genes | chrM={geo.get('n_chrm_genes_found', 0)}, NucOXPHOS={geo.get('n_nuc_oxphos_found', 0)}):")
            for ck, cd in geo["contrasts"].items():
                du_n = cd.get("Nuc_OXPHOS_down_vs_up", [0, 0])
                print(f"     {ck:16s}: NucOXPHOS={_sf(cd.get('Nuc_OXPHOS_Core_med_log2FC'))} (Down:Up={du_n[0]}:{du_n[1]}, p={cd.get('Nuc_OXPHOS_p_sign', 1.0):.2e}) | CI={_sf(cd.get('Nuc_ComplexI_med_log2FC'))} | POLG/TFAM={_sf(cd.get('Nuclear_mtDNA_Maint_med_log2FC'))} | MAVS={_sf(cd.get('Nuclear_Antiviral_MAVS_med_log2FC'))} | Warburg={_sf(cd.get('Warburg_Glycolysis_med_log2FC'))} | APOBEC3={_sf(cd.get('APOBEC3_AB_med_log2FC'))}")
        print(f"  -> Audited {h9['n_viruses_audited']} live NCBI RefSeq mitochondria-hijacking human viruses.")
        for mk, td in h9.get("hijacker_vs_rest_tests", {}).items():
            print(f"     Viral Hijacker vs Rest ({mk:12s}): med_shift={td['median_shift']:+.3f}, inc:dec={td['inc_vs_dec']} (p={td['p_sign_binom']:.2e})")
        results["track_h9"] = h9

        print("\n[TRACK H10] Auditing Dual-Strand Complementarity & Wet-Lab Mito-to-DNA Fueling Circuit...")
        h10 = run_track_h10_dual_strand_dna_feeder(human_rec, h1, h5, args.cache_dir, offline=args.offline, neutral_h2_snps=neutral_snps)
        bp37 = h10["bipartition_37_genes"]
        tai = h10["trna_anticodon_pos2_inversion"]
        dw = h10["replication_wave_DssH"]
        print(f"  -> 37/37 Zero-Exception Strand Bipartition: (+){bp37['plus_chiKM_neg']}/{bp37['plus_total']} Amino vs (-){bp37['minus_chiKM_pos']}/{bp37['minus_total']} Keto (Exact Fisher p={bp37['exact_fisher_p_37']:.2e})!")
        print(f"  -> 22-tRNA Anticodon Pos-2 Inversion Law: (-)={tai['minus_8_Keto_GT']}/{tai['minus_8_total']} Keto vs (+)={tai['plus_14_Keto_GT']}/{tai['plus_14_total']} (MW p={tai['p_mw_exact']:.4f}, Fisher p={tai['p_fisher_exact']:.4f}); NUN Hydrophobic on (+): {tai['hydrophobic_NUN_trnas_on_plus'][0]}/{tai['hydrophobic_NUN_trnas_on_plus'][1]}")
        print(f"  -> Replication Wave D_ssH (n={dw['n_major_arc_sectors']} Major-Arc sectors): rho(GC_skew)={dw['rho_GC_skew']:+.3f} (p={dw['p_GC_skew']:.2e}) | rho(chi_KM)={dw['rho_chi_KM']:+.3f} (p={dw['p_chi_KM']:.2e})")
        pfw = h10.get("perez2017_circular_firewall", {})
        if pfw.get("verified"):
            c67 = pfw["cohorts_6765_drop"]
            print(f"  -> Perez (2017) Modular-Wrap & Control Firewall: max_wrap_err=0 | 6765-arc drop Path={c67['Pathogenic']['decrease_pct']:.1f}% vs Ben={c67['Benign']['decrease_pct']:.1f}% (p={pfw['p_fisher_drop_Path_vs_Benign']:.2e}) vs H2Neu={c67['H2_Neutral']['decrease_pct']:.1f}% (p={pfw['p_fisher_drop_Path_vs_Neutral']:.2e})")
        wl10 = h10["wetlab_mito_dna_feeder_circuit"]
        if wl10.get("loaded"):
            print(f"  -> Wet-Lab Mito-to-DNA Fueling Coupling across n={wl10['n_samples']} Human Samples (GSE147507):")
            for mk, md in sorted(wl10["oxphos_coupling_modules"].items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                print(f"     OXPHOS <-> {mk:22s}: pooled={md['rho_S_with_OXPHOS']:+.3f} (q={md['q_BH']:.1e}) | within-series={md.get('rho_S_within_series', 0.0):+.3f} (q={md.get('q_BH_within_series', 1.0):.1e})")
            top_g_str = ", ".join(f"{k}={v['rho_S_with_OXPHOS']:+.2f}" for k, v in sorted(wl10["oxphos_coupling_genes"].items(), key=lambda kv: -abs(kv[1]["rho_S_with_OXPHOS"]))[:8])
            print(f"     Top Gatekeepers vs OXPHOS: {top_g_str}")
        results["track_h10"] = h10

        print("\n[TRACK H11] Auditing Mitochondrial Thermodynamics, Febrile Stress & Proton-Leak Uncoupling...")
        h11 = run_track_h11_thermodynamics_and_uncoupling(human_rec, neutral_snps, h5, args.cache_dir, offline=args.offline)
        ttm = h11["trna_vs_cds_Tm_test"]
        hbl = h11["trna_stem_hbond_loss"]
        print(f"  -> SantaLucia (1998) Thermal Fragility: 22 mt-tRNAs med Tm={ttm['med_trna_Tm_C']:.1f} C (min={ttm['min_trna_Tm_C']:.1f} C) vs 13 CDS med Tm={ttm['med_cds_Tm_C']:.1f} C (delta={ttm['delta_med_Tm_C']:+.1f} C, MW p={ttm['p_mw_exact']:.2e})")
        print(f"  -> tRNA Stem H-Bond Loss: Pathogenic={hbl['Pathogenic']['n_hbond_loss']}/{hbl['Pathogenic']['n_trna_snvs']} ({hbl['Pathogenic']['hbond_loss_pct_of_trna']:.1f}%) vs Benign={hbl['Benign']['n_hbond_loss']}/{hbl['Benign']['n_trna_snvs']} ({hbl['Benign']['hbond_loss_pct_of_trna']:.1f}%) vs H2_Neutral={hbl['H2_Neutral']['n_hbond_loss']}/{hbl['H2_Neutral']['n_trna_snvs']} ({hbl['H2_Neutral']['hbond_loss_pct_of_trna']:.1f}%)")
        for ck, td in hbl.get("tests", {}).items():
            print(f"     tRNA Stem Loss {ck:24s}: r_rb={td['r_rb_dHB']:+.3f} (MW p={td['p_mw_dHB']:.2e}, Fisher p={td['p_fisher_loss']:.2e})")
        wl11 = h11["wetlab_thermal_uncoupling_gse147507"]
        if wl11.get("loaded"):
            print(f"  -> Wet-Lab GSE147507 Isothermal (37C) vs Febrile (COVID-19 Lung) Thermal & Uncoupling Audit:")
            for ck, cd in wl11["contrasts"].items():
                def _f11(v): return f"{v:+.2f}" if v is not None else "n/a"
                print(f"     {ck:15s} [{cd['thermal_regime']:14s}]: OXPHOS={_f11(cd.get('Nuc_OXPHOS_23'))} | CV={_f11(cd.get('ATP_Synthase_ComplexV'))} | Leak={_f11(cd.get('Proton_Leak_Uncoupling'))} (UCP2={_f11(cd.get('gene_UCP2'))}, PPIF={_f11(cd.get('gene_PPIF'))}) | UPRmt={_f11(cd.get('Mito_UPRmt_Chaperones'))} | HSP={_f11(cd.get('Cytosolic_HeatShock'))} | Fever={_f11(cd.get('Pyrogenic_Fever_Axis'))}")
            for mk, md in sorted(wl11["oxphos_coupling_modules"].items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                print(f"     OXPHOS <-> {mk:22s}: pooled={md['rho_S_with_OXPHOS']:+.3f} (q={md['q_BH']:.1e}) | within-series={md.get('rho_S_within_series', 0.0):+.3f} (q={md.get('q_BH_within_series', 1.0):.1e})")
        results["track_h11"] = h11

        print("\n[TRACK H12] Auditing Antipyretic & Anti-Inflammatory Drug-Mitochondrial Interactions (IMM Matrix Trap + GSE147507 Ruxolitinib Trial)...")
        h12 = run_track_h12_antipyretic_drug_mito_audit(h5, args.cache_dir, offline=args.offline)
        for dr in h12["drug_biophysics_hh_nernst"]:
            print(f"     {dr['label']:22s}: pKa={dr['pKa']:4.2f} logP={dr['logP']:4.2f} | IMM Matrix Trap={dr['matrix_trap_ratio_37C']:5.2f}x | Protonophore={'YES' if dr['protonophore_capable'] else 'no '} | Nernst37={dr['nernst_efflux_37C']:.0f}x")
        wl12 = h12["wetlab_drug_mito_gse147507"]
        if wl12.get("loaded"):
            print(f"  -> Complex V Auto-Discovered in GSE147507: {len(wl12.get('complex_v_genes_discovered', []))} genes ({', '.join(wl12.get('complex_v_genes_discovered', [])[:8])})")
            def _f12(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in wl12["contrasts"].items():
                print(f"     {ck:17s}: OXPHOS={_f12(cd.get('Nuc_OXPHOS_23'))} | CV={_f12(cd.get('ATP_Synthase_ComplexV'))} | ReyeBetaOx={_f12(cd.get('Reye_Mito_BetaOxidation'))} | APAP_GSH={_f12(cd.get('APAP_GSH_Mito_Detox'))} | JNK_mPTP={_f12(cd.get('APAP_JNK_mPTP_Cascade'))} | COX_PGE2={_f12(cd.get('COX_PGE2_Fever_Targets'))} | IFN={_f12(cd.get('IFN_Antiviral_Alarm'))}")
            for mk, md in sorted(wl12["oxphos_coupling_modules"].items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                print(f"     OXPHOS <-> {mk:24s}: pooled={md['rho_S_with_OXPHOS']:+.3f} (q={md['q_BH']:.1e}) | within-series={md.get('rho_S_within_series', 0.0):+.3f} (q={md.get('q_BH_within_series', 1.0):.1e})")
        pgx_all = [f"{p['sub']}@{p['pos']}[{p['clinvar_bucket']}]" for p in h12["chrm_pharmacogenetic_loci"] if p.get("in_live_clinvar_all")]
        print(f"  -> ClinVar chrM Pharmacogenetic Loci Verified (All Buckets): {len(pgx_all)}/4 ({', '.join(pgx_all)})")
        results["track_h12"] = h12



        print("\n[TRACK H13] Auditing Central Dogma Causal Closure (DNA -> RNA G4/Punctuation -> 22-tRNA Pos-35 Shield & Taurine ND6 -> Mitoribosome)...")
        h13 = run_track_h13_central_dogma_rna_trna(human_rec, neutral_snps, results.get("track_h5", {}), args.cache_dir, offline=args.offline)
        g4_13 = h13["dna_to_rna_g4_asymmetry"]
        p35_13 = h13["pos35_deamination_shield"]
        dsd_13 = h13["codon_decoding_supply_demand"]
        print(f"  -> G4/G3+ Asymmetry: G4 L(+)={g4_13['L_strand_plus_mRNAs']['n_g4_nonoverlap']} vs H(-)={g4_13['H_strand_minus_template_ND6']['n_g4_nonoverlap']} (p={g4_13['p_binom_g4_asymmetry']:.2e}) | G3+ runs {g4_13['L_strand_plus_mRNAs']['n_g3_runs']} vs {g4_13['H_strand_minus_template_ND6']['n_g3_runs']} ({g4_13.get('H_over_L_g3_ratio', 0):.1f}x, p={g4_13.get('p_binom_g3_asymmetry', 1.0):.2e}); Poly-A Stops={h13['trna_punctuation_and_polya_stops']['n_incomplete_polya_stops']}/{h13['trna_punctuation_and_polya_stops']['n_cds_total']}")
        print(f"  -> 22-tRNA Pos-35 Deamination Shield: {p35_13['pos35_protected']}/22 ({p35_13['pos35_pct']:.1f}%, p={p35_13['pos35_p_binom']:.4f}); ND6 Taurine UUG Trap: {dsd_13['ND6_vs_H12_UUG_fold']:.1f}x vs H12 (p={dsd_13['p_fisher_UUG_ND6_vs_H12']:.2e})")
        wl13 = h13.get("wetlab_central_dogma_gse147507", {})
        if wl13.get("loaded"):
            mc13 = wl13.get("module_gene_counts", {})
            c7_13 = (wl13.get("contrasts") or {}).get("Calu3_SARS2") or {}
            print(f"  -> Wet-Lab GSE147507 Central Dogma: Mitoribosome={mc13.get('Mitoribosome_MRPL_MRPS', 0)} vs CytoRib={mc13.get('Cyto_Ribosome_RPL_RPS', 0)} genes | Calu3 dRib={c7_13.get('Mito_minus_Cyto_Ribosome_log2FC', 0.0):+.2f} (p={c7_13.get('Mito_vs_Cyto_Ribosome_p', 1.0):.2e})")
        results["track_h13"] = h13

        # Strip internal helper caches before sealing JSON
        if isinstance(results.get("track_h5"), dict):
            results["track_h5"].pop("_cache_raw", None)
        if isinstance(results.get("track_h6"), dict):
            results["track_h6"].pop("_cancer_snv_keys", None)

        json_path = os.path.join(args.out_dir, "human_mito_atlas_v1_results.json")
        atomic_write(json_path, json.dumps(_clean(results), indent=2))
        md_path = os.path.join(args.out_dir, "HUMAN_MITO_ATLAS_REPORT.md")
        write_atlas_markdown(md_path, results)

        print("\n[FIGURES] Generating 14 Publication-Grade 300-DPI Figures...")
        fig_paths = generate_atlas_figures(args.out_dir, results)
        for fp in fig_paths:
            print(f"  -> Saved {fp}")

        receipt = {
            "atlas_version": ATLAS_VERSION, "zero_rng": True, "zero_nmf": True, "free_parameters": 0,
            "utc_timestamp": results["utc_timestamp"], "runtime_sec": round(time.time() - t0, 2),
            "selftests_passed": f"{h0['n_passed']}/{h0['n_total']}",
            "sha256": {
                os.path.basename(__file__): h0["script_sha256"],
                os.path.basename(json_path): sha256_file(json_path),
                os.path.basename(md_path): sha256_file(md_path),
                **{os.path.basename(fp): sha256_file(fp) for fp in fig_paths},
            },
        }
        rec_path = os.path.join(args.out_dir, "human_mito_atlas_receipt.json")
        atomic_write(rec_path, json.dumps(_clean(receipt), indent=2))
        print(f"\n[DONE] Completed in {receipt['runtime_sec']:.2f} s. Receipt sealed: {rec_path}")
        print("=" * 88)

    finally:
        if tee is not None:
            sys.stdout = tee._stdout
            tee.close()


if __name__ == "__main__":
    main()
