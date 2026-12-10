# The Human Mitochondrial Torus Atlas (`v1.7.2`)

### Zero-Parameter Algebraic, Evolutionary, Clinical, Onco-Viral, Pharmacological, and Central Dogma Audit of the 25th Human Chromosome (`chrM`)

[![Version](https://img.shields.io/badge/Release-v1.7.2-18447a.svg)](https://github.com/Dr-Logvinovich/mito-torus-atlas)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-AST%20Verified-157347.svg)](#mathematical--engineering-invariants)
[![Zero-NMF](https://img.shields.io/badge/Zero--NMF-Global%20NNLS-157347.svg)](#mathematical--engineering-invariants)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-p%20%3D%200-6a3d9a.svg)](#mathematical--engineering-invariants)
[![Self-Tests](https://img.shields.io/badge/Startup%20Self--Tests-142%2F142%20PASSED-157347.svg)](#track-h0-mandatory-142142-algebraic-gate)
[![Runtime](https://img.shields.io/badge/End--to--End%20Runtime-69.82%20s-475569.svg)](#quickstart--cli-reference)
[![Figures](https://img.shields.io/badge/Publication%20Figures-14%20%C3%97%20300%20DPI-0e7490.svg)](#track-by-track-empirical-atlas-h0h13)

**Authors:**
* **Victor Logvinovich** — Master of Physical and Mathematical Sciences, Researcher in Pedagogical Sciences (Mathematics), Kobrin, Belarus. `lomakez@icloud.com` · [ORCID: 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)
* **Jean-Claude Perez** — PhD in Mathematics and Computer Science, Retired IBM AI European Research Centre, Montpellier; Luc Montagnier Foundation. `jeanclaudeperez2@gmail.com` · [ORCID: 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042)

**Quick Links:** [Full Automated Audit Report](results_human_mito_atlas/HUMAN_MITO_ATLAS_REPORT.md) · [Machine-Readable Results JSON](results_human_mito_atlas/human_mito_atlas_v1_results.json) · [Sealed SHA-256 Receipt](results_human_mito_atlas/human_mito_atlas_receipt.json) · [Verification Engine (`human_mito_atlas_v172.py`)](human_mito_atlas_v172.py)

> [!IMPORTANT]
> **Four High-Impact Translational & Clinical Findings (All Zero-RNG, $p = 0$):**
> 1. **81.0% Nuclear-Blind ClinVar Stop Trap:** `17/21` ClinVar VUS `stop_gained` variants on `chrM` (`13` `AGA`/`AGG` + `4` `TGA -> TAA`) are invisible to nuclear Translation Table 1 pipelines.
> 2. **Strict Mitochondrial Base-Editing Safety Map:** Across 32 strict ClinVar Pathogenic SNVs (`±5 bp` Table 2 window), only `2/13` TALED and `1/16` DdCBE targets have clean bystander-free windows; `m.13513G>A` (`ND5`) and `m.14487T>C` (`ND6`) trigger lethal Table 2 stop bystanders.
> 3. **Zero-Parameter Clinical Triage (`TPI_p0`):** Achieves strictly non-circular out-of-sample ROC-AUC **0.819** on blind ClinVar LP vs. LB holdout ($p = 1.03\times 10^{-21}$) and **0.821** on FDA-recognized ClinGen VCEP expert-curated variants ($p = 4.10\times 10^{-6}$) with **zero fitted weights**.
> 4. **Viral Shutdown Upstream of IFN & Drug Vulnerability:** In wet-lab human RNA-seq (`GSE147507`, `n = 78`), SARS-CoV-2 collapses `22/23` OXPHOS subunits, nuclear DNA-repair/pyrimidine feeders (`DHODH`, `OGG1`), mitochondrial GSH/Reye detox, and mitoribosomes (`MRPL`/`MRPS`); Ruxolitinib silences IFN (`-4.65 log2FC`) **without** rescuing OXPHOS (`+0.08`), while acidic NSAIDs trap `10.0×` in the alkaline matrix vs. `1.04×` for paracetamol.

---

## Table of Contents

1. [Why the 25th Human Chromosome Breaks Nuclear Genomics](#why-the-25th-human-chromosome-breaks-nuclear-genomics)
2. [System Architecture & 14-Track Causal Map](#system-architecture--14-track-causal-map)
3. [Mathematical & Engineering Invariants](#mathematical--engineering-invariants)
4. [Executive Summary of All 14 Audit Tracks (`H0–H13`)](#executive-summary-of-all-14-audit-tracks-h0h13)
5. [Track-by-Track Empirical Atlas (`H0–H13`)](#track-by-track-empirical-atlas-h0h13)
   * [Part I: Algebraic Gate, 25th Chromosome Topology & Deep Evolution (`H0–H4`)](#part-i-algebraic-gate-25th-chromosome-topology--deep-evolution-h0h4)
   * [Part II: Clinical Genetics, TALED/DdCBE Safety, Onco-Shield & VUS Triage (`H5–H7`)](#part-ii-clinical-genetics-taledddcbe-safety-onco-shield--vus-triage-h5h7)
   * [Part III: BLAST-Blind Horizon, Non-Canonical MDPs & 1.5-Gyr Bridge (`H8`)](#part-iii-blast-blind-horizon-non-canonical-mdps--15-gyr-bridge-h8)
   * [Part IV: Viral Shutdown, Dual-Strand Complementarity, Thermodynamics & Antipyretics (`H9–H12`)](#part-iv-viral-shutdown-dual-strand-complementarity-thermodynamics--antipyretics-h9h12)
   * [Part V: Central Dogma Causal Closure (`H13`)](#part-v-central-dogma-causal-closure-h13)
6. [Master Anti-Overclaim & Zero-Numerology Firewall Ledger](#master-anti-overclaim--zero-numerology-firewall-ledger)
7. [Repository Layout](#repository-layout)
8. [Quickstart, Independent Audit Checklist & CLI Reference](#quickstart-independent-audit-checklist--cli-reference)
9. [Cryptographic Provenance (All 17 SHA-256 Digests)](#cryptographic-provenance-all-17-sha-256-digests)
10. [Related Repositories in the Klein V4 Ecosystem](#related-repositories-in-the-klein-v4-ecosystem)
11. [Data Sources, License & Citation](#data-sources-license--citation)

---

## Why the 25th Human Chromosome Breaks Nuclear Genomics

The human nuclear genome spans $3.12\;\text{Gb}$ across 24 linear chromosomes (T2T-CHM13v2.0), yet cellular bioenergetics, intrinsic apoptosis, innate antiviral sensing, and *de novo* nucleotide biosynthesis depend critically on a **25th chromosome**: the circular mitochondrial genome (**`chrM`**, revised Cambridge Reference Sequence `NC_012920.1`, $L = 16,569\;\text{bp}$).

`chrM` operates in a physical and informational regime diametrically opposed to nuclear euchromatin: it is a closed ring packaged into **histone-free TFAM nucleoids**, lacks nuclear DNMT1 CpG methylation (SBS1), replicates asynchronously via strand displacement (exposing single-stranded heavy-strand DNA for extended intervals), and is decoded by a dedicated 22-tRNA system obeying **Vertebrate Mitochondrial Translation Table 2**. Applying standard nuclear pipelines to `chrM` creates four systematic blind spots:

1. **Translation Table 1 vs. Table 2 Stop-Codon Blindness:** Nuclear annotators miscall mitochondrial `AGA`/`AGG` stop gains as arginine missense and `TGA -> TAA` Trp-to-stop truncations as synonymous stop-retained (`* -> *`), hiding **81.0% (`17/21`)** of ClinVar VUS stop-gained mutations.
2. **Alignment & Seed Collapse:** At 40% neutral sequence divergence, BLAST 11-mer seed survival collapses exponentially to **0.36%**, whereas alignment-free chiral Klein $V_4$ invariants retain **77.4%**.
3. **ClinVar Benign Ascertainment Bias:** Clinical laboratories disproportionately submit benign missense variants while filtering benign synonymous polymorphisms (**85.1%** missense in ClinVar Benign vs. **29.9%** in unbiased global haplogroups), biasing supervised ML classifiers.
4. **Organelle-Wide Viral & Pharmacological Blind Spots:** Bulk nuclear analyses overlook how viral OXPHOS shutdown operates upstream of JAK–STAT IFN signaling and co-collapses nuclear pyrimidine (`DHODH`), DNA repair (`OGG1`/`POLE`), mitochondrial GSH/Reye drug detoxification, and mitoribosomes (`MRPL`/`MRPS`).

**The Human Mitochondrial Torus Atlas (`human_mito_atlas_v172.py`)** replaces black-box machine learning, NMF, and stochastic heuristics with a single, fully deterministic, zero-parameter ($p = 0$) Klein $V_4$ and biophysical engine that audits all 14 tracks end-to-end in **69.82 seconds**—complete with frozen caches for offline bit-for-bit reproduction and automated adversarial firewalls that explicitly report every null, scoped, and falsified hypothesis.

---

## System Architecture & 14-Track Causal Map

```mermaid
flowchart TD
    H0["Track H0: Mandatory Gate<br/>AST Zero-RNG + 142/142 Self-Tests"] --> H1["Track H1: The 25th Chromosome<br/>chrM vs Nuclear T2T-24 · LRV-PELT · TFAM FFT"]
    H1 --> EVO["Part I: Evolutionary Scales<br/>H2: 73 Haplogroups (L0->Z)<br/>H3: 430-kyr Paleo-mtDNA + TV-Shield<br/>H4: 23 Nuclear NUMT Fossils"]
    H1 --> CLIN["Part II: Clinical & Cancer Shield<br/>H5: ClinVar 3-Way + TALED/DdCBE Map<br/>H6: chrM (228) + NCI GDC Shield (1,659)<br/>H7: TPI_p0 (p=0) + 1,234 VUS & 81% Stop Trap"]
    H1 --> DEEP["Part III: Deep Sequence Limits<br/>H8: BLAST-Blind Horizon · MDPs · 1.5-Gyr Bridge"]
    H1 --> WL["Part IV: Wet-Lab GSE147507 (n=78)<br/>H9: Viral OXPHOS Shutdown & 10 Viruses<br/>H10: 37/37 Bipartition · Perez FW · DNA Fueling<br/>H11: SantaLucia Tm · Arrhenius · UCP2<br/>H12: Antipyretic IMM Trap · Ruxolitinib Trial"]
    EVO --> H13
    CLIN --> H13
    DEEP --> H13
    WL --> H13["Part V · Track H13: Central Dogma Closure<br/>G3+ 7.0x -> Poly-A Stops -> Pos-35 Shield -> ND6 UUG 16.6x -> Mitoribosome Selectivity"]
    H13 --> SEAL["Sealed Provenance<br/>14 × 300-DPI PNGs + JSON + MD + 17 SHA-256 Digests"]
```

---

## Mathematical & Engineering Invariants

Every calculation in this repository is governed by four machine-verified constraints:

| Invariant | Enforcement Mechanism |
| :--- | :--- |
| **Zero-RNG AST Firewall** | Static Python AST guard (`verify_zero_rng_ast`) scans the entire script at startup and certifies zero imports or calls to `random`, `secrets`, or `numpy.random`. Every test is exact and deterministic: exact DP Mann–Whitney $U$ (with rank-biserial $r_{\text{rb}}$), exact two-sided Fisher $2\times 2$, exact binomial, exact incomplete-beta Spearman $\rho_S$, and Benjamini–Hochberg FDR ($q_{\text{BH}}$). |
| **Zero-NMF Global NNLS** | Mutational spectra are projected onto 5 fixed first-principles circular degree-6 mutagenesis operators (`C>T`, `G>A`, `A>G`, `T>C`, oxidative ROS `G>T`) via exact exhaustive active-set non-negative least squares—eliminating NMF initialization non-identifiability. |
| **Zero Free Parameters ($p = 0$)** | Clinical pathogenicity (`TPI_p0`), SantaLucia (1998) nearest-neighbor duplex melting ($T_m$), Arrhenius ssDNA deamination kinetics ($E_a = 117\;\text{kJ/mol}$), and Henderson–Hasselbalch / Nernst inner-membrane drug trapping use exact physical constants and unweighted theoretical bounds—zero fitted weights, zero magic thresholds. |
| **142/142 Startup Gate (Track H0)** | Before touching any biological dataset, Track H0 verifies **142 exact algebraic, combinatorial, thermodynamic, and statistical identities** and seals a cryptographic SHA-256 receipt across all 17 outputs. |

### Klein Four-Group ($V_4$) Circular Algebra

Identifying the DNA alphabet $\mathcal{B} = \{\mathrm{A},\mathrm{C},\mathrm{G},\mathrm{T}\}$ with $V_4 \cong \mathbb{Z}_2 \times \mathbb{Z}_2$ decomposes every nucleotide orthogonally into hydrogen-bond strength ($\mathrm{SW}$), purine–pyrimidine steric class ($\mathrm{RY}$), and keto–amino proton-donor polarity ($\mathrm{KM}$):

$$\chi_{\mathrm{SW}}(b) = \begin{cases}+1 & b\in\{\mathrm{G},\mathrm{C}\}\\-1 & b\in\{\mathrm{A},\mathrm{T}\}\end{cases}, \qquad \chi_{\mathrm{RY}}(b) = \begin{cases}+1 & b\in\{\mathrm{A},\mathrm{G}\}\\-1 & b\in\{\mathrm{C},\mathrm{T}\}\end{cases}, \qquad \chi_{\mathrm{KM}}(b) = \chi_{\mathrm{SW}}(b)\chi_{\mathrm{RY}}(b) = \begin{cases}+1 & b\in\{\mathrm{G},\mathrm{T}\}\\-1 & b\in\{\mathrm{A},\mathrm{C}\}\end{cases}.$$

For any circular sequence $S \in \mathcal{B}^{\mathbb{Z}/L\mathbb{Z}}$, tabulating adjacent triplet pairs at circular lag $d$ yields the $64 \times 64$ empirical matrix $M = B/N$. The commuting involutions $T$ (reversal), $S$ (complement), and $R = TS$ (reverse complement) orthogonally decompose $\mathbb{R}^{64 \times 64}$ into four $V_4$ eigenspaces:

$$M = W_{++} \oplus W_{+-} \oplus W_{-+} \oplus W_{--}, \qquad W_{-\pm} = \frac{1}{4}\bigl(M - T(M) \pm R(M) \mp S(M)\bigr),$$

where $W_{-+}$ ($\dim = 1,024$) captures directional, Chargaff PR2-compliant syntax, $W_{--}$ captures PR2-violating chiral asymmetry, and the boundary-envelope projector $\Pi_{\mathrm{env}}$ ($\dim = 496 + 3,600 = 4,096$) isolates the beyond-Markov-2 residual tensor $W_{\perp M2} = W_{-+} - W_{M2,-+}$.

---

## Executive Summary of All 14 Audit Tracks (`H0–H13`)

| Track | Domain & Live Datasets Audited | Headline Quantitative Discovery & Firewall Outcome |
| :---: | :--- | :--- |
| **H0** | Algebraic & Algorithmic Gate | **142/142** startup self-tests passed; Table 2 even-fiber parity (`{2:12, 4:7, 6:2}`, $S_2 = 181/24$, $F_{\text{duplex}} = 60$); LRV-PELT $L^2$ = exact DP (`err = 0.00`). |
| **H1** | Human `chrM` (`NC_012920.1`) vs. Nuclear T2T-24 | **$2.67\times$** higher CpG O/E (`0.641` vs. `0.240`); shattered PR2 (`53.8%` raw / `76.7%` unb vs. `99.95%`); histone-free TFAM nucleoids (WW 10-bp SNR `1.48`, 3-bp beat `+0.0103`); blind BIC LRV-PELT `GC-skew` $K=2$ at `3,315 bp`. |
| **H2** | Global Human Haplogroups (`n = 73`, `L0 -> Z`) | Alignment-free Out-of-Africa gradient $r_{\text{rb}} = +0.768$ ($q_{\text{BH}} = 1.45\times 10^{-4}$, `547` neutral SNPs). **Firewall:** Arctic CpG drop is M-vs-N branch ancestry ($r_{\text{rb}} = -0.981$, $p = 2.02\times 10^{-12}$), not climate. |
| **H3** | 430-kyr Paleo-mtDNA & Apes (`n = 17` rings) | Toric clock across `5.3k BP -> 14 Myr`: $\rho_S = +0.822$ ($p = 9.42\times 10^{-5}$); symmetric TV-Shield sharpens 430-kyr hominin clock from $+0.578$ to **$+0.670$** ($p = 0.0171$). |
| **H4** | Human NUMT Nuclear Fossils (`n = 23` paired) | `|GC-skew|` relaxes in **23/23** fossils ($p = 2.38\times 10^{-7}$); ancient fixed NUMTs lose `-0.299` CpG O/E ($p = 4.18\times 10^{-3}$); nuclear fossilization clock $\rho_S = -0.954$ ($p = 2.05\times 10^{-12}$). |
| **H5** | ClinVar 3-Way Control & TALED/DdCBE Safety | Antipodal H12 (`-0.813`) vs. `ND6` (`+1.000`) $\Delta\chi_{\text{KM}}$ flip; **0.0%** ROS `G>T`; unmasks **85.1% vs. 29.9%** Benign missense ascertainment bias; maps `±5 bp` Table 2 TALED/DdCBE stop-bystander traps. |
| **H6** | Dual-Layer Mito-Nuclear Cancer Shield | `228` cancer mtDNA SNVs (`0.0%` ROS `G>T`, `1.82%` stops) + `1,659` NCI GDC paired SNVs across 18 nuclear gatekeepers (`4.64%` stops; MOMP `7.22%`, `CGAS` `8.60%`). **Firewall:** Viral vs. non-viral TCGA APOBEC3 is **null** ($p = 0.244$). |
| **H7** | Zero-Param `TPI_p0`, VCEP & `1,234` VUS Triage | Strictly non-circular ROC-AUC **0.819** (Blind Holdout LP vs. LB, $p = 1.03\times 10^{-21}$) and **0.821** (FDA-recognized ClinGen VCEP, $p = 4.10\times 10^{-6}$); uncovers **81.0% (`17/21`)** Table 1 vs. Table 2 hidden VUS stop-codon trap. |
| **H8** | BLAST-Blind Horizon, MDPs & 1.5-Gyr Bridge | At 40% divergence: BLAST 11-mer **0.36%** vs. Klein $V_4$ $\cos(W_{--})$ **77.4%**; 100-bp scramble $\cos_{\text{BM2}} = 0.9591$; internal Table 2 MDP stops prove cytosolic translation; **rRNA background firewall (`97.4%`)**. |
| **H9** | Viral Shutdown (`GSE147507`) & 10 Viruses | Wet-lab human RNA-seq (`n = 78`, `21,797` genes): SARS-CoV-2 collapses **22/23** OXPHOS subunits ($p = 5.72\times 10^{-6}$; COVID-19 lung `-1.73 log2FC`). **Firewall:** 10-virus hijacker CDS shift is **null** ($p \ge 0.18$). |
| **H10** | Dual-Strand Complementarity & DNA Fueling | **37/37** zero-exception strand bipartition ($p = 8.04\times 10^{-9}$); 22-tRNA Pos-2 inversion ($p = 0.0094$); Perez (2017) 6765-bp specificity **falsified** ($p = 0.704$); `DHODH` `+0.676`, `OGG1` `+0.627`, `TET2` `-0.827`. |
| **H11** | Thermodynamics & Febrile Uncoupling | SantaLucia tRNAs $\Delta T_m = -2.2^\circ\text{C}$ ($p = 0.0315$); Arrhenius **10.6×** deamination at $54^\circ\text{C}$; in-vivo COVID-19 lung `UCP2` inversion (`-2.15 -> +3.36`, tissue-composition scoped); strict tRNA stem loss **null** ($p = 0.729$). |
| **H12** | Antipyretic IMM Trap & Ruxolitinib Trial | Acidic NSAIDs **10.0×** vs. paracetamol **1.04×** matrix trap (Nernst `398×`); viral Phase-II/Reye/GSH detox collapse ($\rho_S^{\text{ws}} = +0.60$ to $+0.80$); Ruxolitinib silences IFN (`-4.65`) without rescuing OXPHOS (`+0.08`). |
| **H13** | Central Dogma Causal Closure | $\text{G}_{3+}$ hole-sink **7.0×** ($p = 1.66\times 10^{-64}$); Pos-35 shield **17/22** ($p = 0.0169$); `ND6` taurine `UUG` **16.6×** ($p = 4.98\times 10^{-7}$); selective SARS-CoV-2 mitoribosome collapse ($\rho_S^{\text{ws}} = +0.916$, $q = 6.4\times 10^{-31}$; Calu-3 $\Delta = -0.30$, $p = 3.83\times 10^{-6}$). |

---

## Track-by-Track Empirical Atlas (`H0–H13`)

### Part I: Algebraic Gate, 25th Chromosome Topology & Deep Evolution (`H0–H4`)

#### Track H0: Mandatory 142/142 Algebraic Gate
* **Table 2 Even-Fiber Parity:** Every amino-acid and stop fiber in Vertebrate Mitochondrial Table 2 has even cardinality (`{2: 12, 4: 7, 6: 2}`), yielding 60 sense codons, 60 sense–antisense duplex channels, exact rational commutator invariants $S_2 = 181/24$, $\mathrm{comm}_{F^2} = 323/12$, $\mathrm{HS}^2 = 221,255/288$, and breaking both nuclear Table 1 zero-stop channels (`T>C/A>G` stop-gain and `C>T/G>A` stop-loss).
* **Exact Tensor Identities:** Verified $M_{12}^\top M_{12} = 8I_3$ ($<10^{-14}$), exact circular equivariance $B(R(S)) = R(B(S))$ (`0.0` error), exact $W_{--} = W_{+-} = 0$ annihilation on duplex concatenation $S \Vert R(S)$ ($<10^{-15}$), unbiased $W_{-+}$ self-bias trace split $130 + 894 = 1,024$, and delayed-pruning LRV-PELT $L^2$ matching exact $O(n^2)$ dynamic programming across 15 trials (`max_err = 0.00`).

#### Track H1: Human `chrM` vs. Nuclear T2T-CHM13v2.0
* Without nuclear DNMT1 methylation, `chrM` retains **2.67×** higher CpG O/E (`0.641` vs. `0.240`).
* Asynchronous strand-displacement replication shatters PR2 (`53.8%` raw / `76.7%` unbiased vs. `99.95%` nuclear). Blind 100-bp Schwarz-BIC LRV-PELT segmentation detects $K = 2$ regimes in `GC-skew` ($R^2 = 0.170$, changepoint at `3,315 bp`, directly at the 12S/16S rRNA–`ND1` boundary) and $K = 2$ in $\chi_{\text{KM}}$ ($R^2 = 0.078$, `10,746 bp`).
* Circular WW/SS FFT reveals a crisp 3-bp coding beat (`+0.0103`) and **no** 10.3-nt nuclear nucleosome peak (`SNR = 1.48`, phase difference `68.8°` vs. nuclear `175°`), directly confirming histone-free TFAM compaction.

![Track H1 — The 25th Human Chromosome](results_human_mito_atlas/figures/fig_H1_chrM_25th_chromosome_ring.png)

#### Track H2: Global Human Haplogroup Torus Atlas (`n = 73`, `L0 -> Z`)
* SHA-256 deduplication of 82 valid NCBI GenBank complete rings yields **73 unique human genomes** across 21 macro-haplogroups and **547 unbiased neutral SNPs** extracted via 15-mer anchor chains.
* Alignment-free Beyond-M2 toric distance recovers the Out-of-Africa cline without MSA (Africa Root vs. West Eurasia $r_{\text{rb}} = +0.768$, $q_{\text{BH}} = 1.45\times 10^{-4}$; `L0` `27,951 ppm` $\to$ `H` `4,359 ppm`).
* **Phylogenetic Firewall:** Apparent Arctic CpG O/E depression ($r_{\text{rb}} = -0.613$) is completely explained by deep Out-of-Africa **M-branch vs. N-branch** ancestry (`0.637` vs. `0.642`, $r_{\text{rb}} = -0.981$, $p = 2.02\times 10^{-12}$; within Arctic Americas M vs. N `r_rb = -1.000`, $p = 8.40\times 10^{-4}$).

![Track H2 — Global Human Mitochondrial Haplogroup Torus Atlas](results_human_mito_atlas/figures/fig_H2_global_haplogroup_atlas.png)

#### Track H3: 430,000-Year Paleo-mtDNA Chronology & TV-Shield Firewall
* Audits **17 complete rings** from modern rCRS through ancient *H. sapiens* (Ötzi, Loschbour, Kostenki 14, Tianyuan), 4 Neanderthals, 3 Denisovans, Sima de los Huesos (`430,000 BP`), and 4 great apes (`6–14 Myr`), yielding a monotonic toric clock ($\rho_S = +0.822$, $p = 9.42\times 10^{-5}$).
* Because post-mortem deamination drives `(C>T + G>A)/(T>C + A>G)` from `0.33–0.50` in Holocene *H. sapiens* to `0.95–1.11` in archaic hominins, our symmetric **TV-Shield** (masking all transitions identically in reference and query) sharpens the `5.3k–430k BP` hominin clock from raw $\rho_S = +0.578$ ($p = 0.0490$) to **$\rho_S = +0.670$** ($p = 0.0171$).

![Track H3 — 430,000-Year Paleo-mtDNA Chronology](results_human_mito_atlas/figures/fig_H3_paleo_430kyr_chronology.png)

#### Track H4: Human Nuclear Mitochondrial Fossils (NUMTs)
* Comparing **23 verified homologous human NUMTs** (`16` ancient fixed RefSeq pseudogenes, `7` young polymorphic insertions) against exact coordinate-matched live rCRS slices reveals universal directional nuclearization: **`|GC-skew|` relaxes in `23/23` fossils** ($p = 2.38\times 10^{-7}$), ancient NUMTs lose `-0.299` CpG O/E ($p = 4.18\times 10^{-3}$) and `-4.55%` GC, and alignment-free toric divergence ($1 - \cos_{\text{BM2}}$) forms a precision nuclear fossilization clock against `|GC-skew|` relaxation (**$\rho_S = -0.954$**, $p = 2.05\times 10^{-12}$) and CpG erosion (**$\rho_S = -0.865$**, $p = 1.04\times 10^{-7}$).

![Track H4 — Human Nuclear Mitochondrial Fossils](results_human_mito_atlas/figures/fig_H4_numt_nuclear_fossils.png)

---

### Part II: Clinical Genetics, TALED/DdCBE Safety, Onco-Shield & VUS Triage (`H5–H7`)

#### Track H5: Three-Way Clinical Control & 16,569-bp TALED/DdCBE Base-Editing Safety Atlas
* **Antipodal Keto–Amino Diode:** In L-strand OXPHOS genes (`CDS_H12`), strict pathogenic SNVs drive keto-to-amino collapse ($\Delta\chi_{\text{KM}} = -0.813$, $\Delta\mathrm{KD} = -2.58$), while on antipodal H-strand `ND6` the polarity inverts identically ($\Delta\chi_{\text{KM}} = +1.000$, $\Delta\mathrm{KD} = +2.33$).
* **Zero-NMF NNLS Refutation of ROS `G>T`:** Deterministic global NNLS attributes **0.0%** of mutational flux to oxidative 8-oxoG `G>T` transversions across Pathogenic (`n = 32`), P+LP (`n = 118`), and Benign (`n = 1,001`) cohorts.
* **Ascertainment Diagnostic:** ClinVar Benign CDS variants are **85.1% missense** (`627/737`) vs. **29.9% missense** (`102/341`) in unbiased H2 neutral haplogroups (Pathogenic vs. H2 Neutral Fisher $p = 4.03\times 10^{-8}$, $q_{\text{BH}} = 4.84\times 10^{-7}$).
* **Base-Editing Safety (`±5 bp` Table 2 Window, Overlapping CDS + tRNA/rRNA):** Across 32 strict Pathogenic SNVs (`118` P+LP): **TALED** (`13/32`; `59/118`) has only `2` (`12`) clean safe windows and `1` lethal Table 2 stop-bystander (`m.13513G>A` `ND5`); **DdCBE** (`16/32`; `47/118`, canonical `5'-TC-3'` in `0/16` strict / `12/47` P+LP) has `1` (`7`) clean window and `1` lethal Table 2 stop-bystander (`m.14487T>C` `ND6`); `3/32` (`12/118`) are non-editable transversions.

![Track H5 — 3-Way Clinical Control and NNLS](results_human_mito_atlas/figures/fig_H5_clinvar_3bit_v4_and_nnls.png)
![Track H5 — TALED and DdCBE Base-Editing Safety Atlas](results_human_mito_atlas/figures/fig_H6_taled_ddcbe_editing_safety_map.png)

#### Track H6: Dual-Layer Mito-Nuclear Anti-Cancer Shield Audit
* **Layer 1 (`chrM`, `n = 228` unique somatic cancer SNVs):** `145` tumor-private SNVs from 40 complete NCBI human tumor rings + `83` ClinVar Neoplasm MT SNVs. Zero-NMF NNLS confirms **0.0% ROS `G>T`**; Table 2 stop-gained truncations (`3/165 = 1.82%`: `m.4720G>A` `ND2`, `m.6264G>A` `COX1`, `m.11403G>A` `ND4`) are enriched over Benign (`0/740`, $p = 5.97\times 10^{-3}$, $q_{\text{BH}} = 0.0338$).
* **Layer 2 (NCI GDC Nuclear Shield, `n = 1,659` unique GRCh38-verified SNVs across 18 genes):** Strong G/C loss ($\Delta\chi_{\text{SW}} = -0.527$), `74.5%` missense selection ($p = 3.27\times 10^{-17}$ vs. cancer mtDNA), and **70/1,509 (`4.64%`)** premature stops peaking in **MOMP Apoptosis (`7.22%`: `BAX` `8.45%`, `BAK1` `6.78%`, `VDAC1` `6.25%`)** and **`CGAS` (`8.60%`)**.
* **Anti-Overclaim TCGA Control:** Viral-associated TCGA tumors (`CESC`/`HNSC`/`LIHC`/`STAD`) show **no** excess APOBEC3 `TCW` editing over non-viral TCGA tumors (`14.5%` vs. `11.2%`, $p = 0.244$; excluding `UCEC`/`SKCM` hypermutators `17.9%`, $p = 0.387$).

![Track H6 — Mito-Nuclear Anti-Cancer Shield Audit](results_human_mito_atlas/figures/fig_H7_onco_mito_gatekeeper_audit.png)

#### Track H7: Zero-Parameter `TPI_p0`, VUS Triage & 81.0% Table 1 vs. Table 2 Stop Trap

$$\mathrm{TPI}_{p0}(v) = \frac{1}{4}\Bigl(c_{\mathrm{pop}}(v) + c_{\mathrm{evo}}(v) + c_{V_4}(v) + c_{\mathrm{bio}}(v)\Bigr) \in [0, 1]$$

| Validation Benchmark | `TPI_p0` ROC-AUC ($p$) | `c_bio` | `c_evo` | `c_V4` | `c_pop` | `3600D` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Pathogenic vs. Benign** (`32` vs. `1,001`) | **0.760** (`5.51e-07`) | 0.582 | 0.723 | 0.656 | 0.583 | 0.508 |
| **Blind Holdout LP vs. LB** (`86` vs. `599`) | **0.819** (`1.03e-21`) | 0.785 | 0.721 | 0.668 | 0.538 | 0.535 |
| **ClinGen VCEP Path vs. Ben** (`95` vs. `21`) | **0.821** (`4.10e-06`) | 0.726 | 0.824 | 0.595 | 0.714 | 0.557 |
| **Pathogenic vs. H2 Neutral**$^\dagger$ (`32` vs. `547`) | **0.976** (`1.21e-19`) | 0.749 | 0.832 | 0.674 | 1.000$^\dagger$ | 0.539 |
| **ClinGen VCEP vs. H2 Neutral**$^\dagger$ (`95` vs. `547`) | **0.974** (`1.71e-49`) | 0.826 | 0.853 | 0.614 | 1.000$^\dagger$ | 0.534 |

<sub>$^\dagger$ In H2 Neutral contrasts, `c_pop = 0` identically on H2 by construction (`c_pop` AUC = 1.000); the first three benchmarks are strictly non-circular.</sub>

* **Live ClinVar VUS Triage (`n = 1,234`):** Flags `665` high-risk VUS (`TPI_p0 >= 0.75`, absent from H2), `23` hidden stop/start-loss lesions, `21` cancer-overlapping variants, and `115` clean-editable high-risk VUS.
* **Dual-Branch Table 1 vs. Table 2 Stop Trap:** Exactly **17/21 (81.0%)** of ClinVar VUS `stop_gained` variants are invisible to nuclear Table 1 pipelines (`13` `GGA/GGG/ATG -> AGA/AGG` miscalled as Arg + `4` `TGA -> TAA` miscalled as `* -> *`), alongside Table-1-blind Likely Benign `m.3308T>G` (`ATA -> AGA`, `Met -> STOP` in `ND1`).

<details>
<summary><strong>Click to inspect Top-10 Highest-Risk ClinVar VUS (<code>TPI_p0 = 1.000</code>) with Cancer Overlap &amp; Base-Editing Safety</strong></summary>

| Variant | Gene | Table 2 Consequence | `TPI_p0` | Cancer Somatic? | Editor & ±5 bp Window Safety |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `m.6264G>A` | `COX1` | `stop_gained` | **1.000** | **YES** | `TALED` (`Missense_Bystander`) |
| `m.3249G>A` | `TRNL1` | `non_coding` (stem break) | **1.000** | **YES** | `TALED` (`RNA_Bystander`) |
| `m.4974G>A` | `ND2` | `stop_gained` | **1.000** | no | `TALED` (**`Clean_Safe_Window`**) |
| `m.8782G>A` | `ATP6` | `stop_gained` | **1.000** | no | `TALED` (**`Clean_Safe_Window`**) |
| `m.9379G>A` | `COX3` | `stop_gained` | **1.000** | no | `TALED` (**`Clean_Safe_Window`**) |
| `m.15170G>A` | `CYTB` | `stop_gained` | **1.000** | no | `TALED` (**`Clean_Safe_Window`**) |
| `m.9984G>A` | `COX3` | `stop_gained` | **1.000** | no | `TALED` (**`Clean_Safe_Window`**) |
| `m.8529G>A` | `ATP8` | `stop_gained` | **1.000** | no | `TALED` (`Lethal_Stop_Bystander`) |
| `m.9049G>A` | `ATP6` | `stop_gained` | **1.000** | no | `TALED` (`Missense_Bystander`) |
| `m.8570T>C` | `ATP8` | `stop_loss` | **1.000** | no | `DdCBE` (`Missense_Bystander`) |

</details>

![Track H7 — Zero-Parameter Clinical Pathogenicity Validation and VUS Triage](results_human_mito_atlas/figures/fig_H8_vus_triage_and_roc.png)

---

### Part III: BLAST-Blind Horizon, Non-Canonical MDPs & 1.5-Gyr Bridge (`H8`)

* **BLAST-Blind Horizon:** Under exact Jukes–Cantor divergence on circular `chrM`, BLAST 11-mer survival drops to **0.36%** at 40% divergence (15-mer `0.047%`), whereas chiral $\cos(W_{--})$ retains **77.4%** and $\cos(W_{-+})$ retains **73.3%**. Deterministic 100-bp block-scrambling preserves $\cos_{\text{BM2}} = 0.9591$ (`0.9844` at 300-bp).
* **Non-Canonical MDPs (`MOTS-c`, `SHLP2`, `Humanin`, `SHLP6`, `SHMOOSE`):** Dual Table 1/Table 2 translation proves that internal `AGA`/`AGG` stops in `MOTS-c`, `SHLP2`, and `Humanin` require cytosolic Table 1 translation; our **rRNA Background Conservation Firewall** shows rRNA-embedded MDP conservation (`98.6%`) is confounded by host 12S/16S rRNA structural conservation (`97.4%`).
* **1.5-Gyr Endosymbiont Bridge:** Human `chrM` (`CpG O/E = 0.641`, `SNR = 1.48`), *Reclinomonas americana* mtDNA (`0.771`, `2.41`), *S. cerevisiae* mtDNA (`1.606`, `1.59`), and *Rickettsia prowazekii* (`0.727`, `1.82`) share the non-histone, non-DNMT1 bacterial physical regime opposite to human nuclear T2T-24 (`0.240`, `10.3 nt` wrap).

![Track H8 — BLAST-Blind Horizon, MDPs and 1.5-Gyr Endosymbiont Bridge](results_human_mito_atlas/figures/fig_H9_blast_blind_cryptic_mdps.png)

---

### Part IV: Viral Shutdown, Dual-Strand Complementarity, Thermodynamics & Antipyretics (`H9–H12`)

#### Track H9: Wet-Lab Viral Shutdown (`GSE147507`) & 10-Virus RefSeq Audit
* Across all 78 human RNA-seq samples (`21,797` genes) of `GSE147507` (Blanco-Melo et al., *Cell* 2020), productive SARS-CoV-2 collapses **22/23 nuclear OXPHOS core subunits** ($p = 5.72\times 10^{-6}$) in Calu-3 (`-0.64`), A549-ACE2 (`-0.83`), and post-mortem COVID-19 human lungs (`-1.73`, with `POLG/TFAM = -2.15`, `MAVS/cGAS = -2.57`, `APOBEC3A/B = +1.15`), while RSV (`-0.54`, $p = 2.6\times 10^{-3}$) and HPIV3 (`-0.43`, $p = 0.035$) show milder Complex I suppression and low-MOI NHBE (`+0.06`) / IAV (`-0.04`) act as specificity controls.
* Paired testing of mitochondrial-hijacker CDS vs. rest-of-virus CDS across 10 canonical human pathogens honestly finds **no** universal nucleotide-composition shift ($p \ge 0.18$).

![Track H9 — Viral Shutdown of the Mitochondrial Shield](results_human_mito_atlas/figures/fig_H10_viral_mito_shutdown_wetlab.png)

#### Track H10: Dual-Strand Complementarity, Perez (2017) Firewall & Mito-to-Nucleus DNA Fueling
* **37/37 Zero-Exception Strand Bipartition:** All `28/28` L-strand (`+`) genes are Amino-polarized ($\chi_{\text{KM}} < 0$) and all `9/9` H-strand (`-`) genes are Keto-polarized ($\chi_{\text{KM}} > 0$; Fisher **$p = 8.04\times 10^{-9}$**). Across the 22 mt-tRNAs, anticodon position 2 inverts polarity between strands (MW **$p = 0.0094$**; `6/6` hydrophobic `NUN` tRNAs on `+`).
* **Perez (2017) Non-Numerological Control Firewall:** Proves exact modular-wrap identity $S_{qL+r}(x) = q N_{\text{A+C}} + S_r(x)$ (`max_err = 0` for `17711/28657/46368`) and **falsifies** disease specificity of raw 6,765-bp joint-hit drops (`28.1%` Pathogenic vs. `32.2%` Benign, Fisher $p = 0.704$), isolating the genuine signal strictly to directional $\Delta\chi_{\text{KM}}$.
* **Wet-Lab DNA Fueling Coupling (`GSE147507`, `n = 78`, within-series residualized $\rho_S^{\text{ws}}$):** OXPHOS co-collapses tightly with ETC-coupled pyrimidine synthesis (`Pyrimidine_ETC_Mito` $\rho_S^{\text{ws}} = +0.693$, `DHODH` `+0.676`), nuclear DNA replication/BER/HR repair (`+0.644`, `OGG1` `+0.627`, `POLE` `+0.550`), and mitochondrial 1C purine supply (`+0.352`, `SHMT2` `+0.441`), opposite to `TET2` (`-0.827`) and antiviral `CMPK2` (`-0.320`).

![Track H10 — Dual-Strand Complementarity and Mito-to-Nucleus DNA Fueling](results_human_mito_atlas/figures/fig_H11_dual_strand_mito_dna_feeder.png)

#### Track H11: Mitochondrial Thermodynamics & Isothermal vs. Febrile Uncoupling
* **SantaLucia (1998) Duplex Fragility (`0.15 M Na+`):** The 22 human mt-tRNAs are significantly more thermally fragile than the 13 OXPHOS CDS (median $T_m = 84.3^\circ\text{C}$, min $76.9^\circ\text{C}$ in `TRND`/`TRNR`, vs. $86.6^\circ\text{C}$; $\Delta T_m = -2.2^\circ\text{C}$, $p = 0.0315$).
* **Arrhenius ssDNA Deamination (`Ea = 117 kJ/mol`):** Hydrolytic cytosine deamination accelerates `1.54×` at $40^\circ\text{C}$, `1.91×` at $41.5^\circ\text{C}$, `6.20×` in an active $50^\circ\text{C}$ matrix, and **10.57×** at $54^\circ\text{C}$.
* **Isothermal vs. In-Vivo Lung `UCP2` Inversion:** `UCP2` drops in $37^\circ\text{C}$ cell infections (`-1.37` to `-2.15`) yet surges **`+3.36 log2FC`** in *in vivo* COVID-19 lung biopsies (scoped for bulk tissue/immune composition).

![Track H11 — Mitochondrial Thermodynamics and Febrile Uncoupling](results_human_mito_atlas/figures/fig_H12_thermal_stability_and_uncoupling.png)

#### Track H12: Antipyretic IMM Matrix Trapping, Viral Detox Collapse & Direct Ruxolitinib Trial
* **Henderson–Hasselbalch & Nernst Partitioning (`pH 7.0 -> 8.0`, $\Delta\Psi = -160\;\text{mV}$, Nernst efflux `398×`):** Acidic NSAIDs/salicylates (Salicylate `10.00×`, Diclofenac `9.99×`, Naproxen `9.99×`, Ibuprofen `9.97×`) trap strongly in the alkaline matrix as catalytic protonophores, whereas neutral Paracetamol/APAP (`pKa = 9.38`, `1.04×`) is non-protonophoric and acts via CYP2E1 $\to$ NAPQI GSH depletion.
* **Viral Detox Collapse (`GSE147507`):** `PhaseII_Drug_Conjugation` ($\rho_S^{\text{ws}} = +0.797$, $q = 2.1\times 10^{-17}$), `Reye_Mito_BetaOxidation` (`+0.680`, COVID-19 lung `-2.31`), and `APAP_GSH_Mito_Detox` (`+0.602`, A549-ACE2 `-1.21`) co-collapse with OXPHOS.
* **Direct Wet-Lab Ruxolitinib (JAK1/2) Trial (`Series16`):** Ruxolitinib silences `IFN_Antiviral_Alarm` by **`-4.65 log2FC`** (~25-fold) yet leaves OXPHOS (`+0.08`), Reye $\beta$-oxidation (`+0.12`), and APAP GSH detox (`+0.08`) unrescued—proving viral mitochondrial shutdown acts **upstream** of JAK–STAT IFN signaling. All `4/4` canonical `MT-RNR1` aminoglycoside-ototoxicity loci (`m.1555A>G`, `m.1494C>T`, `m.1095T>C`, `m.827A>G`) are verified across live ClinVar buckets.

![Track H12 — Antipyretic and Anti-Inflammatory Drug-Mitochondrial Audit](results_human_mito_atlas/figures/fig_H13_antipyretic_drug_mito_audit.png)

---

### Part V: Central Dogma Causal Closure (`H13`)

* **Ratner (1999) $\text{G}_{3+}$ Hole-Sink & G4 Asymmetry:** `chrM` partitions $\text{G}_{3+}$ runs **7.0×** onto the H-strand (`-`) template/`ND6` strand (`400` runs, `5` G4) vs. the L-strand (`+`) coding strand (`57` runs, `0` G4; binomial **$p = 1.66\times 10^{-64}$**).
* **Ojala–Attardi Poly-A Stop Completion & Pos-35 Deamination Shield:** Exactly `6/13` human OXPHOS CDS terminate in incomplete `T`/`TA` codons completed by `ELAC2`/`MTPAP`; anticodon position 35 is shielded from $D_{\text{ssH}}$ deamination by its native DNA strand in **17/22 (`77.3%`, $p = 0.0169$)** vs. chance at positions 34/36 (`9/22`, $p = 0.523$).
* **Taurine ($\tau\text{m}^5\text{U}_{34}$) Wobble-G Bottleneck on `ND6`:** H-strand `ND6` carries **16.6×** higher `UUG` Leu density (`4.60%` vs. `0.28%`, Fisher **$p = 4.98\times 10^{-7}$**) and `60.6%` vs. `11.7%` taurine 2-box `NNG` usage ($p = 4.13\times 10^{-10}$), mechanistically explaining selective `ND6`/Complex I failure in MELAS (`TRNL1`) and MERRF (`TRNK`).
* **Selective Viral Mitoribosome Shutdown (`GSE147507`):** Nuclear mitoribosomes (`76` pseudogene-free `MRPL*/MRPS*`) track OXPHOS with near-perfect fidelity (**$\rho_S^{\text{ws}} = +0.916$**, $q_{\text{BH}} = 6.4\times 10^{-31}$) and are suppressed significantly harder than `83` cytosolic ribosomes (`RPL*/RPS*`) by SARS-CoV-2 in Calu-3 and COVID-19 lungs, opposite to RSV and HPIV3.

<details>
<summary><strong>Click to inspect Direct Organelle Ribosome Selectivity (<code>MRPL/MRPS</code> vs. <code>RPL/RPS</code>) across all 7 contrasts</strong></summary>

| Wet-Lab Contrast (`GSE147507`) | Mitoribosome (`76`) `log2FC` | Cyto Ribosome (`83`) `log2FC` | `Mito - Cyto` Delta | Exact MW `r_rb` | Exact `p` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Calu3_SARS2** | `-0.44` | `-0.13` | **`-0.30`** | `-0.425` | `3.83e-06` |
| **COVID19_Lung** | `-1.55` | `-1.09` | **`-0.45`** | `-0.230` | `1.23e-02` |
| **A549ACE2_SARS2** | `-0.59` | `-0.56` | `-0.02` | `+0.036` | `6.99e-01` |
| **Rux_Delta_vsS2** | `+0.10` | `+0.00` | **`+0.09`** | `+0.451` | `9.43e-07` |
| **A549_IAV** | `+0.05` | `+0.13` | `-0.08` | `-0.095` | `3.01e-01` |
| **A549_RSV** | `-0.44` | `-0.89` | **`+0.45`** | `+0.244` | `7.93e-03` |
| **A549_HPIV3** | `-0.19` | `-0.83` | **`+0.63`** | `+0.416` | `5.97e-06` |

</details>

![Track H13 — Central Dogma Causal Closure](results_human_mito_atlas/figures/fig_H14_central_dogma_dna_rna_trna_closure.png)

---

## Master Anti-Overclaim & Zero-Numerology Firewall Ledger

Every primary discovery is sealed alongside every explicitly scoped, null, or falsified control tested by the engine:

| Track | Verdict | Exact Quantitative Basis & Explicit Boundary Condition |
| :--- | :---: | :--- |
| **H0.** Algebraic & Zero-RNG Gate | **PASS** | `142/142` self-tests passed; AST zero-RNG; PELT = exact DP (`err = 0.00`); Table 2 even fibers. |
| **H1.** 25th Chr Regime vs. T2T-24 | **PASS** | CpG O/E `0.641` vs. `0.240` (`2.67×`); PR2 raw `53.8%` vs. `99.95%`; WW 10-bp SNR `1.48` (no histones). |
| **H2.** OOA Atlas vs. Arctic CpG | **PASS / SCOPED** | OOA BM2 $r_{\text{rb}} = +0.768$ ($q = 1.5\times 10^{-4}$). *Firewall:* Arctic CpG shift is M-vs-N branch ancestry ($r_{\text{rb}} = -0.981$, $p = 2.0\times 10^{-12}$), not climate; Arctic N $\chi_{\text{KM}}$ shift is tiny ($\Delta \approx 0.0009$, $n = 4$). |
| **H3.** 430-kyr Paleo Toric Clock | **PASS** | All+Apes $\rho_S = +0.822$ ($p = 9.4\times 10^{-5}$); TV-Shield sharpens hominin clock `0.578 -> +0.670` ($p = 0.0171$). |
| **H4.** NUMT Fossilization Clock | **PASS** | `|GC-skew|` relaxes `23/23` ($p = 2.4\times 10^{-7}$); clock $\rho_S = -0.954$ ($p = 2.1\times 10^{-12}$) & CpG `-0.865`. |
| **H5.** 3-Way Clinic & Editing Map | **PASS / CAVEAT** | Antipodal H12/`ND6` $\Delta\chi_{\text{KM}}$ flip; ROS `G>T = 0.0%`; TALED/DdCBE stop bystanders mapped. *Firewall:* Benign `85.1%` missense ascertainment vs. `29.9%` neutral. |
| **H6.** Mito-Nuclear Cancer Shield | **PASS / NULL** | `chrM` ROS `G>T = 0.0%`; Nuclear shield `4.64%` stops (MOMP `7.22%`). *Firewall:* Viral vs. non-viral TCGA APOBEC3 is **null** ($p = 0.244$). |
| **H7.** `TPI_p0` & T1/T2 Stop Trap | **PASS / NULL** | Non-circular Holdout AUC `0.819`, ClinGen VCEP `0.821`; `17/21` (`81.0%`) T1-blind VUS stops. *Firewall:* Nussinov tRNA stem Fisher is **null** ($p = 0.443$); H2 AUC `0.974–0.976` includes `c_pop = 1.000`. |
| **H8.** BLAST-Blind & MDPs | **PASS / SCOPED** | At 40% div. 11-mer `0.36%` vs. $V_4$ `77.4%`; 1.5-Gyr endosymbiont regime confirmed. *Firewall:* MDP conservation (`98.6%`) confounded by host rRNA (`97.4%`). |
| **H9.** Viral Shutdown vs. 10 Viruses | **PASS / NULL** | Wet-lab SARS-CoV-2 OXPHOS `22:1` down ($p = 5.7\times 10^{-6}$). *Firewall:* Paired viral hijacker vs. rest CDS composition is **null** ($p \ge 0.18$). |
| **H10.** 37/37, Perez FW & Fueling | **PASS / FALSIFIED** | `37/37` bipartition ($p = 8.0\times 10^{-9}$); Pos-2 inversion ($p = 0.0094$); `DHODH` `+0.68`. *Firewall:* Perez 6765-bp hit-drop specificity **falsified** ($p = 0.704$ vs. Benign). |
| **H11.** Thermo & Febrile `UCP2` | **PASS / NULL** | tRNAs $\Delta T_m = -2.2^\circ\text{C}$ ($p = 0.0315$); `UCP2` inverts `-2.15 -> +3.36` in vivo (tissue-composition scoped). *Firewall:* Strict tRNA stem H-bond loss is **null** ($p = 0.729$). |
| **H12.** Drugs, Detox & Ruxolitinib | **PASS / SCOPED** | NSAID trap `10.0×` vs. APAP `1.04×`; viral Phase-II/Reye/GSH collapse ($\rho_S^{\text{ws}} = +0.60$ to $+0.80$). *Firewall:* Ruxolitinib silences IFN (`-4.65`) without rescuing OXPHOS (`+0.08`). |
| **H13.** Central Dogma Closure | **PASS** | $\text{G}_{3+}$ `7.0×` ($p = 1.7\times 10^{-64}$); Pos-35 shield `17/22` ($p = 0.0169$); `ND6` `UUG` `16.6×` ($p = 5.0\times 10^{-7}$); Mitoribosome $\rho_S^{\text{ws}} = +0.916$ ($q = 6.4\times 10^{-31}$). |

---

## Repository Layout

```text
mito-torus-atlas/
├── README.md                                        # This document
├── LICENSE                                          # MIT License
├── human_mito_atlas_v172.py                         # Standalone Zero-RNG, p=0 verification engine (142/142 self-tests)
├── data_human_mito/                                 # Frozen NCBI, ClinVar, ClinGen VCEP, NCI GDC & GEO (GSE147507) caches
├── data_mito/                                       # Frozen reference & comparative mitochondrial caches
└── results_human_mito_atlas/
    ├── HUMAN_MITO_ATLAS_REPORT.md                   # Auto-generated full Markdown audit report
    ├── HUMAN_MITO_ATLAS_RUN_LOG.txt                 # Complete deterministic execution log
    ├── human_mito_atlas_receipt.json                # Cryptographic SHA-256 provenance receipt (17 artifacts)
    ├── human_mito_atlas_v1_results.json             # Complete structured JSON results across Tracks H0–H13
    └── figures/
        ├── fig_H1_chrM_25th_chromosome_ring.png
        ├── fig_H2_global_haplogroup_atlas.png
        ├── fig_H3_paleo_430kyr_chronology.png
        ├── fig_H4_numt_nuclear_fossils.png
        ├── fig_H5_clinvar_3bit_v4_and_nnls.png
        ├── fig_H6_taled_ddcbe_editing_safety_map.png
        ├── fig_H7_onco_mito_gatekeeper_audit.png
        ├── fig_H8_vus_triage_and_roc.png
        ├── fig_H9_blast_blind_cryptic_mdps.png
        ├── fig_H10_viral_mito_shutdown_wetlab.png
        ├── fig_H11_dual_strand_mito_dna_feeder.png
        ├── fig_H12_thermal_stability_and_uncoupling.png
        ├── fig_H13_antipyretic_drug_mito_audit.png
        └── fig_H14_central_dogma_dna_rna_trna_closure.png
```

---

## Quickstart, Independent Audit Checklist & CLI Reference

**Minimal Dependencies:** Python 3.9+, `numpy`, and `matplotlib` (optional, only for 300-DPI figures). Zero SciPy, PyTorch, TensorFlow, or scikit-learn dependencies.

```bash
# Clone the repository (includes frozen caches for instant offline reproduction)
git clone [https://github.com/Dr-Logvinovich/mito-torus-atlas.git](https://github.com/Dr-Logvinovich/mito-torus-atlas.git)
cd mito-torus-atlas
pip install numpy matplotlib

# 1. Verify the Zero-RNG AST firewall and all 142/142 algebraic self-tests (~2 s)
python3 human_mito_atlas_v172.py --self-test

# 2. Reproduce ALL 14 tracks (H0–H13) + 14 300-DPI figures completely OFFLINE (~70 s)
python3 human_mito_atlas_v172.py --all --offline

# 3. Or run live against NCBI E-utilities, ClinVar, ClinGen VCEP, NCI GDC & NCBI GEO
python3 human_mito_atlas_v172.py --all
```

### Independent 3-Step Reviewer Audit Checklist
1. **Verify Zero-RNG & Algebra:** Run `--self-test` and confirm `ALL 142/142 SELF-TESTS PASSED! (Zero-RNG AST Verified)` with script SHA-256 `f1666a02...`.
2. **Verify Frozen Offline Reproduction:** Run `--all --offline` to regenerate every JSON table, Markdown report, and 300-DPI figure strictly from `data_human_mito/` and `data_mito/` without network calls.
3. **Verify Cryptographic Integrity:** Run the one-line Python SHA-256 checker below to confirm all 17 archived artifacts match `human_mito_atlas_receipt.json`.

### Additional CLI Options

| Flag | Purpose |
| :--- | :--- |
| `--self-test` | Runs Track H0 only (AST Zero-RNG guard + 142/142 startup algebraic tests). |
| `--preflight` | Tests live NCBI E-utilities / API connectivity before a fresh online harvest. |
| `--discover-ncbi` | Refreshes and freezes `human_mito_manifest.json` from live NCBI endpoints. |
| `--all --offline` | Executes all 14 tracks strictly from archived local caches (`data_human_mito/`, `data_mito/`). |
| `--t2t-chr-dir <dir>` | Optional path to local T2T-CHM13v2.0 FASTA chromosomes for direct nuclear NUMT scanning. |

---

## Cryptographic Provenance (All 17 SHA-256 Digests)

Sealed by `human_mito_atlas_v172.py` on **UTC `2026-12-10T16:01:47Z`** (`142/142` self-tests passed, runtime `69.82 s`, `zero_rng = true`, `zero_nmf = true`, `free_parameters = 0`):

| Artifact Filename | SHA-256 Digest |
| :--- | :--- |
| `human_mito_atlas_v172.py` | `f1666a023d2711cc08b9fea30a5a3a0475eed9ea60fd22a805c2dc2a47c1f122` |
| `results_human_mito_atlas/human_mito_atlas_v1_results.json` | `910ccd2d5d9f0a03e989f0021d625606ce8df960231e3b8401b96a5342b3e72b` |
| `results_human_mito_atlas/HUMAN_MITO_ATLAS_REPORT.md` | `d367053fe2ceda92c27f83fac745c7f443076b7e713c196eaa012de4fe9089e7` |
| `results_human_mito_atlas/figures/fig_H1_chrM_25th_chromosome_ring.png` | `caf52d189f3ee2902f4b2e451c3551c9fe4c8b987b5b7298ff0eab647dad8177` |
| `results_human_mito_atlas/figures/fig_H2_global_haplogroup_atlas.png` | `13647e48ac2b202f82293023f5f4517f5c29b1eaa4056e4a8563d8f2a8edfe35` |
| `results_human_mito_atlas/figures/fig_H3_paleo_430kyr_chronology.png` | `de0b9d3de29781f6643900ec21dface531492f7d3d3256927b573154b2e103f5` |
| `results_human_mito_atlas/figures/fig_H4_numt_nuclear_fossils.png` | `141408826d7552585621787c048cb19e5fad07734175ddcea88083a07457dfad` |
| `results_human_mito_atlas/figures/fig_H5_clinvar_3bit_v4_and_nnls.png` | `d5baf36e922ddaccd90bf1d57877102c0900719e9e8951a971846ea7c54c2686` |
| `results_human_mito_atlas/figures/fig_H6_taled_ddcbe_editing_safety_map.png` | `8917004b62b401e2cfedc8370acc7f7209a3dd9828d8e85a3e702c9c47f8108f` |
| `results_human_mito_atlas/figures/fig_H7_onco_mito_gatekeeper_audit.png` | `7e9ffbc7207d481dea8991c92dbe23d02619153ccfb0c2245ac5773751774bc2` |
| `results_human_mito_atlas/figures/fig_H8_vus_triage_and_roc.png` | `6dc03adb9d4f4266dba6760f3af5ed29fc5c1d2fab62a83afcbddc5ae79621c9` |
| `results_human_mito_atlas/figures/fig_H9_blast_blind_cryptic_mdps.png` | `3cbb4b95876f1b3295c174186c35b723336e05188a10a280d9792f8c1f55be4b` |
| `results_human_mito_atlas/figures/fig_H10_viral_mito_shutdown_wetlab.png` | `011c6956c212bb9f695c40e2c5a6c10ba9a84bc58c0e7ee8277e5dc3c23fc6ed` |
| `results_human_mito_atlas/figures/fig_H11_dual_strand_mito_dna_feeder.png` | `098bc349169166e60e7b13c44e681312b30321b72e9977f98869ede0851d8ee5` |
| `results_human_mito_atlas/figures/fig_H12_thermal_stability_and_uncoupling.png` | `1d356513821a3e53bee7671e72959bb72e2ef1c4a74fe4fafcdabb0bb41a15f8` |
| `results_human_mito_atlas/figures/fig_H13_antipyretic_drug_mito_audit.png` | `da5f15471c97ec781494217e1566e0d7d980761b9ba91e2d690cf542d8fda8f4` |
| `results_human_mito_atlas/figures/fig_H14_central_dogma_dna_rna_trna_closure.png` | `f607533de4dcebbe5f6eea041897e81160ad934475d0b2baec2cd5dca298d7b5` |

Verify all 17 digests locally in one command (Python 3.9+ compatible):

```bash
python3 -c '
import hashlib, json, pathlib
rc = json.loads(pathlib.Path("results_human_mito_atlas/human_mito_atlas_receipt.json").read_text())
digests = rc["sha256"]
for fn, expected in digests.items():
    p = next(x for x in [pathlib.Path(fn), pathlib.Path("results_human_mito_atlas")/fn, pathlib.Path("results_human_mito_atlas/figures")/fn] if x.exists())
    got = hashlib.sha256(p.read_bytes()).hexdigest()
    assert got == expected, f"MISMATCH {fn}: {got} != {expected}"
n = len(digests)
print(f"ALL {n}/{n} SHA-256 DIGESTS VERIFIED OK")
'
```

---

## Related Repositories in the Klein V4 Ecosystem

* **[`Dr-Logvinovich/keto-amino-codon-diode`](https://github.com/Dr-Logvinovich/keto-amino-codon-diode)** — The keto–amino structural diode of the genetic code across human DNA-repair knockouts, 5,234 hereditary diseases in ClinVar, and chiral base-editing safety.
* **[`Dr-Logvinovich/longevity-codon-torus`](https://github.com/Dr-Logvinovich/longevity-codon-torus)** — Alignment-free $64\times 64$ dicodon Klein $V_4$ torus syntax, convergent endothermy, and the Atlas-100 metazoan longevity benchmark.

---

## Data Sources, License & Citation

All primary biological datasets are publicly archived:
* **NCBI GenBank / RefSeq / E-utilities:** Human rCRS (`NC_012920.1`), 73 global human haplogroup genomes (`L0–Z`), 17 paleo-hominin & great ape rings, 23 NUMTs, 40 complete human tumor mtDNA rings, 10 mitochondria-hijacking viral genomes, and 3 endosymbiont reference genomes (*Reclinomonas americana*, *S. cerevisiae*, *Rickettsia prowazekii*).
* **NCBI ClinVar & ClinGen Mitochondrial Disease VCEP:** Complete paginated mitochondrial SNV release + FDA-recognized expert-panel curation.
* **NCI Genomic Data Commons (GDC):** Paired tumor–normal somatic SNV occurrences across 18 nuclear-encoded mitochondrial and antiviral shield gatekeepers (GRCh38-flank-verified).
* **NCBI GEO `GSE147507`:** Wet-lab human RNA-seq count matrix (Blanco-Melo et al., *Cell* 2020, `n = 78` samples, `21,797` genes), including Series 16 Ruxolitinib intervention.

**License:** Released under the [MIT License](LICENSE).

### BibTeX Citation

```bibtex
@misc{LogvinovichPerez2026_MitoTorusAtlas,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {The Human Mitochondrial Torus Atlas: Zero-Parameter Algebraic, Evolutionary, Clinical, Onco-Viral, Pharmacological, and Central Dogma Audit of the 25th Human Chromosome (chrM)},
  year         = {2026},
  month        = dec,
  version      = {1.7.2},
  publisher    = {GitHub / Zenodo},
  url          = {[https://github.com/Dr-Logvinovich/mito-torus-atlas](https://github.com/Dr-Logvinovich/mito-torus-atlas)}
}
```
