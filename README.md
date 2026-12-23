# uniprot-fastscan-qa: Sub-10-Second Swiss-Prot Release-Freeze QA & Dark-Matter Rescue

[![UniProt 8-Week Release Freeze QA Watchdog](https://github.com/crimeacs/uniprot-fastscan-qa/actions/workflows/uniprot-release-watchdog.yml/badge.svg)](https://github.com/crimeacs/uniprot-fastscan-qa/actions/workflows/uniprot-release-watchdog.yml)

Turnkey release-freeze quality-assurance linter and automated 8-week release watchdog for **UniProtKB/Swiss-Prot** and **TrEMBL**, powered by [`fastscan`](https://github.com/crimeacs/fastscan) (`2,048-bit` SIMD k-mer shingling + exact full-length residue verification).

---

## Why UniProt's Current 8-Week Pipeline Leaves `100%`-Identical Entries Uncharacterized

UniProt's automatic annotation engine (**UniRule + ARBA + PIRSR**, open-sourced as [`ebi-uniprot/unifire`](https://github.com/ebi-uniprot/unifire)):
1. **Never re-propagates across already-reviewed (`Swiss-Prot`) entries** when a human or model-organism ortholog is functionally characterized years later (for example, *Xenopus laevis* `sp|Q7SZ07|CP52B_XENLA` was reviewed in 2006 as `"Uncharacterized protein C16orf52 homolog B"` and remained uncharacterized after human `sp|Q8NHV5|MOSMO_HUMAN` — `167/167 aa = 100.00%` identical — was renamed `"Modulator of smoothened protein"`, `GN=MOSMO`).
2. **Requires an InterPro signature rule**, silently dropping small or single-family proteins lacking UniRule/ARBA coverage — leaving **72 reviewed Swiss-Prot entries** ([`data/uniprot_sprot_stranded_uncharacterized_72.tsv`](data/uniprot_sprot_stranded_uncharacterized_72.tsv)) and **44,292 unreviewed TrEMBL proteins** ([Full 76.29T-Pair Atlas](https://gist.github.com/crimeacs/706272c41349c4d47a924a2320685335)) titled `"Uncharacterized protein"` despite sharing `100.0%` / `>= 98%` full-length identity with experimentally characterized (`PE=1`/`PE=2`) reviewed proteins.

---

## Quick Start (SIB / EMBL-EBI Release Freeze Checklist)

```bash
pip install fastscan

# 1. Audit uniprot_sprot.fasta.gz (~6.7 s on all 576,073 reviewed proteins) for stranded Uncharacterized entries:
python3 swissprot_fastscan.py --self-audit -s uniprot_sprot.fasta.gz -o swissprot_stranded_worklist.tsv

# 2. Rescue rule-less FASTA queries in UniFIRE's exact 6-column TSV (or URML Fact XML) schema,
#    writing only unmatched sequences for downstream InterProScan 6:
python3 swissprot_fastscan.py \
  -i query_proteome.fasta \
  -s uniprot_sprot.fasta.gz \
  -o predictions_swissprot.out \
  -f TSV \
  --min-identity 0.98 \
  --unmatched-fasta unmatched_for_iprscan.fasta
```

---

## Sample Live Findings Across Swiss-Prot (`data/uniprot_sprot_stranded_uncharacterized_72.tsv`)

| Stranded Reviewed Entry | Current Title | `100.00%` Full-Length Identical Reviewed Donor | Recommended Name & Gene | Length |
| :--- | :--- | :--- | :--- | ---: |
| `sp\|Q7SZ07\|CP52B_XENLA` (*X. laevis*) | `Uncharacterized protein C16orf52 homolog B` | `sp\|Q8NHV5\|MOSMO_HUMAN` (`PE=1`) | **Modulator of smoothened protein** (`MOSMO`) | `167 aa` |
| `sp\|P52119\|RATB_ECOLI` (*E. coli* K12) | `UPF0125 protein RatB` | `sp\|A7ZQ58\|RNFH_ECO24` | **Protein RnfH** (`rnfH`) | `96 aa` |
| `sp\|A6T4E6\|Y006_KLEP7` (*K. pneumoniae*) | `UPF0246 protein KPN78578_00060` | `sp\|A0A0H3GRF3\|YAAA_KLEPH` | **DNA-binding and peroxide stress resistance protein YaaA** (`yaaA`) | `257 aa` |
| `sp\|P59967\|Y047_MYCBO` (*M. bovis*) | `Uncharacterized protein Mb0047c` | `sp\|P9WKI0\|INO1_MYCTO` | **Inositol-3-phosphate synthase** (`ino1`) | `367 aa` |
| `sp\|P0CA25\|VF122_ASFWA` (ASFV) | `Uncharacterized protein C122R` | `sp\|P0CA22\|RPB9_ASFK5` | **DNA-directed RNA polymerase RPB9 homolog** | `105 aa` |

---

## Related Upstream Resources

- **Full `533,883 Swiss-Prot x 153,646,132 TrEMBL` (`76.29T` Pairs) Functional Rescue & Contaminant Atlas:** https://gist.github.com/crimeacs/706272c41349c4d47a924a2320685335
- **Core SIMD Similarity Engine (`fastscan`):** https://github.com/crimeacs/fastscan
- **Author:** Artemii Novoselov ([ORCID 0000-0002-4079-0807](https://orcid.org/0000-0002-4079-0807), `novoselov.artemii@gmail.com`) · Apache-2.0 License
