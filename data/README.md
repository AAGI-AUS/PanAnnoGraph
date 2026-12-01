# data/

Large files live in `data/raw/` and `data/processed/` and are **git-ignored**. This folder holds
the tool that fetches them.

## download_data.py

Standard library only. Resumes broken downloads, verifies checksums, checks disk space, and
writes `MANIFEST.tsv` next to the data.

```bash
# 1. Always look first: names, sizes, checksums of everything in the dataset
python3 data/download_data.py --list

# 2. See what a profile would fetch, without downloading
python3 data/download_data.py --profile rice --dry-run

# 3. Download (asks for --yes above 1 GiB)
python3 data/download_data.py --profile rice --yes
```

| Profile | Fetches | Size |
|---|---|---|
| `rice` | `RiceGraph_MGC.gfa`, `nb_allFeatures.gff3`, `IRGSP_nipponbare.fasta` and `.genome`, `refpath_odgi`, `refpath_vg`, readmes | about 4.5 GiB |
| `rice-paths` | `RiceGraph_MGC_paths.gfa` (P lines instead of W lines) | 4,580,346,040 bytes |
| `azucena` | `AzucenaRS1.fna` | 386,343,438 bytes |

There is no small plant graph in this dataset. The smallest real plant test set is cut out of the rice graph with
`python3 -m panannograph subset` (see `docs/PARSER_NOTES.md`) and then committed, so CI never needs the 4 GiB file.

Combine profiles with repeated `--profile`, or pick files with `--files NAME_OR_GLOB ...`.
Files are saved flat in `--outdir` (default `data/raw/rice`); use `--keep-dirs` if two files share a name.

### GrAnnoT's published outputs (useful as ground truth)

The results dataset (doi:10.23708/RRSKRA) lists GrAnnoT's own outputs for the rice graph, such as a
GAF, `segments.txt` and per-genome GFFs. Exact names and folders are **unverified**; list first:

```bash
python3 data/download_data.py --doi doi:10.23708/RRSKRA --list
python3 data/download_data.py --doi doi:10.23708/RRSKRA --files '*AzucenaRS1*' '*.gaf' \
    --outdir data/raw/rice_grannot_output --keep-dirs --dry-run
```

### Status

`--list` runs correctly against dataverse.ird.fr (24 files, 19.8 GiB). Downloads are tested against a local mock
server (`tests/test_download_data.py`); the first real download is still to be confirmed.

### Disk and memory

Plan for roughly 10 GiB free before fetching both graphs plus the FASTA. Check with `df -h /mnt`.
