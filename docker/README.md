# Docker Images

The CERFAC pipeline pulls images hosted on Docker Hub at [`brcachallenge/cerfac`](https://hub.docker.com/r/brcachallenge/cerfac). The workflows reference these by tag or pinned digest; see `CLAUDE.md` for the current list.

## 1. brcachallenge/cerfac:clinvar-v1
**Purpose**: Extract ClinVar variant data from NCBI  
**Base**: ubuntu:22.04  
**Key tools**: NCBI EDirect, Python (pandas, natsort)  
**Size**: ~257 MB compressed

Used by `get_gnomad_variants.wdl` for gene location lookup.

## 2. brcachallenge/cerfac:merge-v1
**Purpose**: Merge functional assay scores with clinical data  
**Base**: ubuntu:22.04  
**Key tools**: Python (pandas, natsort, requests)  
**Size**: ~242 MB compressed

Used by the older `merge_clinical_functional_data.wdl`. The current merge workflow, `merge_clinical_functional_data_vrs_offline.wdl`, uses `brcachallenge/cerfac:vrs-offline` to compute VRS IDs locally with no network calls.

## 3. brcachallenge/cerfac:gnomad-v3
**Purpose**: Query population variant frequencies  
**Base**: hailgenetics/hail:0.2.131-py3.11  
**Key tools**: Hail, gnomad package, Python  
**Size**: ~1.28 GB compressed

Used by `get_gnomad_variants.wdl` to retrieve allele frequencies from gnomAD.

## Using Published Images

Images are automatically pulled from Docker Hub when running workflows on Terra:

```bash
docker pull brcachallenge/cerfac:clinvar-v1
docker pull brcachallenge/cerfac:merge-v1
docker pull brcachallenge/cerfac:gnomad-v3
```

## Notes

- ClinVar and Merge images are 95% identical; consolidation possible in future
- gnomAD image is large due to Hail framework
- EDirect downloads from NCBI at build time (~1-2 minutes)
- All images assume docker user created (though workflows run as root)
