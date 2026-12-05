# MSA tools image

This image contains Python, curl, and the pinned CESAR2 `mafIndex` and
`mafExtract` binaries used by MSA reference setup and regional extraction.
Builds must be published by CI for linux/amd64, matching the Ensembl HPC
execution nodes, and production configuration must use the resulting manifest
digest. The upstream CESAR binaries are x86-64; a local tag is development-only.

For a local HPC smoke run, `msa-tools.def` can be built as a Singularity image
with `--fakeroot`. Pass the resulting SIF as `--msa_extract_container`; the
pipeline uses this image for both MAF reference setup and regional extraction.
