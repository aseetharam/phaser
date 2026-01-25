# I/O Module

Input/output utilities for various file formats.

## VCF Reading

Functions for loading and parsing VCF files.

- `load_vcf(path, region=None, samples=None)` - Load VCF file
- `VCFReader` - Streaming VCF reader class

## Population Files

Functions for parsing population assignment files.

- `load_populations(path)` - Load population file
- `PopulationInfo` - Population information container

## Expression Data

Functions for loading expression matrices.

- `load_expression_matrix(path, sample_metadata=None)` - Load expression matrix
- `parse_sample_metadata(path)` - Parse sample metadata
- `load_salmon_quant(path)` - Load Salmon quantification
- `load_kallisto_abundance(path)` - Load Kallisto abundance
