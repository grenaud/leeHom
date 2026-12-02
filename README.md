# leeHom: Bayesian reconstruction of ancient DNA fragments

[![GitHub release](https://img.shields.io/github/v/release/grenaud/leeHom)](https://github.com/grenaud/leeHom/releases/latest)
[![install with bioconda](https://img.shields.io/conda/vn/bioconda/leehom.svg?label=bioconda&color=brightgreen)](https://bioconda.github.io/recipes/leehom/README.html)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/leehom.svg?label=bioconda%20downloads)](https://anaconda.org/bioconda/leehom)
[![Ubuntu PPA](https://img.shields.io/badge/Ubuntu%20PPA-grenaud%2Fleehom-E95420.svg?logo=ubuntu&logoColor=white)](https://launchpad.net/~grenaud/+archive/ubuntu/leehom)
[![nf-core module](https://img.shields.io/badge/nf--core-module-24B064.svg)](https://nf-co.re/modules/leehom)
[![License](https://img.shields.io/github/license/grenaud/leeHom)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1093%2Fnar%2Fgku699-blue.svg)](https://doi.org/10.1093/nar/gku699)

QUESTIONS: gabriel [dot] reno [ at sign ] gmail.com

## About
leeHom trims adapters and merges overlapping paired-end reads with a single, fully Bayesian model: for every possible fragment length it computes the likelihood of the adapter, of the overlap between the mates (taking the quality score of every base into account) and of the length itself, and it reconstructs the fragment, and the quality of each base, from that posterior. We believe it is the most mathematically accurate way to do it, and the numbers agree: in the benchmark of seven trimming and merging tools by [Lien et al. (2023)](https://doi.org/10.3389/fbinf.2023.1260486), leeHom's merging "outperforms the other approaches", correctly merges nearly all overlapping pairs even at high sequencing error rates, introduces few false merges and computes the most statistically correct Phred scores for the merged bases. It is particularly useful for ancient DNA and for other short fragments such as cell-free DNA.

The one aspect in which that study ranked leeHom behind was run time. This version computes exactly the same likelihoods, bit for bit, but it is vectorized (AVX2), multi-threaded (with the output in the order of the input) and reads and writes BAM through htslib, so it is faster, up to 6.5 times in our tests (see [Running faster](#running-faster)).

## How to cite

If you use leeHom in your work, please cite:

> Renaud G, Stenzel U, Kelso J. leeHom: adaptor trimming and merging for Illumina sequencing reads. *Nucleic Acids Research* 2014;42(18):e141. [doi:10.1093/nar/gku699](https://doi.org/10.1093/nar/gku699)

BibTeX:

```bibtex
@article{Renaud2014leeHom,
  author    = {Renaud, Gabriel and Stenzel, Udo and Kelso, Janet},
  title     = {{{leeHom}: adaptor trimming and merging for {Illumina} sequencing reads}},
  journal   = {Nucleic Acids Research},
  year      = {2014},
  volume    = {42},
  number    = {18},
  pages     = {e141},
  publisher = {Oxford University Press},
  doi       = {10.1093/nar/gku699},
  url       = {https://doi.org/10.1093/nar/gku699}
}
```


## Installing a package

On Ubuntu 24.04 LTS (noble) and 26.04 (resolute), install leeHom from the author's [Launchpad PPA](https://launchpad.net/~grenaud/+archive/ubuntu/leehom):

    sudo add-apt-repository ppa:grenaud/leehom
    sudo apt update
    sudo apt install leehom

On any Linux or macOS system with [Bioconda](https://bioconda.github.io/) set up:

    conda install -c bioconda leehom

To build leeHom from source, continue below.

## Downloading:
Go to https://github.com/grenaud/leeHom and do one of the following:

1. Clone the repository: `git clone --recursive https://github.com/grenaud/leeHom.git`
2. [Download the ZIP archive](https://github.com/grenaud/leeHom/archive/master.zip) and then manually download the submodules

## Installation:
Make sure you have `autoconf` and zlib (`zlib1g-dev`) installed, e.g. `apt-get install autoconf zlib1g-dev` on Ubuntu. The BAM files are read and written with [htslib](https://github.com/samtools/htslib), which is built from the submodule.

1. Build the submodules and main code by typing :
   
    make
   
To use an htslib that is already installed, type `make HTSLIBINC=/path/to/include-parent HTSLIBLIB=/path/to/lib`. `make test` runs the tests.

## Running the program:
To launch the program simply type:
```
src/leeHom
```




## Running faster
- `-t [threads]` uses several cores. The output is the same, and in the same order as the input, whatever the number of threads (use `--seed` to also fix the random choice between equally good bases).
- `--quick` makes the most expensive step faster, at the price of a very small loss in sensitivity. leeHom compares every possible position of the adapter, and for each one it adds the log likelihood of every pair of overlapping bases. With `--quick`, once a position has compared its first `--quickbases` bases (default 12) it is only computed in full if the likelihood reached so far is clearly better than what random sequences would give. Otherwise the remaining terms are added as their expected value under random sequences (3/4 mismatches, 1/4 matches), so the number of terms of the likelihood is unchanged. `--quickfraction [0-1]` sets how far between the likelihood of random sequences (0) and of a perfect overlap (1) a position must be at that point (default 0.4).
  `--quick` only speeds up the likelihood computation, and the gain is modest: on simulated 75 bp reads (1M pairs, one thread, output not compressed) the defaults are 5 to 7% faster, `--quickbases 12 --quickfraction 0.5` about 10% faster (about 0.1% of the merged pairs are kept as pairs instead), and the most aggressive settings (about 25%) lose over 10% of the merges. A `--quickfraction` of 0, the literal "below what random sequences give" rule, is slower than not using `--quick`. Larger `--quickbases` or smaller `--quickfraction` are more cautious and give less speedup.
- Compared with the previous version (default settings, no `--quick`, 1M simulated read pairs for fastq and 300k pairs for BAM, a 4-core machine), the run time (s) is:

  | input | threads | previous | this version | this version, `--gzlevel 1` |
  |---|---|---|---|---|
  | simulated ancient DNA, fastq | 1 / 2 / 4 | 56 / 30 / 25 | 31 / 16 / 8.8 | 18 / 9.2 / 5.4 |
  | simulated cell-free DNA, fastq | 1 / 2 / 4 | 55 / 48 / 49 | 56 / 28 / 16 | 20 / 11 / 6.1 |
  | ancient DNA test data, BAM | 1 / 2 / 4 | 41 / 15 / 11 | 6.3 / 3.5 / 3.4 | |

  The merge/trim/keep decisions are identical. With fastq output the time is dominated by compressing the output, hence `--gzlevel` below. When two mates disagree at a base with equal quality leeHom picks one at random: this choice is now seeded per read so it does not depend on the number of threads, set `LEEHOM_LEGACY_RNG=1` to get the exact choices of the previous version at `-t 1`.
- `--gzlevel [0-9]` sets the compression level of the output (fastq or BAM). When most reads are written compressed, compression is often more than half of the CPU time: `--gzlevel 1` is much faster than the default (6 for fastq) for files about 20% bigger.

## Fastq input, BAM output
With fastq input, `-o [file]` (or `-u` for an uncompressed BAM on standard output, good for a pipe) writes an unaligned BAM instead of the fastq files, with the mates of a pair consecutive (flags 77 and 141) and single reads with flag 4. It cannot be combined with `-fqo`/`-fqt`. The reads are the same as in the fastq output and in the same order as the input. `--phred64` is supported. Example:
```
src/leeHom --ancientdna -fq1 reads_1.fq.gz -fq2 reads_2.fq.gz -t 4 -u | samtools sort -o sorted.bam -
```
- **QC failed**: a read whose Illumina (Casava >= 1.8) header is flagged as filtered (`@name 1:Y:0:ACGT`) gets the QC failed flag (0x200) in the BAM. The same flag is also set by leeHom for chimeras, missing adapters and merged reads shorter than 5 bases. A merged read is QC failed if both mates were (as for BAM input).
- **`--keepOrig`** works with fastq input: for every merged read (name suffixed with `_M`) the two original reads are written after it with the duplicate flag (0x400), and for single reads the original is written after a trimmed read (also suffixed `_M`). Reads that were not changed are written as is, without suffix. The originals keep the QC failed flag of the input.

## Interpreting the output using the fastq mode
If the input is fastq, the output will also be fastq. Normally you will get different files. Here is a table explaining their meaning/content. The **[PREFIX]** is the output prefix specified using -fqo.


### Single-end mode:

| File suffix                 | Meaning                                                                                                                                                                                                                |
|-----------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **[PREFIX].fq.gz**            | Sequences that were either trimmed or untrimmed confidently by leeHom                      |
| **[PREFIX].fail.fq.gz**       | Sequences where the most likely original sequence length was **not** several fold more likely than the second most likely sequence length. The most likely sequence length is are nonetheless found in the file.                      |


### Paired-end mode:

| File suffix                 | Meaning                                                                                                                                                                                                                |
|-----------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **[PREFIX].fq.gz**            | Sequences that were trimmed and merged confidently by leeHom                      |
| **[PREFIX]_r1.fq.gz**         | Forward reads that were neither trimmed nor merged confidently by leeHom                      |
| **[PREFIX]_r2.fq.gz**         | Reverse reads that were neither trimmed nor merged confidently by leeHom                      |
| **[PREFIX].fail.fq.gz**       | Sequences that were trimmed and merged by leeHom and where the most likely original sequence length was **not** several fold more likely than the second most likely sequence length                      |
| **[PREFIX]_r1.fail.fq.gz**    | Forward reads that were neither trimmed nor merged by leeHom and where the most likely original sequence length was **not** several fold more likely than the second most likely sequence length                      |
| **[PREFIX]_r2.fail.fq.gz**    | Reverse reads that were neither trimmed nor merged by leeHom and where the most likely original sequence length was **not** several fold more likely than the second most likely sequence length                      |





## Interpreting the log messages
By default, leehom prints a log messsage to stderr. leehom counts 2 paired-end reads or one single-end read as one cluster. This is how to interpret the log:

| Field                       | Meaning                                                                                                                                                                                                                |
|-----------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **Total**                   | Total number of clusters analyzed by leehom                                                                                                                                                                            |
| **Merged (trimming)**       | Number of clusters where the adapter was found and, for paired-end reads, a likely overlap between the forward and reverse reads was found                                                                             |
| **Merged (overlap)**        | When using a prior or `--ancientdna` and paired-end data, the number of clusters where an likely overlap between the ends of paired-end reads was found and reads were merged as a single molecule                     |
| **Kept PE/SR**              | Cluster where no sufficient evidence for merging paired-end or trimming single-end reads was found                                                                                                                     |
| **Trimmed SR**              | When using single-end reads, the number of reads where a match to the adapter was found                                                                                                                                |
| **Adapter dimers/chimeras** | Number of cluster where a chimeric sequence (two adapters merged together without insert) was found and were flagged as QC failed                                                                                      |
| **Failed Key**              | If the user provides a key (sequences must start with this sequences is it was part of the adapter and not covered by the sequencing primer) the number of clusters where the key was not found will be reported here. |


## How / When to set a prior?
If you have previous data and have a representative sample of reasonable size for your library, using a prior will give you the best reconstruction possible. leehom models the distribution as a log-normal one. To infer the parametes of the log-normal distribution, you can use src/approxDist.R to get the parameters and use those as prior in leehom. To create this data from aligned modern DNA or (preferably aligned) pre-trimmed ancient, you can launch the following command on the BAM file:

```bash
samtools view aligned.bam | gawk 'and($2,5)==0 { print length($10) }; and($2,2)==2 && $9>0 { print $9 }' | gzip  > sizedata.dat.gz
```

(We recommend the use of this command with BWA especially as it uses the properly paired flag).

Given that the resulting file has one molecule length per line. You can use the following R script to get the maximum likelihood parameters for the log-normal distribution:

```
src/approxDist.R testData/sizedata.dat.gz
Loading required package: survival
Loading required package: splines
     meanlog         sdlog
  5.1444983185   0.2885764766
 (0.0009125589) (0.0006452766)
```

The first number (`5.1444983185`) represents the "Location" for log-normal distribution whereas the second number (`0.2885764766`) represents the "Scale".
Those parameters can now be used in leehom as `--loc 5.1444983185 --scale 0.2885764766`.

If you have no previous data, you can launch leehom using a uniform prior (default parameters). If you have modern DNA with relatively long insert sizes, you can use leehom as is. If you have ancient DNA and/or suspect that molecules are short, use the `--ancientdna` which will merge reads that share only a partial overlap if they have sufficient probabilistic support.


## What if the adapters are stored in fasta files?
You can use a file descriptor for each. For example if they are stored as FASTA:

```bash
src/leeHom -f `cat /mydata/forward.fa | tail -n+2 | tr -d "\n"` -s `cat /mydata/reverse.fa | tail -n+2 | tr -d "\n"`
```

## How do I get the sequence of the adapters?
Contact your sequencing center or core and ask them to send you the sequence of the sequencing adapters. They should be known in advance since, currently, leehom cannot infer the sequence but uses this information as a prior.

## Does my BAM file have to be in a specific order?
For single-end, no. For paired-end, mate have to be consecutive in the file (i.e. `First mate 1`, `second mate 1`, `First mate 2`, `second mate 2`, _etc.._ ). This can be done by either using raw data from the sequencer or sorting by name.

## Does my BAM file have to be unmapped?
BAM files can also be used to store unmapped reads. leeHom should be used prior to mapping since reads will map to a more accurate location if the adapters have been removed and overlapping stretches have been merged.


## What do the `FF` tags in the BAM file mean?
Here is a table with the meaning for each FF flag:

| FF            |                     Meaning                        |
|-------------- |----------------------------------------------------|
| 1             | single-end reads trimmed                           |
| 2             | paired-end merged overlapping portions             |
| 3             | paired-end trimmed and merged overlapping portions |


## Test data:

A small test set of 50,000 ancient DNA sequences from the Altai Neandertal can be found here: `testData/rawAncientDNA.bam`

To launch the reconstruction program for this test data set, use the following command:
```bash
src/leeHom -f AGATCGGAAGAGCACACGTCTGAACTCCAG -s GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG --ancientdna -o testData/reconsAncientDNA.bam testData/rawAncientDNA.bam
```

The reconstructed ancient DNA fragments will be in `testData/reconsAncientDNA.bam`

For fastq data:
```bash
src/leeHom -f AGATCGGAAGAGCACACGTCTGAACTCCAG -s GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG --ancientdna -fq1 testData/rawAncientDNA.f1.gz -fq2 testData/rawAncientDNA.f2.gz -fqo testData/outfq
```

The output files will have the `testData/outfq*` prefix.

Alternatively, you can specify the names of all 6 files:

```bash
src/leeHom -f AGATCGGAAGAGCACACGTCTGAACTCCAG -s GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG --ancientdna -fq1 testData/rawAncientDNA.f1.gz -fq2 testData/rawAncientDNA.f2.gz -fqose testData/outfq.fq.gz -fqosef testData/outfq.fail.fq.gz -fqope1 testData/outfq_r1.fq.gz -fqope1f testData/outfq_r1.fail.fq.gz -fqope2 testData/outfq_r2.fq.gz -fqope2f testData/outfq_r2.fail.fq.gz
```


