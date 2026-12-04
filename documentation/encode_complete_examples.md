# ENCODE End-to-End Examples

Plain English: this guide shows how to download the ENCODE RBFOX2 eCLIP BAMs,
prepare rMATS annotations, unpack the bundled background-control archives, and
run `plot_map` for skipped exons (SE), alternative 3' splice sites (A3SS),
alternative 5' splice sites (A5SS), and retained introns (RI).

All commands below assume you are running from the repository root.

## Prerequisites

Use the project conda environment:

```bash
conda activate rbp-maps
```

Make sure the external toolchain is on `PATH`:

```bash
samtools --version
bedtools --version
bedGraphToBigWig 2>/dev/null || true
```

## Directory layout for this walkthrough

```bash
mkdir -p documentation/encode_example/{downloads,annotations,backgrounds,generated_signal,workdir,outputs}
```

These ENCODE files are all `hg19`, so we must use an `hg19` chromosome sizes
file when generating bedGraphs and bigWigs:

- `ENCFF994WPX` assembly: `hg19`
- `ENCFF590UCY` assembly: `hg19`
- `ENCFF602CHO` assembly: `hg19`

We will use the bundled `hg19` chromosome sizes file already present in this
repository:

```bash
GENOME_SIZES="examples/data/hg19.chrom.sizes"
WORKDIR="documentation/encode_example"
```

Plain English: if you use the GRCh38 chromosome sizes file with these `hg19`
BAMs, `bedGraphToBigWig` will fail because the generated bedGraph coordinates
can exceed GRCh38 chromosome lengths.

## Download the ENCODE BAMs

```bash
curl -L "https://www.encodeproject.org/files/ENCFF994WPX/@@download/ENCFF994WPX.bam" \
  -o "$WORKDIR/downloads/ENCFF994WPX.bam"

curl -L "https://www.encodeproject.org/files/ENCFF590UCY/@@download/ENCFF590UCY.bam" \
  -o "$WORKDIR/downloads/ENCFF590UCY.bam"
```

Plain English: `ENCFF994WPX.bam` is the IP BAM and `ENCFF590UCY.bam` is the
matched input BAM. The examples below let `plot_map` auto-generate
strand-specific bigWigs from these BAMs.

## If you already generated broken bedGraphs with GRCh38 sizes

Remove the stale intermediates before retrying with the corrected `hg19`
chromosome sizes file:

```bash
rm -f "$WORKDIR/generated_signal"/ENCFF994WPX.norm.{pos,neg}.bw
rm -f "$WORKDIR/generated_signal"/ENCFF590UCY.norm.{pos,neg}.bw
rm -f "$WORKDIR/workdir"/ENCFF994WPX.norm.{pos,neg}.bg
rm -f "$WORKDIR/workdir"/ENCFF590UCY.norm.{pos,neg}.bg
```

## Unpack the bundled background controls

The SE, A3SS, and A5SS background controls are shipped in the repository as
tarballs. They are tab-separated annotations, so they should be passed to
`plot_map` with `--annotation_type tab`. That matches the `self.source ==
'tab'` code path in [maps/density/Feature.py](/Users/brianyee/Documents/work/01_active/rbp-maps/maps/density/Feature.py).

```bash
mkdir -p "$WORKDIR/backgrounds"/{se,a3ss,a5ss}

tar -xzf examples/se-background-controls.tar.gz -C "$WORKDIR/backgrounds/se"
tar -xzf examples/a3ss-background-controls.tar.gz -C "$WORKDIR/backgrounds/a3ss"
tar -xzf examples/a5ss-background-controls.tar.gz -C "$WORKDIR/backgrounds/a5ss"
```

Resolve the specific background files we will use:

```bash
SE_BG=$(find "$WORKDIR/backgrounds/se" -type f -name 'HepG2_native_cassette_exons_avg' | head -n 1)
A3SS_BG=$(find "$WORKDIR/backgrounds/a3ss" -type f -name 'HepG2-all-native-a3ss-events' | head -n 1)
A5SS_BG=$(find "$WORKDIR/backgrounds/a5ss" -type f -name 'HepG2-all-native-a5ss-events' | head -n 1)
```

## Download and prepare the SE rMATS file

The ENCODE SE rMATS bundle must be unpacked first:

```bash
curl -L "https://www.encodeproject.org/files/ENCFF602CHO/@@download/ENCFF602CHO.tar.gz" \
  -o "$WORKDIR/downloads/ENCFF602CHO.tar.gz"

mkdir -p "$WORKDIR/annotations/se_bundle"
tar -xzf "$WORKDIR/downloads/ENCFF602CHO.tar.gz" -C "$WORKDIR/annotations/se_bundle"
```

Locate the SE `JunctionCountOnly` file inside the extracted tarball:

```bash
SE_RMATS=$(find "$WORKDIR/annotations/se_bundle" -type f -name '*SE*.MATS.JunctionCountOnly*.txt' | head -n 1)
echo "$SE_RMATS"
```

First, keep only statistically significant SE events:

- `FDR < 0.1`
- `abs(IncLevelDifference) > 0.05`

Then split the filtered rMATS SE file into positive and negative event sets
using `IncLevelDifference`:

```bash
awk 'BEGIN{FS=OFS="\t"} NR==1 || (($20 + 0) < 0.1 && (($23 + 0) > 0.05 || ($23 + 0) < -0.05)) {print}' "$SE_RMATS" \
  > "$WORKDIR/annotations/se.significant.txt"

awk 'BEGIN{FS=OFS="\t"} NR==1 || $23 > 0 {print}' "$WORKDIR/annotations/se.significant.txt" \
  > "$WORKDIR/annotations/se.positive_included_upon_kd.txt"

awk 'BEGIN{FS=OFS="\t"} NR==1 || $23 < 0 {print}' "$WORKDIR/annotations/se.significant.txt" \
  > "$WORKDIR/annotations/se.negative_excluded_upon_kd.txt"
```

Plain English: positive events are more included upon knockdown, while negative
events are more excluded upon knockdown.

Remove redundant overlapping SE annotations with
`preprocessing_scripts/subset_rmats_junctioncountonly.py`:

```bash
subset_jxc \
  -i "$WORKDIR/annotations/se.positive_included_upon_kd.txt" \
  -o "$WORKDIR/annotations/se.positive_included_upon_kd.nr.txt" \
  -e se

subset_jxc \
  -i "$WORKDIR/annotations/se.negative_excluded_upon_kd.txt" \
  -o "$WORKDIR/annotations/se.negative_excluded_upon_kd.nr.txt" \
  -e se
```

## SE map example

This is the concrete SE command corresponding to the workflow above:

```bash
plot_map \
  --ip "$WORKDIR/downloads/ENCFF994WPX.bam" \
  --input "$WORKDIR/downloads/ENCFF590UCY.bam" \
  --genome "$GENOME_SIZES" \
  --make_bigwig_files_direction r \
  --generated_signal_dir "$WORKDIR/generated_signal" \
  --make_bigwig_files_workdir "$WORKDIR/workdir" \
  --output "$WORKDIR/outputs/ENCFF994WPX_SE.svg" \
  --event se \
  --annotations \
    "$WORKDIR/annotations/se.positive_included_upon_kd.nr.txt" \
    "$WORKDIR/annotations/se.negative_excluded_upon_kd.nr.txt" \
    "$SE_BG" \
  --annotation_type rmats rmats tab \
  --testnums 0 1 \
  --bgnum 2 \
  --normalization_level 1 \
  --sigtest permutation
```

## A3SS map example

Use the checked-in RBFOX2 A3SS annotations together with the unpacked A3SS
background controls:

```bash
plot_map \
  --ip "$WORKDIR/downloads/ENCFF994WPX.bam" \
  --input "$WORKDIR/downloads/ENCFF590UCY.bam" \
  --genome "$GENOME_SIZES" \
  --make_bigwig_files_direction r \
  --generated_signal_dir "$WORKDIR/generated_signal" \
  --make_bigwig_files_workdir "$WORKDIR/workdir" \
  --output "$WORKDIR/outputs/ENCFF994WPX_A3SS.svg" \
  --event a3ss \
  --annotations \
    examples/splicing_data/a3ss_splice_data/RBFOX2-BGHLV26-HepG2.set26.A3SSlonger-isoform-included-upon-knockdown \
    examples/splicing_data/a3ss_splice_data/RBFOX2-BGHLV26-HepG2.set26.A3SSshorter-isoform-included-upon-knockdown \
    "$A3SS_BG" \
  --annotation_type rmats rmats tab \
  --testnums 0 1 \
  --bgnum 2 \
  --normalization_level 1 \
  --sigtest permutation
```

## A5SS map example

Use the checked-in RBFOX2 A5SS annotations together with the unpacked A5SS
background controls:

```bash
plot_map \
  --ip "$WORKDIR/downloads/ENCFF994WPX.bam" \
  --input "$WORKDIR/downloads/ENCFF590UCY.bam" \
  --genome "$GENOME_SIZES" \
  --make_bigwig_files_direction r \
  --generated_signal_dir "$WORKDIR/generated_signal" \
  --make_bigwig_files_workdir "$WORKDIR/workdir" \
  --output "$WORKDIR/outputs/ENCFF994WPX_A5SS.svg" \
  --event a5ss \
  --annotations \
    examples/splicing_data/a5ss_splice_data/RBFOX2-BGHLV26-HepG2.set26.A5SSlonger-isoform-included-upon-knockdown \
    examples/splicing_data/a5ss_splice_data/RBFOX2-BGHLV26-HepG2.set26.A5SSshorter-isoform-included-upon-knockdown \
    "$A5SS_BG" \
  --annotation_type rmats rmats tab \
  --testnums 0 1 \
  --bgnum 2 \
  --normalization_level 1 \
  --sigtest permutation
```

## RI map example

The repository does not currently ship an `examples/ri-background-controls.tar.gz`
archive analogous to the SE, A3SS, and A5SS cases, so the RI example below uses
the checked-in positive and negative rMATS-style RI annotation files only.

```bash
plot_map \
  --ip "$WORKDIR/downloads/ENCFF994WPX.bam" \
  --input "$WORKDIR/downloads/ENCFF590UCY.bam" \
  --genome "$GENOME_SIZES" \
  --make_bigwig_files_direction r \
  --generated_signal_dir "$WORKDIR/generated_signal" \
  --make_bigwig_files_workdir "$WORKDIR/workdir" \
  --output "$WORKDIR/outputs/ENCFF994WPX_RI.svg" \
  --event ri \
  --annotations \
    examples/ri/inputs/RBFOX2-BGHLV26-HepG2.set26-included-upon-knockdown \
    examples/ri/inputs/RBFOX2-BGHLV26-HepG2.set26-excluded-upon-knockdown \
  --annotation_type rmats rmats \
  --testnums 0 1 \
  --normalization_level 1 \
  --sigtest permutation
```

## Notes

- `--make_bigwig_files_direction r` is the expected choice for typical eCLIP
  libraries, where read strandedness is reversed relative to the transcribed
  feature.
- The SE background example above matches the shape of your target command:
  `rmats`, `rmats`, then `tab` for the background file.
- If you want `plot_map` to remove redundant rMATS rows automatically at run
  time, you can replace the precomputed `.nr.txt` inputs with the raw split
  files and add `--auto_subset_rmats`.
