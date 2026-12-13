# Metro map

The pipeline overview metro map is generated from `assets/metro_map.mmd` using
[nf-metro](https://github.com/seqeralabs/nf-metro) (`>=3.3.0`, provided by `pixi.toml`).
If you add or rename pipeline steps, update the `.mmd` source and regenerate the images:

```bash
pixi install

# Static SVG + PNG (-o repeats to write both from the same layout run)
pixi run nf-metro render assets/metro_map.mmd \
  -o docs/images/smallvariants_metro_map.svg \
  -o docs/images/smallvariants_metro_map.png --raster-width 2265 \
  --mode light --validate --strict --logo assets/CMGG_logo.png

# Animated SVG (embedded in README)
pixi run nf-metro render assets/metro_map.mmd \
  -o docs/images/smallvariants_metro_map_animated.svg \
  --mode light --animate --validate --strict --logo assets/CMGG_logo.png

# Ensure trailing newlines on SVGs (required by pre-commit)
for f in docs/images/smallvariants_metro_map.svg \
         docs/images/smallvariants_metro_map_animated.svg; do
  sed -i '' -e '$a\' "$f"
done
```

## Platform note

The trailing-newline `sed` command above uses BSD/macOS syntax (`sed -i ''`).
On GNU/Linux, drop the empty string argument:

```bash
sed -i -e '$a\' "$f"
```

## Deliberate simplifications

To keep the diagram readable while remaining faithful to `workflows/smallvariants.nf`:

- Per-family interval generation (`BCFtools query` -> `MERGE_BEDS` -> `BEDtools split`) is grouped into a single `Family BEDs` station.
- `Somalier` groups `SOMALIER_EXTRACT` and `SOMALIER_RELATE`; `UPDio` includes the optional `BCFtools view` region filter; `RTG vcfeval` includes `RTG rocplot` and omits a separate truth-set input icon to avoid crossing downstream tracks.
- `MultiQC` is placed in `Downstream & Reporting` rather than drawing separate dashed QC edges across all six sections.
