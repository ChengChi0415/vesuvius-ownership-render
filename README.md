# Nearest-face ownership for TIFXYZ normal-band rendering

A deterministic CPU reference implementation and paired CT experiment for [ScrollPrize/villa #1150](https://github.com/ScrollPrize/villa/issues/1150), motivated by overlapping normal bands on papyrus sheets.

The renderer samples the same CT voxels as its baseline. It computes exact point-to-triangle distances and excludes a sample if a nonlocal face is more than 7.91 µm closer than the intended local surface. The output preserves the original intensity stack and a separate ownership mask.

## Results

At a comparable physical depth of approximately 150 µm:

| Scan and crop | Excluded samples | Multi-peak rays, before → retained |
| --- | ---: | ---: |
| 7.91 µm, A (160×160×19) | 1.72% | 25.10% → 24.30% |
| 7.91 µm, B (160×160×19) | 1.88% | 16.26% → 15.99% |
| 2.399 µm, A (32×32×62) | 1.73% | 46.88% → 45.80% |
| 2.399 µm, B (32×32×62) | 1.93% | 40.72% → 40.33% |

The geometry-selected control is unchanged in both scans. All zero-offset samples are retained. Wider depth windows show stronger changes. See [the review report](review/REVIEW.md) and the [160×160 occupancy comparison](review/dense_results/occupancy_review.png).

## Reproduce

Python 3.11+, NumPy, SciPy, Pillow and Matplotlib. The inputs are downloaded from the public Vesuvius Challenge data catalog; allow approximately 1 GB disk for bounded CT chunks and outputs.

```sh
python -m pip install numpy scipy matplotlib pillow
python deliverables/download_mesh.py
python deliverables/ownership_render.py --mesh data/mesh --cache data/ct --out deliverables --radius 54 --subdiv 4
python deliverables/ownership_render.py --mesh data/mesh --cache data/ct --out review_control --center-rc 272 115 --radius 18 --subdiv 4
python deliverables/ownership_render.py --mesh data/mesh --cache data/ct --out review_dense --center-rc 205 187 --center-rc 205 421 --center-rc 272 115 --radius 9 --subdiv 20
python review/readability_ab.py --control
python review/readability_ab.py --dense --out review/dense_results
python review/run_2399.py
python review/verify_gate_2399.py
cd deliverables
python -m unittest -v test_ownership
python verify_real.py --mesh ../data/mesh --evidence .
```

Input and output metrics are recorded in report JSONs. A follow-up would compare the same PHerc1203 crop reported by robertlangdonn and evaluate standard-depth renders with a fixed ink model and independent labels.

## Attribution

Original issue and experimental direction: koreanjys, bruniss and robertlangdonn in [#1150](https://github.com/ScrollPrize/villa/issues/1150). The occupancy metric is adapted from [vesuvius-readability-gate](https://github.com/robertlangdonn/vesuvius-readability-gate). The source and experiments were implemented and tested with AI assistance. [Data attribution and terms](DATA_LICENSE.md).
