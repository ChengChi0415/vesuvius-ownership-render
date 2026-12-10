# Issue #1150 — paired nearest-face ownership render review

Scope: paired geometry and CT-intensity experiments; native renderer integration and ink benchmark are follow-up work.

## Question and prior work

[ScrollPrize/villa #1150](https://github.com/ScrollPrize/villa/issues/1150) reports normal-band overlap on PHerc.1667 w013. The original reporter koreanjys measured collisions and projection spacing; bruniss requested real rendering and a downstream test. [robertlangdonn's comment](https://github.com/ScrollPrize/villa/issues/1150#issuecomment-5333171428) proposed identical-crop A/B with multi-peak, occupancy and ink metrics. His public [readability gate](https://github.com/robertlangdonn/vesuvius-readability-gate/tree/6d345ff88e76737a8e648d31da6581e7a7e517df) defines a robust normalized through-depth brightness measure (MIT). The exact PHerc1203 crop in his comment is not identified: this is an **independent** experiment on the two reported PHerc1667 w013 collision sites, not a reproduction of his PHerc1203 numbers.

## Locked A/B comparison

- The same sampled CT voxel centers, intensities, mesh, UV grid, window, and normal construction enter both methods. The only change is whether a sample more than 7.91 µm closer to a spatially nonlocal triangle is excluded. Distances use an exact nearest-face calculation with a certified candidate bound. 512 exhaustive real queries and synthetic cases agreed.
- Real PHerc1667 native 7.91 µm CT, w013 mesh, centers in row/column (205,187), (205,421), and geometry-selected clean control (272,115); the first two were nominated as collision locations by the issue author rather than chosen by looking at CT. Each covers the same 8x8 mesh-cell region (~1.26 mm), with 160x160 UV samples at native-pixel-equivalent pitch (dense) or 32x32 (coarse). Normal depth 19 samples ~=150.3 µm of support; this approximates the 62×2.4 µm window but has lower depth resolution. The 37-sample (~293 µm) window is an explicit stress test, **not** canonical ink input.
- The published gate normalizes each smoothed profile by its own peak. For the primary 7.91 µm test we scale the original 1.5 × 2.4 µm Gaussian smoothing to the same physical width (3.6 µm), and report sensitivity to the original 1.5 sample sigma as well. Our separate multi-peak metric detects local maxima at fixed normalized prominence .15 and counts baseline peaks remaining in retained samples. It is not an exact reproduction of the unpublished multi-peak evaluator.
- **Mask-aware scoring:** rejected CT samples are censored. Report (1) original occupancy; (2) bright retained fraction over fixed window; (3) bright fraction among retained samples and retention ratio; (4) zero-filled illustrative original-gate result, for sensitivity analysis. Peaks are detected on the original profile, then checked against mask; no artificial edge peaks from zero-fill.
- Fail closed: all depth slices and UV rays contain baseline signal; exact shape checked; every zero-offset sample retained. Ink evaluation is a separate experiment.

## Actual results, dense 7.91 µm, ~150 µm window, 25,600 UV rays per crop

| Crop | Rejected samples | Rays affected | Baseline multi-peak → retained original multi-peak | Clean fraction (original → conditional retained) | Median occupancy (original → conditional) |
|---|---:|---:|---:|---:|---:|
| A | 1.721% | 13.336% | 25.102% → 24.301% | 72.781% → 73.762% | 0.368 → 0.368 |
| B | 1.875% | 19.043% | 16.262% → 15.988% | 84.508% → 86.270% | 0.368 → 0.353 |
| Geometry-selected control | 0.000% | 0.000% | 33.832% → 33.832% | 66.324% → 66.324% | 0.421 → 0.421 |

The accepted sample population is >98% of the original in both collision patches. The baseline strongest normalized-intensity peak is excluded in 3.63% and 2.54% of rays. All 76,800 center samples are retained. No change whatsoever on the selected no-overlap control. Note that this control still has 33.8% multi-peak rays: multiple intensity peaks alone are not sufficient proof of cross-sheet overlap.

At 32x32 spatial samples and the wider 37-layer stress window, the same method removes 7.75% / 15.56% samples and changes baseline multi-peak fraction 72.17%→64.26% / 59.67%→37.89%, compared with unchanged true clean control 69.82%. The standard-depth measurements above are the primary comparison.

## What reviewers can reproduce

1. For the private bundle containing compact CT/mask excerpts, unzip it and run `python review/readability_ab.py --control` and `python review/readability_ab.py --dense --out review/dense_results`. Python 3.12, numpy, scipy, matplotlib, pillow. No network needed for those compact arrays; the separate source-only review archive regenerates arrays from public data.
2. Recreate the full render from public source: use `deliverables/download_mesh.py`, then `deliverables/ownership_render.py` with `--mesh data/mesh --cache data/ct --out review_dense --center-rc 205 187 --center-rc 205 421 --center-rc 272 115 --radius 9 --subdiv 20` (run the downloader in the appropriate directory / inspect its command arguments). The original `ownership_report.json` and dense report record exact input and CT chunk hashes; all data/figures preserve source attribution under applicable terms. 
3. `python -m unittest -v test_ownership` within deliverables. See the original contribution README and independent checks for proof and limitations.

## What we would like to ask for review

- Exact TIFXYZ/scan ID and UV crop coordinates, depth order/spacing, and evaluator version for the PHerc1203 512x512×62 result, so we can perform a truly matched comparison.
- Does this fail-closed paired sampling and honest coverage accounting match the intended geometry/artifact comparison? The improvement at 7.91 µm standard physical window is modest, and not a claim of better ink. Should the optional mask be integrated into native VC3D before evaluating a fixed ink model on independent registered labels? The next experiment uses a fixed ink model.
- Existing algorithm is deterministic CPU reference, not yet identical to native VC3D point/normal interpolation. Downstream impact is the remaining integration test.

Data: EduceLab-Scrolls / Vesuvius open public CT and TIFXYZ under the original data terms: https://scrollprize.org/data . Prior work credited above. AI-assisted implementation and testing. Code licensing is separate from the original source-data terms.

## Independently rendered 62 native slices on the 2.399 µm scan

After the first review experiment, we downloaded the published **revision-2 2.399 µm** registration of w013 (same 634x1217 TIFXYZ grid) and its corresponding real CT.
Using the same 3 UV locations at 32x32 sampling, the same physical ownership margin (7.91 µm = 3.297 native voxels) and exactly offsets -31..30 at 2.399 µm (148.738 µm), all 62 input planes were nonzero, and all center samples were preserved. Here the published gate smoothing sigma is 1.5 native samples, without resolution adjustment.

| Crop | Rejected samples | Baseline multi-peak → retained original multi-peak | Clean fraction (original → conditional retained) | Median conditional occupancy |
|---|---:|---:|---:|---:|
| A | 1.733% | 46.875% → 45.801% | 81.641% → 81.738% | 0.355 (unchanged) |
| B | 1.933% | 40.723% → 40.332% | 88.770% → 89.941% | 0.339 (baseline 0.355) |
| Geometry-selected control | 0.000% | 60.254% → 60.254% | 64.746% → 64.746% | 0.435 (unchanged) |

The effect at the *same physical window and native depth sampling* is again small; the control's multiple depth peaks are not changed. This is consistent with a local overlap correction, with a small impact at the standard depth. The 2.399 µm data are a different publicly registered scan of w013, not PHerc1203. Independent ink evaluation is the next experiment. Source: `20251217075048-2.399um-0.2m-78keV-masked.zarr` and `20240304141531-on-20251217075048-2.399um-t2.tifxyz` from the public catalog. `review_2399/ownership_report.json` records the hashes.

Additional reproduction: `python review/run_2399.py`, followed by `python review/verify_gate_2399.py`. Download of CT chunks required a retry after a transient HTTP 503; the completed run used the cached checked-size chunks and then completed all crops.
