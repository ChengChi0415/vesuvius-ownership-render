# A bounded, nearest-face ownership renderer for overlapping papyrus layers

**Vesuvius Challenge experimental method:** [villa issue #1150](https://github.com/ScrollPrize/villa/issues/1150), PHerc1667 w013.

## Motivation

When a virtual-unwrapping renderer follows the normal to a surface point,
its sampling band can cross another spatially nearby sheet or distant UV
part of the same mesh. A maximum or mean intensity reducer may then use
samples closer to that other surface. The original issue's author measured
normal-band collisions and performed a two-point comparison; maintainers
asked for actual rendered images and evidence of downstream effects.

This experiment follows up on the original measurements using actual CT intensities. Related prior work:
[koreanjys/tifxyz-overlap-audit](https://github.com/koreanjys/tifxyz-overlap-audit).

## Method

Split every valid TIFXYZ quad into two triangles. Sample a regular
densified UV crop along its bilinear normals, and round each 3D position
to the actual CT voxel center that is read.

For a sample voxel (x), compute the nearest triangle of the whole
published mesh. Use a conservative spatial AABB around the queried region;
if the found distances are smaller than the expansion bound, no omitted
triangle can be closer. A centroid KD tree accelerates distance
calculations: for any unexamined triangle with centroid (c) and maximum
vertex-to-centroid radius (R), its distance from (x) is at least
(\|x-c\|-R). Increase the candidate count until all omitted faces are
provably farther than the nearest examined triangle. Distance to each
examined triangle uses the perpendicular projection when inside and
distance to the three edges otherwise.

For each ray, define local faces within Chebyshev distance 3 in the
original mesh cell coordinates. If the nearest triangle lies outside this
UV neighborhood, compute the exact minimum local-face distance as well.
Exclude a sample only when the nonlocal distance is more than one
CT voxel smaller than the local distance. Ties and small margins are
retained; all center samples must remain retained.

The output keeps the actual CT stack, a separate Boolean rejection mask,
nearest distances, and the owner-aware mean and max projections.
No CT values are inpainted or synthesized. The mask is optional data
for downstream code rather than silently inserting zeros into the stack.

## Actual CT experiment

- Dataset: PHerc1667, [mesh w013](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/segments/20240304141531-w013_20240304141531_flatboi/mesh/20240304141531-on-20231117161658-7.91um.tifxyz/meta.json).
- CT: scan `20231117161658-7.910um-53keV-masked.zarr`, actual native 7.91 µm samples.
- Two 32 × 32 crops centered at the UV coordinates (187,205) and (421,205)
  reported in issue #1150, not random samples of the whole scroll.
- Use the exact same CT points and intensities in both renderers; change
  only which points take part in the reducer.

| Normal half-width | Crop A samples rejected | Crop B samples rejected | Rays where the max changed, A / B |
|---:|---:|---:|---:|
| 6 voxels | 0.263% | 0.173% | 7 / 0 |
| 12 voxels | 3.730% | 6.152% | 70 / 87 |
| 18 voxels | 7.749% | 15.562% | 155 / 169 |
| 24 voxels | 12.899% | 25.337% | 197 / 212 |
| 36 voxels | 23.177% | 43.975% | 303 / 317 |
| 54 voxels | 31.986% | 62.363% | 496 / 501 |

There are 1,024 rays in each crop. Every zero-offset center sample was
retained at all tested widths. The larger widths are a stress test, not a
claim about the default ink model's input.

On the first crop, the strongest changed ray contains a CT intensity
of 255 at offset +8. Its voxel is 2.083 voxels from a nonlocal triangle
in UV cell (row 203, col 416), compared with a local-face distance about
7.919 voxels; the source ray's cell is (203,183). The owned maximum is 105.
On the other crop the strongest removed peak is 255 at +46; the retained
maximum is 93. The local and nonlocal distances differ by 45.457 voxels.
See the real depth profiles in `normal_profiles.png`.

These measurements show that geometrically nonlocal high-intensity samples can dominate a reducer. The next step is independent ink evaluation.
The 12-prominence peak counts in `independent_checks.json` are intensity
statistics only.

## Validation

1. Four unit tests cover point-to-face distances, degeneracy, exact
   accelerated distance vs exhaustive distance, and two parallel sheets
   (including ties and a single-sheet control).
2. 256 fixed-seed voxel positions in each real crop were independently
   compared against **all** candidate triangles. Maximum disagreement
   was zero at the reported precision.
3. A third real geometry control was chosen using only geometric
   separation among 2,000 fixed-seed mesh locations, never using CT
   intensities. At center RC (272,115), *no* points were excluded at
   half-widths 6–36; at ±54, 388 of 111,616 positions were excluded.
   This control is selected for separation and is not a random prevalence
   estimate. No CT sampling was required to verify the zero-change
   condition.

## Reproduce or adapt

Requires Python 3.11+, NumPy, SciPy, Pillow and Matplotlib. The mesh is
about 6.5 MB; the default crops read fewer than 22 raw 128³ chunks
(~42 MiB; chunk hashes are recorded). Use a separate cache directory
for a different CT volume.

```sh
python -m pip install numpy scipy pillow matplotlib
python download_mesh.py
OPENBLAS_NUM_THREADS=2 python ownership_render.py --mesh data/mesh \
  --cache data/ct --out results
python -m unittest -v test_ownership
OPENBLAS_NUM_THREADS=2 python verify_real.py --mesh data/mesh --evidence results
```

The default command reproduces the two published collision crops. Use
`--center-rc 205 187`, `--radius 18`, `--halfwidth 4`,
`--subdiv 4` to test another bounded crop; `--ct-url` can select another
raw uint8 OME-Zarr level-0 volume with 128³ chunks. The independent
verification script is specific to the default experiment.

## Scope and next step

This is an executable CPU reference renderer with a separate occupancy
mask and actual image output, not merely a geometry audit. It is not
integrated into native VC3D yet, and its interpolation/normal construction
is a reference method rather than a native-renderer equivalence test.
The threshold for local UV cells and one-voxel margin are modeling
choices; their sensitivity should be tested. A nearest nonlocal face is
not necessarily a different physical paper sheet (e.g. a mesh fold or
incorrect geometry). The next useful experiment is comparing an
unchanged ink model on ownership-aware vs conventional renders, with
independent, registered labels and no training/evaluation leakage.
The project should review that experiment before treating this masking
as a default pipeline change.

## Attribution and terms

Data used here are from the EduceLab-Scrolls dataset: Parsons, S.,
Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023),
*EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum
Papyri using X-ray CT*, https://doi.org/10.48550/arXiv.2304.02084.
See the [Vesuvius data terms and citation requirements](https://scrollprize.org/data).
The CT/mesh data and derived samples retain applicable source terms,
including CC BY-NC 4.0. Code and experiments were produced with AI
assistance. The present implementation is a CPU reference; native integration is the next step. The original issue reporter and subsequent commenters are
credited for identifying the phenomenon and motivating the evaluation.
