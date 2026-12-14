# BaBa21 Symmetric Longitudinal Developing Baboon Brain Template

## Overview

`tpl-BaBa21Sym` is the symmetric, AC-PC (`space-CACP`) aligned, debiased, and
intensity-normalized longitudinal MRI template of the developing olive baboon
(*Papio anubis*) brain from OpenNeuro dataset `ds005424` v1.0.1 (Le Troter et al.,
2025; `https://doi.org/10.18112/openneuro.ds005424.v1.0.1`).

Built from **21 longitudinal baboon subjects** imaged across **4 developmental
sessions** spanning infancy to adolescence (mean ages 29, 276, 745, and 1712 days;
approximately 1, 9, 24.5, and 56.2 months), the template provides co-registered
0.4 mm isotropic T1-weighted and T2-weighted volumes together with brain, CSF, GM,
and WM probability maps and binary brain masks.

## Cohorts and Coordinate Grid

All four cohorts share an identical RAS+ 0.4 mm isotropic AC-PC coordinate grid:
`shape = [335, 335, 335]`, `zooms = [0.4, 0.4, 0.4]` mm, `origin = [-67.0, -77.8, -67.6]` mm.

| Cohort | Upstream Session | Mean Age |
|---|---|---|
| `cohort-1` | `ses-0` | 29 days (0.95 months) |
| `cohort-2` | `ses-1` | 276 days (9.07 months) |
| `cohort-3` | `ses-2` | 745 days (24.48 months) |
| `cohort-4` | `ses-3` | 1712 days (56.25 months) |

## Included Files per Cohort

- `T1w.nii.gz` and `T2w.nii.gz`: Symmetric CACP average T1w and T2w templates, stored
  as scaled `int16` with `scl_inter = 0.0` (preserving exact `0.0` background despite
  small upstream negative spline-ringing values; relative error `<= 1.5e-5`).
- `label-brain_probseg.nii.gz`: Continuous `[0, 1]` symmetric brain probability map
  (upstream `label-BM_desc-thr0p2_padded_symmetric_mask.nii.gz`, stored as `float32`).
- `desc-brain_mask.nii.gz`: Binary brain mask (`uint8`, unscaled), derived
  deterministically as `label-brain_probseg >= 0.5` for NiPreps / `fMRIPrep`
  compatibility.
- `label-CSF_probseg.nii.gz`, `label-GM_probseg.nii.gz`, `label-WM_probseg.nii.gz`:
  Continuous `[0, 1]` `float32` tissue probability maps.

Note: Upstream `ds005424` also contains native sharpened variants, uncropped
asymmetric variants, 4D between-session interpolated volumes (`ses-0_to_ses-1`,
`ses-1_to_ses-2`, `ses-2_to_ses-3`), and the adult baboon template `Haiko89` (staged
separately as `tpl-Haiko89Sym`). All results are reproducible via the BABACOOL
pipeline (`https://github.com/arnaudletroter/BABACOOL`).

## License and Citation

Released into the public domain under Creative Commons Zero v1.0 Universal (`CC0-1.0`),
per `dataset_description.json` in OpenNeuro `ds005424` v1.0.1.

Please cite:

- Le Troter A, Meunier D, Bryant K, Sein J, Bouziane S, Meguerditchian A (2025).
  *BaBa21.* OpenNeuro Dataset. https://doi.org/10.18112/openneuro.ds005424.v1.0.1
- BABACOOL Pipeline: https://github.com/arnaudletroter/BABACOOL
