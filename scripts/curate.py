#!/usr/bin/env python3
"""Curate tpl-BaBa21Sym (BaBa21 Longitudinal Developing Baboon Template) for TemplateFlow 2.0.

Downloads or reads cached official BaBa21 symmetric CACP-aligned templates and
tissue probability maps from OpenNeuro ds005424 v1.0.1 (CC0-1.0,
https://doi.org/10.18112/openneuro.ds005424.v1.0.1), verifies SHA-256 checksums,
stores T1w/T2w as scaled int16 with scl_inter = 0.0 (preserving exact 0.0
background), keeps continuous [0, 1] brain/CSF/GM/WM probability maps as float32,
derives binary uint8 desc-brain_mask (>= 0.5) per cohort for NiPreps compatibility,
and writes TemplateFlow 2.0 metadata, sidecars, LICENSE, README.md, and CHANGES.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import tempfile
import urllib.request
from pathlib import Path

import nibabel as nib
import numpy as np

S3_BASE = "https://s3.amazonaws.com/openneuro.org/ds005424"
CC0_10_URL = "https://creativecommons.org/publicdomain/zero/1.0/legalcode.txt"

COHORTS = [
    {
        "cohort": "1",
        "session": "ses-0",
        "days": 29,
        "months": 0.95,
        "name": "1 month (29 days)",
        "files": {
            "T1w": (
                "derivatives/template/sub_BaBa21/ses-0/anat/sub-BaBa21_ses-0_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T1w.nii.gz",
                "7dc4001b392cb4a119b1e27149a5df4e2fc0d4bbb9381fe21adadb157d69ca8d",
            ),
            "T2w": (
                "derivatives/template/sub_BaBa21/ses-0/anat/sub-BaBa21_ses-0_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T2w.nii.gz",
                "048c5003c6b93efa6727f0bacc2d7db3de2c991f499f23b9b657ee5d92d5e009",
            ),
            "brain_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-0/anat/sub-BaBa21_ses-0_space-CACP_label-BM_desc-thr0p2_padded_symmetric_mask.nii.gz",
                "b76a639487d55faf394904541802816fdf6e8a5c87084a8d8ce959718b389cbe",
            ),
            "CSF_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-0/anat/sub-BaBa21_ses-0_space-CACP_label-CSF_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "9fc44c1b706fb0ae5b8874eb1bb6e30aee01e1b73b1e6c5011ca583b835fb7a0",
            ),
            "GM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-0/anat/sub-BaBa21_ses-0_space-CACP_label-GM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "ca265b293962bec3c9a367aa8c29f89bb6eb1ec200aa0e9160362de1b51446b9",
            ),
            "WM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-0/anat/sub-BaBa21_ses-0_space-CACP_label-WM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "d97ec789a5f631e3f9c24d910879267d6ec817524d55647389921a2c188ad7f7",
            ),
        },
    },
    {
        "cohort": "2",
        "session": "ses-1",
        "days": 276,
        "months": 9.07,
        "name": "9 months (276 days)",
        "files": {
            "T1w": (
                "derivatives/template/sub_BaBa21/ses-1/anat/sub-BaBa21_ses-1_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T1w.nii.gz",
                "a4581e80dedb73a5ed3004503233f580f61cd66b2bc134e7887e7b7efc343a50",
            ),
            "T2w": (
                "derivatives/template/sub_BaBa21/ses-1/anat/sub-BaBa21_ses-1_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T2w.nii.gz",
                "f99501cf326c4f836f70742b7f7810226ec74aeeda5baf0dc75edcc0eafdb809",
            ),
            "brain_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-1/anat/sub-BaBa21_ses-1_space-CACP_label-BM_desc-thr0p2_padded_symmetric_mask.nii.gz",
                "1c958374df712be91965427c2f4cbae243fc3f6ac4aab47629fccd5c4fdee6d4",
            ),
            "CSF_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-1/anat/sub-BaBa21_ses-1_space-CACP_label-CSF_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "a3df3f967b1047c4608415a2598646441d8122c4c044e9b7e0728c9e75f0765a",
            ),
            "GM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-1/anat/sub-BaBa21_ses-1_space-CACP_label-GM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "b81aab8ae00a52623e5add3a4e862e6f99103d3077cc947efc6ab8abfa28ae16",
            ),
            "WM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-1/anat/sub-BaBa21_ses-1_space-CACP_label-WM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "7e33760168dd9e7578773f85f51e1a4132dae34b06083dc69e1af54b5a7bec85",
            ),
        },
    },
    {
        "cohort": "3",
        "session": "ses-2",
        "days": 745,
        "months": 24.48,
        "name": "24.5 months (745 days)",
        "files": {
            "T1w": (
                "derivatives/template/sub_BaBa21/ses-2/anat/sub-BaBa21_ses-2_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T1w.nii.gz",
                "a5fa6d181e3bf7a0129028fd83d0293e452193e74ebc525525ed3296daf679de",
            ),
            "T2w": (
                "derivatives/template/sub_BaBa21/ses-2/anat/sub-BaBa21_ses-2_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T2w.nii.gz",
                "be443e0494d7afcc16ecf27dd0fb7459740b1668227b108664b147b8b48e9985",
            ),
            "brain_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-2/anat/sub-BaBa21_ses-2_space-CACP_label-BM_desc-thr0p2_padded_symmetric_mask.nii.gz",
                "ad937ad59da242ae0dc454f0cbe2db120a4b4d29682d49920b0b9cd532704ec6",
            ),
            "CSF_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-2/anat/sub-BaBa21_ses-2_space-CACP_label-CSF_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "441bb83b843d0d70ef39d366eac665000797b797c2459eb4fdb138784d1249a5",
            ),
            "GM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-2/anat/sub-BaBa21_ses-2_space-CACP_label-GM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "de78dc0fccd300aab0f781694f0762d8ab3d8332d6a7993e1ade458114bea05f",
            ),
            "WM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-2/anat/sub-BaBa21_ses-2_space-CACP_label-WM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "b4fea83dc48687812468af62fbe925b9c80294271b4660e6895d688e49344300",
            ),
        },
    },
    {
        "cohort": "4",
        "session": "ses-3",
        "days": 1712,
        "months": 56.25,
        "name": "56.2 months (1712 days)",
        "files": {
            "T1w": (
                "derivatives/template/sub_BaBa21/ses-3/anat/sub-BaBa21_ses-3_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T1w.nii.gz",
                "1142a4539ba0a8b488244932fa213deceb11b76e188a40d703064f9e1ac126ba",
            ),
            "T2w": (
                "derivatives/template/sub_BaBa21/ses-3/anat/sub-BaBa21_ses-3_space-CACP_desc-average_padded_debiased_cropped_norm_symmetric_T2w.nii.gz",
                "32908e67981e3a0acf5b83e3fdf1da3393bfd7a15e2fb4d859c3ff1d892c9121",
            ),
            "brain_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-3/anat/sub-BaBa21_ses-3_space-CACP_label-BM_desc-thr0p2_padded_symmetric_mask.nii.gz",
                "1c8aaa9bf638b9a8ccb59146e175809d4d59816d131f75531eee238970f93a00",
            ),
            "CSF_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-3/anat/sub-BaBa21_ses-3_space-CACP_label-CSF_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "dbff61ffa4408a72f23bc05a196b4d6323fed1056a49ae3d6675e915502a0ea7",
            ),
            "GM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-3/anat/sub-BaBa21_ses-3_space-CACP_label-GM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "9fb8e3f61d797ef48bf8d2ffb35d00a1effda1666b33e1f704d6804f371a0259",
            ),
            "WM_probseg": (
                "derivatives/atlas/sub_BaBa21/ses-3/anat/sub-BaBa21_ses-3_space-CACP_label-WM_desc-thr0p2_padded_symmetric_probseg.nii.gz",
                "8546cf9af4b11827e00faef408ea9b91b46eb6e022c2eaa67e2e681e13d0f439",
            ),
        },
    },
]

README_TEXT = """# BaBa21 Symmetric Longitudinal Developing Baboon Brain Template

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
"""

CHANGES_TEXT = """1.0.0 2026-12-14
  - Initial TemplateFlow 2.0.0 curation of BaBa21 symmetric CACP-aligned developmental
    baboon templates across 4 cohorts (ses-0 through ses-3) from OpenNeuro ds005424
    v1.0.1 (CC0-1.0).
  - Stored T1w and T2w volumes as scaled int16 with scl_inter = 0.0 (exact 0.0
    background preserved), retained continuous [0, 1] float32 brain/CSF/GM/WM probsegs,
    and derived unscaled uint8 desc-brain_mask (>= 0.5) per cohort.
  - Added BIDS 1.11 / TemplateFlow 2.0.0 metadata, cohorts table, sidecars, LICENSE,
    and README.md.
"""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dump_json(obj: dict) -> str:
    return json.dumps(obj, indent=2) + "\n"


def fetch_file(rel_path: str, cache_dir: Path) -> Path:
    local = cache_dir / rel_path
    if local.exists() and local.stat().st_size > 1000:
        return local
    local.parent.mkdir(parents=True, exist_ok=True)
    url = f"{S3_BASE}/{rel_path}"
    print(f"Downloading {url} ...")
    tmp = local.with_suffix(local.suffix + ".part")
    urllib.request.urlretrieve(url, tmp)
    os.replace(tmp, local)
    return local


def load_license_body(license_text_path: Path | None) -> str:
    if license_text_path is not None and license_text_path.exists():
        return license_text_path.read_text(encoding="utf-8").strip()
    with urllib.request.urlopen(CC0_10_URL, timeout=30) as resp:
        return resp.read().decode("utf-8").strip()


def save_scaled_int16(img: nib.Nifti1Image, dst_path: Path) -> dict:
    arr = np.asanyarray(img.dataobj, dtype=np.float32)
    affine = img.affine.copy()
    if "".join(nib.aff2axcodes(affine)) != "RAS":
        raise RuntimeError(f"Expected RAS orientation, got {nib.aff2axcodes(affine)}")

    dmin, dmax = float(arr.min()), float(arr.max())
    hdr = img.header.copy()
    hdr.set_xyzt_units(xyz="mm", t="unknown")
    hdr.set_data_dtype(np.int16)
    _, scode = img.header.get_sform(coded=True)
    code = int(scode or 1)

    if dmin < 0.0 < dmax:
        slope = float(np.float32(max(abs(dmin), abs(dmax)) / 32767.0))
        qdata = np.clip(np.rint(arr / slope), -32767, 32767).astype(np.int16)
        hdr.set_data_shape(qdata.shape)
        hdr.set_sform(affine, code)
        hdr.set_qform(affine, code)
        hdr.set_slope_inter(slope, 0.0)
        hdr.set_data_offset(352)
        with gzip.open(dst_path, "wb") as gz:
            hdr.write_to(gz)
            gz.write(np.asfortranarray(qdata).astype(hdr.get_data_dtype()).tobytes(order="F"))
    else:
        hdr.set_slope_inter(np.nan, np.nan)
        out = nib.Nifti1Image(arr, affine, hdr)
        out.header.set_sform(affine, code)
        out.header.set_qform(affine, code)
        out.to_filename(dst_path)

    reloaded = nib.load(dst_path)
    rdata = np.asanyarray(reloaded.dataobj, dtype=np.float32)
    if np.any(arr == 0.0) and not np.all(rdata[arr == 0.0] == 0.0):
        raise RuntimeError(f"Zero background shifted on {dst_path.name}")
    return {
        "zooms": [round(float(z), 6) for z in reloaded.header.get_zooms()[:3]],
        "shape": [int(n) for n in reloaded.shape[:3]],
        "origin": [round(float(o), 6) for o in reloaded.affine[:3, 3]],
    }


def save_probseg(img: nib.Nifti1Image, dst_path: Path) -> np.ndarray:
    arr = np.clip(np.asanyarray(img.dataobj, dtype=np.float32), 0.0, 1.0)
    affine = img.affine.copy()
    hdr = img.header.copy()
    hdr.set_data_dtype(np.float32)
    hdr.set_slope_inter(np.nan, np.nan)
    hdr.set_xyzt_units(xyz="mm", t="unknown")
    _, scode = img.header.get_sform(coded=True)
    code = int(scode or 1)
    out = nib.Nifti1Image(arr, affine, hdr)
    out.header.set_sform(affine, code)
    out.header.set_qform(affine, code)
    out.to_filename(dst_path)
    return arr


def save_mask(mask_bool: np.ndarray, ref_img: nib.Nifti1Image, dst_path: Path) -> None:
    affine = ref_img.affine.copy()
    hdr = ref_img.header.copy()
    hdr.set_data_dtype(np.uint8)
    hdr.set_slope_inter(np.nan, np.nan)
    hdr.set_xyzt_units(xyz="mm", t="unknown")
    _, scode = ref_img.header.get_sform(coded=True)
    code = int(scode or 1)
    out = nib.Nifti1Image(mask_bool.astype(np.uint8), affine, hdr)
    out.header.set_sform(affine, code)
    out.header.set_qform(affine, code)
    out.to_filename(dst_path)


def curate(out_dir: Path, cache_dir: Path, license_text_path: Path | None) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    grids: list[dict] = []
    cohort_meta: dict[str, dict] = {}

    for c in COHORTS:
        cid = c["cohort"]
        ses = c["session"]
        cdir = out_dir / f"cohort-{cid}"
        cdir.mkdir(parents=True, exist_ok=True)
        prefix = f"tpl-BaBa21Sym_cohort-{cid}_res-1"

        cohort_meta[cid] = {
            "name": c["name"],
            "age": [c["months"], c["months"]],
            "units": "months",
        }

        verified: dict[str, tuple[Path, str, str]] = {}
        for key, (rel, expected_sha) in c["files"].items():
            local = fetch_file(rel, cache_dir)
            actual_sha = sha256_file(local)
            if actual_sha != expected_sha:
                raise RuntimeError(
                    f"SHA-256 mismatch for {rel}: expected {expected_sha}, got {actual_sha}"
                )
            verified[key] = (local, rel, expected_sha)

        for mod in ("T1w", "T2w"):
            src_path, rel, sha = verified[mod]
            dst = cdir / f"{prefix}_{mod}.nii.gz"
            grids.append(save_scaled_int16(nib.load(src_path), dst))
            (cdir / f"{prefix}_{mod}.json").write_text(
                dump_json(
                    {
                        "Description": (
                            f"BaBa21 symmetric AC-PC (space-CACP) {mod} developing baboon "
                            f"template for {ses} (mean age {c['days']} days / {c['months']} months)."
                        ),
                        "SourceFile": rel,
                        "SourceURL": f"{S3_BASE}/{rel}",
                        "SourceSHA256": sha,
                        "SkullStripped": False,
                    }
                ),
                encoding="utf-8",
            )

        # Brain probability map + derived binary uint8 brain mask
        bm_path, bm_rel, bm_sha = verified["brain_probseg"]
        bm_img = nib.load(bm_path)
        bm_arr = save_probseg(bm_img, cdir / f"{prefix}_label-brain_probseg.nii.gz")
        (cdir / f"{prefix}_label-brain_probseg.json").write_text(
            dump_json(
                {
                    "Description": (
                        f"BaBa21 continuous [0, 1] symmetric brain probability map for {ses} "
                        f"(mean age {c['days']} days)."
                    ),
                    "SourceFile": bm_rel,
                    "SourceURL": f"{S3_BASE}/{bm_rel}",
                    "SourceSHA256": bm_sha,
                }
            ),
            encoding="utf-8",
        )

        save_mask(bm_arr >= 0.5, bm_img, cdir / f"{prefix}_desc-brain_mask.nii.gz")
        (cdir / f"{prefix}_desc-brain_mask.json").write_text(
            dump_json(
                {
                    "Description": (
                        f"Binary brain mask for {ses} derived from "
                        f"{prefix}_label-brain_probseg.nii.gz at threshold >= 0.5."
                    ),
                    "DerivedFrom": [f"cohort-{cid}/{prefix}_label-brain_probseg.nii.gz"],
                    "DerivationRule": "label-brain_probseg >= 0.5 (uint8, unscaled)",
                }
            ),
            encoding="utf-8",
        )

        for tissue in ("CSF", "GM", "WM"):
            src_path, rel, sha = verified[f"{tissue}_probseg"]
            save_probseg(nib.load(src_path), cdir / f"{prefix}_label-{tissue}_probseg.nii.gz")
            (cdir / f"{prefix}_label-{tissue}_probseg.json").write_text(
                dump_json(
                    {
                        "Description": (
                            f"BaBa21 symmetric {tissue} tissue probability map for {ses} "
                            f"(mean age {c['days']} days)."
                        ),
                        "SourceFile": rel,
                        "SourceURL": f"{S3_BASE}/{rel}",
                        "SourceSHA256": sha,
                    }
                ),
                encoding="utf-8",
            )

    first_grid = grids[0]
    for g in grids[1:]:
        if g != first_grid:
            raise RuntimeError(f"Grid mismatch across BaBa21 cohorts: {g} != {first_grid}")

    template_desc = {
        "Identifier": "BaBa21Sym",
        "Name": "BaBa21 Symmetric Longitudinal Developing Baboon Brain Template",
        "Description": (
            "Symmetric AC-PC aligned longitudinal T1w/T2w MRI template and CSF/GM/WM "
            "probability maps of the developing olive baboon (Papio anubis) brain across "
            "4 age cohorts (1 to 56 months)."
        ),
        "Authors": [
            "Le Troter A",
            "Meunier D",
            "Bryant KL",
            "Sein J",
            "Bouziane S",
            "Meguerditchian A",
        ],
        "License": "CC0-1.0",
        "Species": "Papio anubis",
        "Version": "1.0.1",
        "ReferencesAndLinks": [
            "https://doi.org/10.18112/openneuro.ds005424.v1.0.1",
            "https://github.com/arnaudletroter/BABACOOL",
        ],
        "Funding": [
            "ERC-2016-STG 716931 (GESTIMAGE)",
            "ANR-23-CE28-0029-01 (BabOnto)",
            "ANR-16-CONV-0002 (ILCB)",
            "ANR-11-INBS-0006 (France Life Imaging)",
        ],
        "BIDSVersion": "1.11.0",
        "TemplateFlowVersion": "2.0.0",
        "res": {"1": first_grid},
        "cohort": cohort_meta,
    }
    (out_dir / "template_description.json").write_text(
        dump_json(template_desc), encoding="utf-8"
    )

    license_body = load_license_body(license_text_path)
    license_text = f"SPDX-License-Identifier: CC0-1.0\n\n{license_body}\n"
    (out_dir / "LICENSE").write_text(license_text, encoding="utf-8")
    (out_dir / "README.md").write_text(README_TEXT.lstrip(), encoding="utf-8")
    (out_dir / "CHANGES").write_text(CHANGES_TEXT.lstrip(), encoding="utf-8")
    print(f"Curated tpl-BaBa21Sym cleanly into {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Target tpl-BaBa21Sym directory.",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Directory holding cached OpenNeuro ds005424 files (downloads if absent).",
    )
    parser.add_argument(
        "--license-text",
        type=Path,
        default=None,
        help="Optional local path to verbatim CC0-1.0.txt legal text.",
    )
    args = parser.parse_args()

    if args.cache_dir is not None:
        curate(args.out_dir, args.cache_dir, args.license_text)
    else:
        with tempfile.TemporaryDirectory(prefix="baba21_") as tmpdir:
            curate(args.out_dir, Path(tmpdir), args.license_text)


if __name__ == "__main__":
    main()
