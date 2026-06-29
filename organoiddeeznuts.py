#!/usr/bin/env python3
""" 
Algorithm designed by CaptainChicky 2026-06 (https://github.com/CaptainChicky) under the MIT license.
Algorithm designed for K to compare against her own organoid quantification method which reportedly is inconsistent.

This is an organoid growth quantification using sliding window + watershed splitting + poisson correction.
For batch processing, you can adapt from this, but note algo is not optimized for speed so change parts if needed.

Major decision metric is AREA FRACTION (fraction of the imaged field covered by organoid tissue).
This is a bit more robust to overlap issue K encountered since it does not rely on contour detection.

See accompanying markdown doc for the full write-up of choices and tradeoffs.

Usage:
    python organoiddeeznuts.py day5.png day9.png                                [normal, uses default param]
    python organoiddeeznuts.py day5.png day9.png --overlap-correct              [also report Poisson overlap-corrected coverage]
    python organoiddeeznuts.py --calibrate --shrink-list 0,3,5,7,9 day9.png     [write multi-shrink contour to pick proper shrink factor]

Dependencies:
    pip install opencv-python-headless scikit-image scipy numpy
"""

import argparse
import csv
import os
import warnings

warnings.filterwarnings("ignore")  # silence skimage future-version API notices

import cv2
import numpy as np
from collections import defaultdict
from scipy import ndimage as ndi
from skimage import filters, morphology, measure, segmentation, feature


# --------------------------------------------------------------------------- #
# Step 1: field-of-view mask (auto-no-ops when there is no dark surround)
# --------------------------------------------------------------------------- #
def field_of_view_mask(gray):
    blur = cv2.GaussianBlur(gray.astype(np.float32), (0, 0), 25)
    fov = blur > 35
    fov = morphology.binary_closing(fov, morphology.disk(15))
    fov = morphology.remove_small_holes(fov, 50000)
    lbl = measure.label(fov)
    if lbl.max() > 0:
        sizes = [(lbl == i).sum() for i in range(1, lbl.max() + 1)]
        fov = lbl == (1 + int(np.argmax(sizes)))
    if fov.mean() > 0.98:           # no real dark surround -> use whole frame
        fov = np.ones_like(fov, dtype=bool)
    return fov


# --------------------------------------------------------------------------- #
# Step 2: texture foreground (local std dev), vignette-flattened, Otsu
# --------------------------------------------------------------------------- #
def texture_foreground(gray, fov, window):
    img = gray.astype(np.float32)
    bg = cv2.GaussianBlur(img, (0, 0), 60)
    flat = img / (bg + 1e-6)
    mean = cv2.boxFilter(flat, -1, (window, window))
    sq = cv2.boxFilter(flat * flat, -1, (window, window))
    local_std = np.sqrt(np.clip(sq - mean * mean, 0, None))
    thr = filters.threshold_otsu(local_std[fov])
    return ((local_std > thr) & fov), float(thr)


def clean_mask(mask, min_area):
    mask = morphology.remove_small_objects(mask, min_area)
    mask = morphology.closing(mask, morphology.disk(2))
    mask = ndi.binary_fill_holes(mask)
    return mask


# --------------------------------------------------------------------------- #
# Step 3: aggressive watershed, then dissolve overlap (thick-tissue) cuts
# --------------------------------------------------------------------------- #
def watershed_then_merge(mask, oversplit_md, thick_thresh):
    dist = ndi.distance_transform_edt(mask)
    dist_s = cv2.GaussianBlur(dist.astype(np.float32), (0, 0), 2)
    coords = feature.peak_local_max(dist_s, min_distance=oversplit_md, labels=mask)
    markers = np.zeros(mask.shape, dtype=int)
    for i, (r, c) in enumerate(coords, 1):
        markers[r, c] = i
    markers, _ = ndi.label(markers > 0)
    if markers.max() == 0:
        return measure.label(mask), dist
    ws = segmentation.watershed(-dist_s, markers, mask=mask)

    # For each pair of touching labels, look at the distance-transform value along
    # their shared boundary. Thin neck (low) = adjacency, keep the cut. Thick
    # tissue (high) = true overlap, dissolve the cut (merge the two labels).
    shared = defaultdict(list)
    for dy, dx in [(0, 1), (1, 0)]:
        a = ws[:-dy or None, :-dx or None]
        b = ws[dy:, dx:]
        diff = (a != b) & (a > 0) & (b > 0)
        ys, xs = np.where(diff)
        for y, x in zip(ys, xs):
            l1, l2 = ws[y, x], ws[y + dy, x + dx]
            shared[(min(l1, l2), max(l1, l2))].append(dist[y, x])

    parent = {l: l for l in np.unique(ws) if l > 0}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (a, b), vals in shared.items():
        if np.median(vals) > thick_thresh:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb

    merged = np.zeros_like(ws)
    for l in np.unique(ws):
        if l > 0:
            merged[ws == l] = find(l)
    return merged, dist


# --------------------------------------------------------------------------- #
# Step 4: vectorized tapered seam opening (label-label boundaries only)
# --------------------------------------------------------------------------- #
def open_seams(merged, dist, gap, thickness_cap, taper=True):
    """
    Open a thin gap along label-label boundaries, and never touch the outer edge.

    A pixel is a seam only if a 4-neighbour is a DIFFERENT non-zero label.
    Background adjacency does NOT count, so the outer rim is preserved.
    Carve width tapers down with local tissue thickness (distance to background):
    thin neck -> full gap, thick overlap -> little/no gap.
    """
    seam = np.zeros(merged.shape, dtype=bool)
    for dy, dx in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
        shifted = np.roll(merged, (dy, dx), axis=(0, 1))
        seam |= (merged > 0) & (shifted > 0) & (merged != shifted)

    fg = merged > 0
    d_to_seam = ndi.distance_transform_edt(~seam)
    if taper:
        half = gap * (1.0 - np.clip(dist / thickness_cap, 0, 1))
        carve = fg & (d_to_seam < half)
    else:
        carve = fg & (d_to_seam < gap)
    fg2 = fg & ~carve
    return morphology.remove_small_objects(measure.label(fg2), 50) > 0


# --------------------------------------------------------------------------- #
# Full pipeline for one image
# --------------------------------------------------------------------------- #
def analyse(path, window, shrink, min_area, oversplit_md, thick_thresh,
            thickness_cap, overlap_correct):
    gray = cv2.imread(path, cv2.IMREAD_GRAYSCALE)
    if gray is None:
        raise FileNotFoundError(f"Could not read image: {path}")

    fov = field_of_view_mask(gray)
    raw, thr = texture_foreground(gray, fov, window)
    mask = clean_mask(raw, min_area)

    # Outer de-bleed shrink, applied ONCE to the whole foreground.
    if shrink > 0:
        mask = morphology.binary_erosion(mask, morphology.disk(shrink))

    merged, dist = watershed_then_merge(mask, oversplit_md, thick_thresh)
    foreground = open_seams(merged, dist, shrink, thickness_cap)

    field_px = int(fov.sum())
    area_fraction = foreground.sum() / field_px
    result = {
        "image": os.path.basename(path),
        "window": window,
        "shrink_px": shrink,
        "otsu_threshold": round(thr, 4),
        "field_pixels": field_px,
        "area_fraction": round(float(area_fraction), 4),
    }
    if overlap_correct:
        v = float(area_fraction)
        result["overlap_corrected"] = round(float(-np.log(max(1e-6, 1 - v))), 4)
    return result, gray, foreground


# --------------------------------------------------------------------------- #
# Visual outputs
# --------------------------------------------------------------------------- #
def write_qc_images(path, gray, foreground):
    base = os.path.splitext(path)[0]
    rgb = cv2.cvtColor(gray, cv2.COLOR_GRAY2BGR)
    cv2.imwrite(f"{base}_mask.png", (foreground * 255).astype(np.uint8))
    overlay = rgb.copy()
    overlay[foreground] = (0, 255, 0)
    blend = cv2.addWeighted(rgb, 0.6, overlay, 0.4, 0)
    cnts, _ = cv2.findContours((foreground * 255).astype(np.uint8),
                               cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    cv2.drawContours(blend, cnts, -1, (0, 0, 255), 1)
    cv2.imwrite(f"{base}_overlay.png", blend)


def write_calibration_image(path, window, min_area, shrink_list):
    gray = cv2.imread(path, cv2.IMREAD_GRAYSCALE)
    if gray is None:
        raise FileNotFoundError(f"Could not read image: {path}")
    fov = field_of_view_mask(gray)
    raw, _ = texture_foreground(gray, fov, window)
    mask = clean_mask(raw, min_area)

    rgb = cv2.cvtColor(gray, cv2.COLOR_GRAY2BGR)
    palette = [(0, 0, 255), (0, 165, 255), (0, 255, 255),
               (0, 255, 0), (255, 0, 0), (255, 0, 255)]
    names = ["blue", "orange", "yellow", "green", "red", "magenta"]
    alpha = 0.55
    for i, s in enumerate(shrink_list):
        colr = palette[i % len(palette)]
        m = mask if s <= 0 else morphology.binary_erosion(mask, morphology.disk(s))
        cnts, _ = cv2.findContours((m * 255).astype(np.uint8),
                                   cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        layer = rgb.copy()
        cv2.drawContours(layer, cnts, -1, colr, 1)
        rgb = cv2.addWeighted(layer, alpha, rgb, 1 - alpha, 0)

    base = os.path.splitext(path)[0]
    out_path = f"{base}_shrink_calibration.png"
    cv2.imwrite(out_path, rgb)
    print(f"\nCalibration written: {out_path}")
    for i, s in enumerate(shrink_list):
        m = mask if s <= 0 else morphology.binary_erosion(mask, morphology.disk(s))
        af = (m & fov).sum() / fov.sum()
        print(f"   shrink={s:>2}px  {names[i % len(names)]:7s}  area_fraction={af:.4f}")
    print("Pick the shrink whose contour sits on the visible membrane, pass via "
          "--shrink. Re-do if magnification changes.\n")


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def parse_args():
    ap = argparse.ArgumentParser(
        description="POC organoid growth quantification (area-fraction based).")
    ap.add_argument("images", nargs="+")
    ap.add_argument("--window", type=int, default=11,
                    help="texture window px; validate by eye, 11-15 safe, >=19 "
                         "bridges gaps (default 11)")
    ap.add_argument("--shrink", type=int, default=5,
                    help="inward edge shrink px; recalibrate per magnification "
                         "(default 5)")
    ap.add_argument("--min-area", type=int, default=80,
                    help="ignore blobs smaller than this px^2 (default 80)")
    ap.add_argument("--oversplit-md", type=int, default=8,
                    help="watershed seed min_distance; smaller = more splitting "
                         "(default 8)")
    ap.add_argument("--thick-thresh", type=float, default=7,
                    help="dissolve cuts through tissue thicker than this px "
                         "(overlap vs adjacency; default 7)")
    ap.add_argument("--thickness-cap", type=float, default=10,
                    help="seam-opening taper cap px; larger = gentler taper "
                         "(default 10)")
    ap.add_argument("--overlap-correct", action="store_true",
                    help="also report Poisson overlap-corrected coverage")
    ap.add_argument("--calibrate", action="store_true",
                    help="write multi-shrink contour image to pick --shrink, exit")
    ap.add_argument("--shrink-list", type=str, default="0,3,5,7")
    ap.add_argument("--csv", type=str, default="organoid_results.csv")
    return ap.parse_args()


def main():
    args = parse_args()
    if args.calibrate:
        shrink_list = [int(x) for x in args.shrink_list.split(",")]
        for path in args.images:
            write_calibration_image(path, args.window, args.min_area, shrink_list)
        return

    rows = []
    for path in args.images:
        result, gray, fg = analyse(
            path, args.window, args.shrink, args.min_area, args.oversplit_md,
            args.thick_thresh, args.thickness_cap, args.overlap_correct)
        write_qc_images(path, gray, fg)
        rows.append(result)
        print(f"[done] {result['image']}: area_fraction={result['area_fraction']}")

    with open(args.csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nCSV written: {args.csv}")

    if len(rows) == 2:
        a, b = rows
        fa, fb = a["area_fraction"], b["area_fraction"]
        if fa > 0:
            print(f"\nArea-fraction change {a['image']} -> {b['image']}: "
                  f"{fa:.4f} -> {fb:.4f}  ({(fb / fa - 1) * 100:+.1f}%)")


if __name__ == "__main__":
    main()
