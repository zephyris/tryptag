from __future__ import annotations

from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass
import math
from typing import TYPE_CHECKING, Any

import numpy as np
import scipy.ndimage  # type: ignore[import-untyped]
import skimage.filters
import skimage.measure
import skimage.morphology

from .images import (
    CellImage,
    ChannelSelection,
    ContrastMode,
    FieldImage,
    _dilate_binary_mask,
    _normalize_channels,
    _normalize_contrast,
)

if TYPE_CHECKING:
    from .datasource import Cell, CellLine, Field, FieldCollection

REPRESENTATIVE_CELL_HEURISTIC_VERSION: int = 1

_CACHED_SCALAR_FIELDS: tuple[str, ...] = (
    "angle",
    "area",
    "solidity",
    "kn_configuration",
    "kn_source",
    "count_k",
    "count_n",
    "polarity_resolved",
    "kn_axis_alignment",
    "k_brighter_than_n",
    "edge_clearance",
    "touches_border",
    "inside_image",
    "shares_component",
    "body_count",
    "dna_body_count",
    "skeleton_termini",
    "skeleton_branches",
    "is_single_cell",
    "crop_other_fraction",
    "crop_other_pixels",
    "ext_dna_pixels",
    "ext_dna_ratio",
    "isolated_in_image",
    "min_neighbour_dist",
    "touches_neighbour",
    "mng_peak_snr",
    "mng_mean_snr",
    "mng_snr",
    "dna_peak_snr",
    "sharpness",
)


@dataclass(frozen=True)
class RankedCell:
    """A scored candidate cell yielded by ``iter_representative_cells``.

    Call :meth:`open` to materialize the aligned :class:`~tryptag.CellImage` on demand.
    """

    cell: Cell
    score: float
    angle: float
    crop_centre: tuple[float, float]
    kn_configuration: str | None
    metrics: dict[str, float | int | bool | str | None]
    default_width: int = 323
    default_height: int | None = None
    default_channels: ChannelSelection = "composite"
    default_contrast: ContrastMode = "auto"
    default_phase_gamma: float | None = None

    def open(
        self,
        width: int | None = None,
        height: int | None = None,
        channels: ChannelSelection | None = None,
        contrast: ContrastMode | None = None,
        phase_gamma: float | None = None,
        custom_field_image: FieldImage | None = None,
    ) -> CellImage:
        """Open and return the oriented :class:`~tryptag.CellImage` for this ranked cell."""
        eff_width = self.default_width if width is None else width
        eff_height = self.default_height if height is None else height
        eff_channels = self.default_channels if channels is None else channels
        eff_contrast = self.default_contrast if contrast is None else contrast
        eff_gamma = (
            self.default_phase_gamma if phase_gamma is None else phase_gamma
        )

        return CellImage(
            self.cell,
            rotated=True,
            width=eff_width,
            height=eff_height,
            crop_centre=self.crop_centre,
            angle=self.angle,
            channels=eff_channels,
            contrast=eff_contrast,
            phase_gamma=eff_gamma,
            custom_field_image=custom_field_image,
        )


def _extract_dna_objects(
    binary_dna: np.ndarray,
    corr_dna: np.ndarray,
    r_offset: int,
    c_offset: int,
    min_area: int,
) -> list[dict[str, Any]]:
    """Extract connected DNA objects and intensity-weighted centroids from ``binary_dna``."""
    labels, num_labels = scipy.ndimage.label(
        binary_dna,
        structure=np.ones((3, 3), dtype=np.int8),
    )
    dna_objects: list[dict[str, Any]] = []
    for lbl in range(1, int(num_labels) + 1):
        comp = labels == lbl
        area_val = int(np.count_nonzero(comp))
        if area_val < min_area:
            continue
        ys, xs = np.nonzero(comp)
        weights = corr_dna[comp]
        w_sum = float(weights.sum())
        if w_sum > 0.0:
            cy = float(np.sum(ys * weights) / w_sum)
            cx = float(np.sum(xs * weights) / w_sum)
        else:
            cy = float(ys.mean())
            cx = float(xs.mean())
        dna_objects.append(
            {
                "row": cy + r_offset,
                "col": cx + c_offset,
                "area": float(area_val),
                "dna_max": float(weights.max()) if weights.size > 0 else 0.0,
                "dna_mean": float(weights.mean()) if weights.size > 0 else 0.0,
                "dna_sum": w_sum,
            }
        )
    return dna_objects


def _analyse_local_kn(
    dna_patch: np.ndarray,
    dna_mask_patch: np.ndarray | None,
    target_mask: np.ndarray,
    r_offset: int,
    c_offset: int,
    dna_bg_med: float,
    dna_bg_sigma: float,
) -> dict[str, Any]:
    """Segment DNA organelles inside ``target_mask`` and classify K vs N.

    Prefers TrypTag's precomputed ``dna_mask`` (consistent with
    :func:`tryptag.tryptools.cell_kn_analysis`) and falls back to Difference-of-Gaussians
    + square-root + Otsu thresholding on ``dna_patch`` if ``dna_mask`` is missing or yields
    no objects despite visible DNA signal.
    """
    cell_area = int(np.count_nonzero(target_mask))
    if cell_area == 0 or dna_patch.size == 0:
        return {
            "count_kn": "0K0N",
            "count_k": 0,
            "count_n": 0,
            "objects_k": [],
            "objects_n": [],
            "kn_source": "none",
        }

    corr = np.maximum(np.asarray(dna_patch, dtype=np.float64) - dna_bg_med, 0.0)
    min_area = min(17, max(3, int(round(cell_area * 0.01))))
    kn_threshold_area = min(250, max(20, int(round(cell_area * 0.15))))

    dna_objects: list[dict[str, Any]] = []
    kn_source = "dna_mask"

    if dna_mask_patch is not None and dna_mask_patch.shape == target_mask.shape:
        dna_bin_mask = target_mask & (dna_mask_patch > 0)
        if np.any(dna_bin_mask):
            dna_objects = _extract_dna_objects(
                dna_bin_mask,
                corr,
                r_offset=r_offset,
                c_offset=c_offset,
                min_area=min_area,
            )

    # Fallback: DoG + sqrt + Otsu when precomputed dna_mask is absent/empty but signal exists
    if not dna_objects and float(corr[target_mask].max()) > max(3.0 * dna_bg_sigma, 1e-6):
        kn_source = "dog_otsu"
        smooth_fine = scipy.ndimage.gaussian_filter(corr, sigma=1.0)
        smooth_broad = scipy.ndimage.gaussian_filter(corr, sigma=12.0)
        dog = np.maximum(smooth_fine - 0.5 * smooth_broad, 0.0)
        sqrt_dog = np.sqrt(dog)
        in_cell = sqrt_dog[target_mask]
        if in_cell.size > 0 and float(in_cell.max()) > float(in_cell.min()):
            thresh_sqrt = float(skimage.filters.threshold_otsu(in_cell))
            min_signal = max(3.0 * dna_bg_sigma, 1e-6)
            dna_bin = (
                target_mask
                & (sqrt_dog > max(thresh_sqrt, 1e-6))
                & (dog > min_signal)
            )
            if np.any(dna_bin):
                dna_objects = _extract_dna_objects(
                    dna_bin,
                    corr,
                    r_offset=r_offset,
                    c_offset=c_offset,
                    min_area=min_area,
                )

    if not dna_objects:
        return {
            "count_kn": "0K0N",
            "count_k": 0,
            "count_n": 0,
            "objects_k": [],
            "objects_n": [],
            "kn_source": kn_source,
        }

    # Sort ascending by area; break ties by descending peak intensity (kinetoplast is smaller & brighter)
    dna_objects.sort(key=lambda obj: (obj["area"], -obj["dna_max"]))
    count_k = 0
    if len(dna_objects) == 2:
        dna_objects[0]["type"] = "k"
        dna_objects[1]["type"] = "n"
        count_k = 1
    else:
        for idx in range(math.ceil(len(dna_objects) / 2)):
            if dna_objects[idx]["area"] < kn_threshold_area:
                dna_objects[idx]["type"] = "k"
                count_k += 1
        for obj in dna_objects:
            if "type" not in obj:
                obj["type"] = "n"

    objects_k = [obj for obj in dna_objects if obj["type"] == "k"]
    objects_n = [obj for obj in dna_objects if obj["type"] == "n"]
    count_n = len(objects_n)
    return {
        "count_kn": f"{count_k}K{count_n}N",
        "count_k": count_k,
        "count_n": count_n,
        "objects_k": objects_k,
        "objects_n": objects_n,
        "kn_source": kn_source,
    }


def _rotated_crop_footprint_metrics(
    labeled_phase: np.ndarray,
    dna: np.ndarray,
    mask_label: int,
    crop_centre_xy: tuple[float, float],
    angle_deg: float,
    width: int,
    height: int,
    target_box: tuple[int, int, int, int],
    excl_dna: np.ndarray,
    dna_bg_med: float,
    dna_noise: float,
) -> dict[str, float | int]:
    """Compute exact rotated crop clearance, mask neighbour overlap, and external DNA clutter.

    Matches :class:`~tryptag.CellImage` rotation convention
    ``skimage.transform.rotate(patch, -angle_deg)``.
    """
    h_img, w_img = labeled_phase.shape[:2]
    cc, cr = float(crop_centre_xy[0]), float(crop_centre_xy[1])
    # CellImage rotates CCW by theta = -angle_deg
    rad = math.radians(-angle_deg)
    sin_a = math.sin(rad)
    cos_a = math.cos(rad)
    hw = width / 2.0
    hh = height / 2.0

    # Inverse CCW rotation by theta maps (dr', dc') -> (dr, dc):
    #   dr = sin(theta) * dc' + cos(theta) * dr'
    #   dc = cos(theta) * dc' - sin(theta) * dr'
    corner_rs: list[float] = []
    corner_cs: list[float] = []
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            corner_rs.append(cr + sx * hw * sin_a + sy * hh * cos_a)
            corner_cs.append(cc + sx * hw * cos_a - sy * hh * sin_a)

    r_min, r_max = min(corner_rs), max(corner_rs)
    c_min, c_max = min(corner_cs), max(corner_cs)
    edge_clearance = float(
        min(r_min, c_min, (h_img - 1) - r_max, (w_img - 1) - c_max)
    )

    bb_r0 = max(0, int(math.floor(r_min)))
    bb_r1 = min(h_img, int(math.ceil(r_max)) + 1)
    bb_c0 = max(0, int(math.floor(c_min)))
    bb_c1 = min(w_img, int(math.ceil(c_max)) + 1)

    if bb_r1 <= bb_r0 or bb_c1 <= bb_c0:
        return {
            "edge_clearance": edge_clearance,
            "crop_other_fraction": 0.0,
            "crop_other_pixels": 0,
            "ext_dna_pixels": 0,
        }

    tr0, tr1, tc0, tc1 = target_box
    ov_r0 = max(bb_r0, tr0)
    ov_r1 = min(bb_r1, tr1)
    ov_c0 = max(bb_c0, tc0)
    ov_c1 = min(bb_c1, tc1)
    has_overlap = ov_r1 > ov_r0 and ov_c1 > ov_c0

    def _count_in_rotated(
        cond: np.ndarray,
        excl_local: np.ndarray | None = None,
    ) -> int:
        if excl_local is not None and has_overlap:
            cond = cond.copy()
            cond[ov_r0 - bb_r0 : ov_r1 - bb_r0, ov_c0 - bb_c0 : ov_c1 - bb_c0] &= (
                ~excl_local[
                    ov_r0 - tr0 : ov_r1 - tr0,
                    ov_c0 - tc0 : ov_c1 - tc0,
                ]
            )
        ys, xs = np.nonzero(cond)
        if ys.size == 0:
            return 0
        dr = (ys.astype(np.float64) + bb_r0) - cr
        dc = (xs.astype(np.float64) + bb_c0) - cc
        rot_c = cos_a * dc + sin_a * dr
        rot_r = -sin_a * dc + cos_a * dr
        return int(np.count_nonzero((np.abs(rot_c) <= hw) & (np.abs(rot_r) <= hh)))

    sub_mask = labeled_phase[bb_r0:bb_r1, bb_c0:bb_c1]
    other_pixels = _count_in_rotated((sub_mask > 0) & (sub_mask != mask_label))

    sub_dna = dna[bb_r0:bb_r1, bb_c0:bb_c1]
    ext_dna_pixels = _count_in_rotated(
        sub_dna.astype(np.float64) > (dna_bg_med + 8.0 * dna_noise),
        excl_dna,
    )

    crop_area = max(width * height, 1)
    return {
        "edge_clearance": edge_clearance,
        "crop_other_fraction": float(other_pixels) / float(crop_area),
        "crop_other_pixels": other_pixels,
        "ext_dna_pixels": ext_dna_pixels,
    }


def _min_neighbour_distance(
    labeled_phase: np.ndarray,
    mask_label: int,
    bbox: tuple[int, int, int, int],
    max_search_radius: int = 80,
) -> float:
    """Return Euclidean distance in pixels from target cell to nearest neighbour mask."""
    h_img, w_img = labeled_phase.shape[:2]
    ymin, xmin, ymax, xmax = bbox
    r0 = max(0, ymin - max_search_radius)
    r1 = min(h_img, ymax + max_search_radius)
    c0 = max(0, xmin - max_search_radius)
    c1 = min(w_img, xmax + max_search_radius)

    sub = labeled_phase[r0:r1, c0:c1]
    other = (sub > 0) & (sub != mask_label)
    if not np.any(other):
        return float(max_search_radius)

    target = sub == mask_label
    if not np.any(target):
        return float(max_search_radius)

    dist_map = scipy.ndimage.distance_transform_edt(~other)
    return float(min(float(dist_map[target].min()), float(max_search_radius)))


def _phase_sharpness(phase_patch: np.ndarray, region_mask: np.ndarray) -> float:
    """Compute a robust 95th-percentile finite-difference gradient magnitude inside ``region_mask``."""
    arr = np.asarray(phase_patch, dtype=np.float64)
    if arr.shape[0] < 3 or arr.shape[1] < 3 or not np.any(region_mask):
        return 0.0
    gy = arr[2:, 1:-1] - arr[:-2, 1:-1]
    gx = arr[1:-1, 2:] - arr[1:-1, :-2]
    grad = np.hypot(gx, gy)
    inner_mask = region_mask[1:-1, 1:-1]
    if not np.any(inner_mask):
        return 0.0
    return float(np.percentile(grad[inner_mask], 95.0))


_NEIGHBOUR_KERNEL = np.array(
    [[1, 1, 1], [1, 0, 1], [1, 1, 1]],
    dtype=np.uint8,
)


def _edt_body_counts(
    tight_mask: np.ndarray,
    cell_area: int,
    dna_objects: list[dict[str, Any]],
    bbox_r0: int,
    bbox_c0: int,
) -> tuple[int, int]:
    """Count major cell-body components and DNA-bearing bodies via adaptive EDT thresholding.

    A genuine single *T. brucei* cell (1K1N, 2K1N, or dividing 2K2N) has one contiguous
    thick cell body (half-width well above flagellum thickness), whereas two cells
    merged in ``phase_mask`` via touching flagella or a narrow pinch split into ``>= 2``
    body components.
    """
    if cell_area <= 0 or tight_mask.size == 0:
        return (0, 0)

    padded = np.pad(tight_mask, ((1, 1), (1, 1)), mode="constant", constant_values=False)
    dt = scipy.ndimage.distance_transform_edt(padded)
    max_dt = float(dt.max())
    if max_dt <= 0.0:
        return (0, 0)

    body_r = min(5.5, max(2.5, 0.45 * max_dt)) if max_dt >= 4.0 else 0.5 * max_dt
    body_labels, num_bodies = scipy.ndimage.label(
        dt >= body_r,
        structure=np.ones((3, 3), dtype=np.int8),
    )
    if num_bodies == 0:
        return (0, 0)

    min_body_area = max(40, int(round(cell_area * 0.04)))
    counts = np.bincount(body_labels.ravel())
    major_labels = {
        int(lbl)
        for lbl in range(1, int(num_bodies) + 1)
        if int(counts[lbl]) >= min_body_area
    }
    body_count = len(major_labels)
    if body_count == 0:
        return (0, 0)

    # Count distinct major body components that contain DNA organelles
    h_p, w_p = body_labels.shape
    dna_body_labels: set[int] = set()
    for obj in dna_objects:
        # +1 accounts for the 1-pixel False padding around tight_mask
        rr = int(round(float(obj["row"]) - bbox_r0)) + 1
        cc = int(round(float(obj["col"]) - bbox_c0)) + 1
        r_lo, r_hi = max(0, rr - 3), min(h_p, rr + 4)
        c_lo, c_hi = max(0, cc - 3), min(w_p, cc + 4)
        if r_hi <= r_lo or c_hi <= c_lo:
            continue
        patch = body_labels[r_lo:r_hi, c_lo:c_hi]
        vals = patch[patch > 0]
        if vals.size > 0:
            best_lbl = int(np.bincount(vals).argmax())
            if best_lbl in major_labels:
                dna_body_labels.add(best_lbl)

    return (body_count, len(dna_body_labels))


def _skeleton_topology(
    tight_mask: np.ndarray,
    sigma: float = 2.0,
    prune_length: int = 15,
) -> tuple[int, int]:
    """Return ``(termini, branches)`` of the smoothed, spur-pruned cell skeleton.

    Matches the topology check in :func:`tryptag.tryptools.cell_midline_analysis`
    (a single unbranched cell has ``termini == 2`` and ``branches == 0``), catching
    overlapping/crossing cell clumps (X/T/Y shapes) whose bodies stay merged under EDT.
    """
    if tight_mask.size == 0 or not np.any(tight_mask):
        return (0, 0)

    padded = np.pad(tight_mask, ((4, 4), (4, 4)), mode="constant", constant_values=False)
    thr_fil = scipy.ndimage.gaussian_filter(padded.astype(np.float64), sigma=sigma) > 0.5
    if not np.any(thr_fil):
        return (0, 0)

    skel = skimage.morphology.skeletonize(thr_fil).astype(np.uint8)
    neigh = scipy.ndimage.convolve(skel, _NEIGHBOUR_KERNEL, mode="constant") * skel
    termini = int(np.count_nonzero(neigh == 1))
    branches = int(np.count_nonzero(neigh > 2))

    # Fast path: already a clean unbranched curve (no short spurs to prune)
    if branches == 0:
        return (termini, 0)

    # Prune short terminal spurs attached to branch points
    term_ys, term_xs = np.nonzero(neigh == 1)
    for ty, tx in zip(term_ys, term_xs):
        cy, cx = int(ty), int(tx)
        steps = 0
        while steps < prune_length + 2 and 0 < neigh[cy, cx] < 3:
            skel[cy, cx] = 2
            stepped = False
            for dy in (-1, 0, 1):
                for dx in (-1, 0, 1):
                    if (dy != 0 or dx != 0) and skel[cy + dy, cx + dx] == 1:
                        cy += dy
                        cx += dx
                        steps += 1
                        stepped = True
                        break
                if stepped:
                    break
            if not stepped:
                break
        if steps < prune_length and neigh[cy, cx] >= 3:
            skel[skel == 2] = 0
        else:
            skel[skel == 2] = 1

    # Re-skeletonize once to clean up leftover 3-way pixel clusters after pruning
    skel = skimage.morphology.skeletonize(skel > 0).astype(np.uint8)
    neigh = scipy.ndimage.convolve(skel, _NEIGHBOUR_KERNEL, mode="constant") * skel
    return (
        int(np.count_nonzero(neigh == 1)),
        int(np.count_nonzero(neigh > 2)),
    )


def _evaluate_field_candidates(
    field: Field,
    width: int,
    height: int,
) -> list[dict[str, Any]]:
    """Extract raw quality features and canonical orientation for every cell in ``field``."""
    cells = list(field.cells.values())
    if not cells:
        return []

    field_image = FieldImage.from_field(field)
    assert field_image.phase is not None
    assert field_image.mng is not None
    assert field_image.dna is not None
    assert field_image.phase_mask is not None

    phase = np.asarray(field_image.phase)
    mng = np.asarray(field_image.mng)
    dna = np.asarray(field_image.dna)
    phase_mask = np.asarray(field_image.phase_mask)
    dna_mask = (
        np.asarray(field_image.dna_mask)
        if field_image.dna_mask is not None
        else None
    )

    h_img, w_img = phase.shape[:2]
    # Label connected components once per field (connectivity=2 matches skimage.morphology.flood_fill)
    labeled_phase = skimage.measure.label(phase_mask > 0, connectivity=2)
    props_by_label = {
        int(prop.label): prop
        for prop in skimage.measure.regionprops(labeled_phase)
    }

    # Resolve each cell's connected component via its wand coordinate (x, y)
    cell_labels: dict[int, int] = {}
    label_counts: Counter[int] = Counter()
    for cell in cells:
        wx, wy = int(cell.wand[0]), int(cell.wand[1])
        if 0 <= wy < h_img and 0 <= wx < w_img:
            lbl = int(labeled_phase[wy, wx])
            if lbl > 0:
                cell_labels[cell.index] = lbl
                label_counts[lbl] += 1

    bg_stats = field_image.background_stats()
    mng_bg_med, mng_bg_sigma = bg_stats["mng"]
    dna_bg_med, dna_bg_sigma = bg_stats["dna"]
    mng_noise = max(mng_bg_sigma, 1.0)
    dna_noise = max(dna_bg_sigma, 1.0)

    raw_records: list[dict[str, Any]] = []
    for cell in cells:
        mask_label = cell_labels.get(cell.index, 0)
        if mask_label == 0 or mask_label not in props_by_label:
            continue

        prop = props_by_label[mask_label]
        ymin, xmin, ymax, xmax = (int(v) for v in prop.bbox)
        area = int(prop.area)
        if area <= 0:
            continue

        sol = float(prop.solidity)
        solidity = 0.0 if math.isnan(sol) else max(0.0, min(1.0, sol))
        shares_component = label_counts[mask_label] > 1
        touches_border = (
            ymin <= 0 or xmin <= 0 or ymax >= h_img or xmax >= w_img
        )

        pad = 18
        r0 = max(0, ymin - pad)
        r1 = min(h_img, ymax + pad)
        c0 = max(0, xmin - pad)
        c1 = min(w_img, xmax + pad)

        local_labels = labeled_phase[r0:r1, c0:c1]
        target_mask = local_labels == mask_label
        other_mask = (local_labels > 0) & (~target_mask)

        # DNA K/N segmentation & T. brucei polarity (posterior K left -> anterior N right)
        dna_patch = dna[r0:r1, c0:c1]
        dna_mask_patch = (
            dna_mask[r0:r1, c0:c1] if dna_mask is not None else None
        )
        kn = _analyse_local_kn(
            dna_patch=dna_patch,
            dna_mask_patch=dna_mask_patch,
            target_mask=target_mask,
            r_offset=r0,
            c_offset=c0,
            dna_bg_med=dna_bg_med,
            dna_bg_sigma=dna_bg_sigma,
        )

        # Baseline orientation from _roisCells.txt; verify/refine 180-degree polarity
        # using K->N vector so posterior K sits left (-col) and anterior N sits right (+col).
        angle = float(cell.angle) % 360.0
        polarity_resolved = False
        kn_axis_alignment = 0.0
        k_brighter_than_n = False

        if kn["objects_k"] and kn["objects_n"]:
            k_r = float(np.mean([o["row"] for o in kn["objects_k"]]))
            k_c = float(np.mean([o["col"] for o in kn["objects_k"]]))
            n_r = float(np.mean([o["row"] for o in kn["objects_n"]]))
            n_c = float(np.mean([o["col"] for o in kn["objects_n"]]))
            v_r = n_r - k_r
            v_c = n_c - k_c
            v_norm = math.hypot(v_r, v_c)
            if v_norm > 1e-3:
                # CellImage rotates CCW by theta = -angle
                rad = math.radians(-angle)
                dot = v_c * math.cos(rad) + v_r * math.sin(rad)
                if dot < 0.0:
                    angle = (angle + 180.0) % 360.0
                    dot = -dot
                polarity_resolved = True
                kn_axis_alignment = min(1.0, max(0.0, dot / v_norm))
                k_peak = float(np.mean([o["dna_max"] for o in kn["objects_k"]]))
                n_peak = float(np.mean([o["dna_max"] for o in kn["objects_n"]]))
                k_brighter_than_n = k_peak > n_peak

        crop_centre = (float(cell.centre[0]), float(cell.centre[1]))

        # Exclusion ring around target cell for image-space external DNA clutter
        excl_dna = _dilate_binary_mask(target_mask, radius=6)
        fp = _rotated_crop_footprint_metrics(
            labeled_phase=labeled_phase,
            dna=dna,
            mask_label=mask_label,
            crop_centre_xy=crop_centre,
            angle_deg=angle,
            width=width,
            height=height,
            target_box=(r0, r1, c0, c1),
            excl_dna=excl_dna,
            dna_bg_med=dna_bg_med,
            dna_noise=dna_noise,
        )
        edge_clearance = float(fp["edge_clearance"])
        crop_other_fraction = float(fp["crop_other_fraction"])
        crop_other_pixels = int(fp["crop_other_pixels"])
        ext_dna_pixels = int(fp["ext_dna_pixels"])
        inside_image = (edge_clearance >= 1.0) and (not touches_border)

        if shares_component:
            min_neighbour_dist = 0.0
        else:
            min_neighbour_dist = _min_neighbour_distance(
                labeled_phase=labeled_phase,
                mask_label=mask_label,
                bbox=(ymin, xmin, ymax, xmax),
                max_search_radius=80,
            )
        touches_neighbour = shares_component or (min_neighbour_dist <= 3.0)

        ref_area = max(float(area), 100.0)
        ext_dna_ratio = float(ext_dna_pixels) / ref_area
        isolated_in_image = (not shares_component) and (ext_dna_ratio <= 0.25)

        # Single-cell topology checks (catches merged doublets/clumps inside one phase_mask component)
        tight_mask = target_mask[ymin - r0 : ymax - r0, xmin - c0 : xmax - c0]
        all_dna_objects = kn["objects_k"] + kn["objects_n"]
        body_count, dna_body_count = _edt_body_counts(
            tight_mask=tight_mask,
            cell_area=area,
            dna_objects=all_dna_objects,
            bbox_r0=ymin,
            bbox_c0=xmin,
        )
        skeleton_termini, skeleton_branches = _skeleton_topology(tight_mask)
        is_single_cell = (
            (not shares_component)
            and (body_count <= 1)
            and (dna_body_count <= 1)
            and (skeleton_termini == 2)
            and (skeleton_branches == 0)
        )

        # mNG signal-to-background ratio (dilated slightly to capture flagellar tip/membrane)
        mng_patch = mng[r0:r1, c0:c1]
        mng_region = _dilate_binary_mask(target_mask, radius=8) & (~other_mask)
        if not np.any(mng_region):
            mng_region = target_mask
        mng_vals = np.asarray(mng_patch[mng_region], dtype=np.float64) - mng_bg_med
        mng_peak_snr = max(0.0, float(np.percentile(mng_vals, 99.0)) / mng_noise)
        mng_mean_snr = max(0.0, float(np.mean(mng_vals)) / mng_noise)
        mng_snr = 0.7 * mng_peak_snr + 0.3 * mng_mean_snr

        # DNA signal-to-background ratio inside target mask
        dna_vals = np.asarray(dna_patch[target_mask], dtype=np.float64) - dna_bg_med
        dna_peak_snr = max(0.0, float(np.percentile(dna_vals, 99.0)) / dna_noise)

        # Phase sharpness around target cell boundary
        phase_patch = phase[r0:r1, c0:c1]
        phase_region = _dilate_binary_mask(target_mask, radius=4) & (~other_mask)
        sharpness = _phase_sharpness(phase_patch, phase_region)

        raw_records.append(
            {
                "cell": cell,
                "angle": angle,
                "crop_centre": crop_centre,
                "area": area,
                "solidity": solidity,
                "kn_configuration": kn["count_kn"],
                "kn_source": kn["kn_source"],
                "count_k": kn["count_k"],
                "count_n": kn["count_n"],
                "polarity_resolved": polarity_resolved,
                "kn_axis_alignment": kn_axis_alignment,
                "k_brighter_than_n": k_brighter_than_n,
                "edge_clearance": edge_clearance,
                "touches_border": touches_border,
                "inside_image": inside_image,
                "shares_component": shares_component,
                "body_count": body_count,
                "dna_body_count": dna_body_count,
                "skeleton_termini": skeleton_termini,
                "skeleton_branches": skeleton_branches,
                "is_single_cell": is_single_cell,
                "crop_other_fraction": crop_other_fraction,
                "crop_other_pixels": crop_other_pixels,
                "ext_dna_pixels": ext_dna_pixels,
                "ext_dna_ratio": ext_dna_ratio,
                "isolated_in_image": isolated_in_image,
                "min_neighbour_dist": min_neighbour_dist,
                "touches_neighbour": touches_neighbour,
                "mng_peak_snr": mng_peak_snr,
                "mng_mean_snr": mng_mean_snr,
                "mng_snr": mng_snr,
                "dna_peak_snr": dna_peak_snr,
                "sharpness": sharpness,
            }
        )

    return raw_records


def _serialize_candidate_record(rec: dict[str, Any]) -> dict[str, Any]:
    """Convert an internal candidate feature record into a JSON-serialisable dictionary."""
    cell: Cell = rec["cell"]
    payload: dict[str, Any] = {
        "field_index": int(cell.field.index),
        "cell_index": int(cell.index),
        "crop_centre": [
            float(rec["crop_centre"][0]),
            float(rec["crop_centre"][1]),
        ],
    }
    for key in _CACHED_SCALAR_FIELDS:
        payload[key] = rec[key]
    return payload


def _deserialize_candidate_records(
    cached_records: list[dict[str, Any]],
    fields: FieldCollection,
) -> list[dict[str, Any]] | None:
    """Reconstruct internal candidate records from cached JSON dicts, or ``None`` if incompatible."""
    restored: list[dict[str, Any]] = []
    try:
        for item in cached_records:
            field_idx = int(item["field_index"])
            cell_idx = int(item["cell_index"])
            if field_idx not in fields:
                return None
            field = fields[field_idx]
            if cell_idx not in field.cells:
                return None
            cell = field.cells[cell_idx]
            cc_raw = item["crop_centre"]
            rec: dict[str, Any] = {
                "cell": cell,
                "crop_centre": (float(cc_raw[0]), float(cc_raw[1])),
            }
            for key in _CACHED_SCALAR_FIELDS:
                rec[key] = item[key]
            restored.append(rec)
    except (KeyError, TypeError, ValueError, IndexError):
        return None
    return restored


def iter_representative_cells(
    fields: FieldCollection,
    width: int = 323,
    height: int | None = None,
    channels: ChannelSelection = "composite",
    contrast: ContrastMode = "auto",
    phase_gamma: float | None = None,
    kn_configuration: str | None = "auto",
    require_kn_match: bool = False,
    use_cache: bool = True,
) -> Iterator[RankedCell]:
    """Score and yield :class:`RankedCell` candidates across ``fields`` from best to worst.

    Per-cell selection features are cached in a SQLite database inside the local
    cache directory by default (``use_cache=True``) so subsequent calls avoid
    re-scanning TIFF images.

    :param fields: :class:`~tryptag.datasource.FieldCollection` to scan.
    :param width: Target crop width in pixels (default ``323``).
    :param height: Target crop height in pixels (default ``None``, which resolves to
        ``round(width / 2)`` = ``162`` for ``width=323``).
    :param channels: Default display channel selection for :meth:`RankedCell.open`.
    :param contrast: Default contrast scaling mode for :meth:`RankedCell.open`.
    :param phase_gamma: Optional default gamma exponent for :meth:`RankedCell.open`.
    :param kn_configuration: Desired K/N state (e.g. ``"1K1N"``, ``"2K1N"``, ``"2K2N"``),
        ``"auto"`` (default: ``"1K1N"``), or ``None`` to disable K/N preference.
    :param require_kn_match: If ``True`` and a K/N configuration is active, exclude
        cells that do not match it (raising :class:`NoCellsFoundError` if none match).
    :param use_cache: If ``True`` (default), read/write per-cell feature records in
        the on-disk SQLite selection cache.
    :raises NoCellsFoundError: If the cell line was not generated, has no fields, or
        has no usable cells.
    """
    from .datasource import CellLineStatus, NoCellsFoundError
    from .images import _validate_gamma

    if width <= 0:
        raise ValueError("`width` must be a positive integer.")
    if height is not None and height <= 0:
        raise ValueError("`height` must be a positive integer when specified.")
    if phase_gamma is not None:
        _validate_gamma(phase_gamma)

    norm_channels = _normalize_channels(channels)
    norm_contrast = _normalize_contrast(contrast)
    eff_height = int(height) if height is not None else int(round(width / 2))

    cell_line: CellLine | None = fields.cell_line
    line_desc = repr(cell_line) if cell_line is not None else "FieldCollection"

    if len(fields) == 0:
        if (
            cell_line is not None
            and cell_line.initialised
            and cell_line.status != CellLineStatus.GENERATED
        ):
            raise NoCellsFoundError(
                f"CellLine {line_desc} has status {cell_line.status.value!r} "
                "(no fields available)."
            )
        raise NoCellsFoundError(f"No fields available in {line_desc}.")

    if cell_line is None:
        first_field = next(iter(fields.values()))
        cell_line = first_field.cell_line

    classified_faint = (
        cell_line is not None
        and cell_line.initialised
        and cell_line.classified_faint is True
    )

    target_kn: str | None
    if kn_configuration is None:
        target_kn = None
    elif kn_configuration.strip().lower() == "auto":
        target_kn = "1K1N"
    else:
        target_kn = kn_configuration.strip().upper()

    can_cache = (
        use_cache
        and cell_line is not None
        and cell_line.initialised
        and len(fields) == len(cell_line.fields)
    )
    all_records: list[dict[str, Any]] | None = None

    if can_cache:
        assert cell_line is not None
        cache = cell_line.datasource.cache
        cached_raw = cache.get_representative_cells(
            gene_id=cell_line.gene_id,
            terminus=cell_line.terminus,
            width=width,
            height=eff_height,
            heuristic_version=REPRESENTATIVE_CELL_HEURISTIC_VERSION,
        )
        if cached_raw is not None:
            all_records = _deserialize_candidate_records(cached_raw, fields)

    if all_records is None:
        if can_cache:
            assert cell_line is not None
            cache = cell_line.datasource.cache
            safe_gene = cell_line.gene_id.replace("/", "_")
            lock_key = (
                f"_repcell_{safe_gene}_{cell_line.terminus}_"
                f"{width}_{eff_height}"
            )
            with cache.lock_file_name(lock_key):
                cached_raw = cache.get_representative_cells(
                    gene_id=cell_line.gene_id,
                    terminus=cell_line.terminus,
                    width=width,
                    height=eff_height,
                    heuristic_version=REPRESENTATIVE_CELL_HEURISTIC_VERSION,
                )
                if cached_raw is not None:
                    all_records = _deserialize_candidate_records(
                        cached_raw, fields
                    )
                if all_records is None:
                    computed: list[dict[str, Any]] = []
                    for field in fields.values():
                        computed.extend(
                            _evaluate_field_candidates(
                                field=field,
                                width=width,
                                height=eff_height,
                            )
                        )
                    cache.set_representative_cells(
                        gene_id=cell_line.gene_id,
                        terminus=cell_line.terminus,
                        width=width,
                        height=eff_height,
                        heuristic_version=REPRESENTATIVE_CELL_HEURISTIC_VERSION,
                        records=[
                            _serialize_candidate_record(r) for r in computed
                        ],
                    )
                    all_records = computed
        else:
            all_records = []
            for field in fields.values():
                all_records.extend(
                    _evaluate_field_candidates(
                        field=field,
                        width=width,
                        height=eff_height,
                    )
                )

    if not all_records:
        raise NoCellsFoundError(
            f"No usable segmented cells found across {len(fields)} field(s) in {line_desc}."
        )

    if require_kn_match and target_kn is not None:
        all_records = [
            r for r in all_records if r["kn_configuration"] == target_kn
        ]
        if not all_records:
            raise NoCellsFoundError(
                f"No cells matching K/N configuration {target_kn!r} found in {line_desc}."
            )

    # Population statistics across all scanned fields for representative scoring
    areas = np.array([r["area"] for r in all_records], dtype=np.float64)
    area_median = float(np.median(areas))
    mng_snrs = np.array([r["mng_snr"] for r in all_records], dtype=np.float64)
    sharpnesses = np.array([r["sharpness"] for r in all_records], dtype=np.float64)
    sharpness_median = float(np.median(sharpnesses))

    use_pop_mng_norm = len(all_records) >= 5
    mng_ref = (
        max(float(np.percentile(mng_snrs, 85.0)), 5.0)
        if use_pop_mng_norm
        else 10.0
    )

    # Faint cell lines place less weight on mNG fluorescence
    if classified_faint:
        w_iso, w_mng, w_dna, w_morph, w_focus = 0.45, 0.10, 0.25, 0.15, 0.05
    else:
        w_iso, w_mng, w_dna, w_morph, w_focus = 0.35, 0.30, 0.20, 0.10, 0.05

    ranked: list[RankedCell] = []
    for rec in all_records:
        # 1. Isolation score (crop cleanliness + neighbour distance + surround DNA cleanliness)
        crop_clean = math.exp(-float(rec["crop_other_fraction"]) / 0.02)
        dist_score = min(float(rec["min_neighbour_dist"]) / 60.0, 1.0)
        surround_clean = math.exp(-float(rec["ext_dna_ratio"]) / 0.20)
        isolation_score = (
            0.45 * crop_clean + 0.25 * dist_score + 0.30 * surround_clean
        )

        # 2. mNG score (high-percentile + mean SNR with outlier suppression)
        snr = float(rec["mng_snr"])
        if use_pop_mng_norm:
            mng_score = snr / (snr + 0.5 * mng_ref) if snr > 0.0 else 0.0
            outlier_limit = 3.0 * mng_ref
            if snr > outlier_limit:
                mng_score /= 1.0 + 0.5 * ((snr / outlier_limit) - 1.0)
        else:
            mng_score = snr / (snr + 10.0) if snr > 0.0 else 0.0

        # 3. DNA score + K/N alignment & polarity clarity
        dna_snr = float(rec["dna_peak_snr"])
        dna_snr_score = dna_snr / (dna_snr + 10.0) if dna_snr > 0.0 else 0.0
        pol_bonus = (
            1.0
            if (rec["polarity_resolved"] and rec["k_brighter_than_n"])
            else (0.5 if rec["polarity_resolved"] else 0.0)
        )
        dna_score = (
            0.55 * dna_snr_score
            + 0.25 * float(rec["kn_axis_alignment"])
            + 0.20 * pol_bonus
        )

        # 4. Morphology typicality (near cell-line median area + high mask solidity)
        log_area_ratio = math.log(
            max(float(rec["area"]), 1.0) / max(area_median, 1.0)
        )
        area_typicality = math.exp(
            -(log_area_ratio * log_area_ratio) / (2.0 * 0.45 * 0.45)
        )
        morph_score = 0.5 * area_typicality + 0.5 * float(rec["solidity"])

        # 5. Phase sharpness / focus
        sharp = float(rec["sharpness"])
        if sharpness_median > 0.0:
            focus_score = sharp / (sharp + sharpness_median)
        else:
            focus_score = 0.5

        quality_score = (
            w_iso * isolation_score
            + w_mng * mng_score
            + w_dna * dna_score
            + w_morph * morph_score
            + w_focus * focus_score
        )

        # Tier bonuses ensure non-edge, single-cell, non-touching, image-isolated, and
        # K/N-matched cells rank ahead of fallback candidates without dropping all cells.
        kn_matches = target_kn is not None and rec["kn_configuration"] == target_kn
        tier_bonus = 0.0
        if rec["inside_image"]:
            tier_bonus += 2.0
        if rec["is_single_cell"]:
            tier_bonus += 1.0
        if not rec["touches_neighbour"]:
            tier_bonus += 1.0
        if rec["isolated_in_image"]:
            tier_bonus += 1.0
        if kn_matches:
            tier_bonus += 1.0

        total_score = tier_bonus + quality_score

        metrics: dict[str, float | int | bool | str | None] = {
            "quality_score": quality_score,
            "tier_bonus": tier_bonus,
            "isolation_score": isolation_score,
            "surround_clean": surround_clean,
            "mng_score": mng_score,
            "dna_score": dna_score,
            "morph_score": morph_score,
            "focus_score": focus_score,
            "inside_image": bool(rec["inside_image"]),
            "touches_border": bool(rec["touches_border"]),
            "edge_clearance": float(rec["edge_clearance"]),
            "shares_component": bool(rec["shares_component"]),
            "body_count": int(rec["body_count"]),
            "dna_body_count": int(rec["dna_body_count"]),
            "skeleton_termini": int(rec["skeleton_termini"]),
            "skeleton_branches": int(rec["skeleton_branches"]),
            "is_single_cell": bool(rec["is_single_cell"]),
            "touches_neighbour": bool(rec["touches_neighbour"]),
            "isolated_in_image": bool(rec["isolated_in_image"]),
            "min_neighbour_dist": float(rec["min_neighbour_dist"]),
            "crop_other_fraction": float(rec["crop_other_fraction"]),
            "crop_other_pixels": int(rec["crop_other_pixels"]),
            "ext_dna_pixels": int(rec["ext_dna_pixels"]),
            "mng_snr": snr,
            "mng_peak_snr": float(rec["mng_peak_snr"]),
            "mng_mean_snr": float(rec["mng_mean_snr"]),
            "dna_peak_snr": dna_snr,
            "area": int(rec["area"]),
            "solidity": float(rec["solidity"]),
            "kn_configuration": rec["kn_configuration"],
            "kn_source": rec["kn_source"],
            "kn_matches": bool(kn_matches),
            "polarity_resolved": bool(rec["polarity_resolved"]),
            "kn_axis_alignment": float(rec["kn_axis_alignment"]),
            "classified_faint": classified_faint,
        }

        ranked.append(
            RankedCell(
                cell=rec["cell"],
                score=total_score,
                angle=float(rec["angle"]),
                crop_centre=rec["crop_centre"],
                kn_configuration=rec["kn_configuration"],
                metrics=metrics,
                default_width=width,
                default_height=height,
                default_channels=norm_channels,
                default_contrast=norm_contrast,
                default_phase_gamma=phase_gamma,
            )
        )

    ranked.sort(
        key=lambda rc: (rc.score, -rc.cell.field.index, -rc.cell.index),
        reverse=True,
    )
    return iter(ranked)
