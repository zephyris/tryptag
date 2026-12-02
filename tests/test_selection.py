from __future__ import annotations

import fnmatch
import json
import math
import pathlib

import numpy as np
from PIL import Image
import pytest
import tifffile

from tryptag import (
    CellImage,
    CellLine,
    NoCellsFoundError,
    RankedCell,
    TrypTag,
)
from tryptag.cache import Cache, FileTypes
from tryptag.datasource import DataSource, Field
from tryptag.images import FieldImage


class LocalTestDataSource(DataSource):
    """Minimal offline DataSource backed by files pre-populated in a Cache."""

    def __init__(self, cache: Cache):
        super().__init__(cache)
        self.__post_init__()

    def fetch_root_file(self, filename: str) -> None:
        raise FileNotFoundError(f"Root file {filename!r} not pre-populated in cache.")

    def fetch_plate_file(self, plate: str, filename: str) -> None:
        raise FileNotFoundError(
            f"Plate file {plate}/{filename!r} not pre-populated in cache."
        )

    def glob_plate_files(self, plate: str, pattern: str) -> list[str]:
        plate_dir = self.cache.root / plate
        if not plate_dir.is_dir():
            return []
        return sorted(
            p.name
            for p in plate_dir.iterdir()
            if p.is_file() and fnmatch.fnmatch(p.name, pattern)
        )


def _paint_ellipse(
    arr: np.ndarray,
    cy: float,
    cx: float,
    ry: float,
    rx: float,
    angle_deg: float,
    value: int,
) -> np.ndarray:
    """Paint a rotated filled ellipse onto ``arr`` and return its boolean mask.

    ``angle_deg`` follows TrypTag's convention (CCW from ``+x`` in math space, so
    rotating the image by ``-angle_deg`` aligns the ``+rx`` axis with ``+x`` right).
    """
    h, w = arr.shape
    rad = math.radians(-angle_deg)
    cos_a, sin_a = math.cos(rad), math.sin(rad)
    r0 = max(0, int(math.floor(cy - max(ry, rx) - 2)))
    r1 = min(h, int(math.ceil(cy + max(ry, rx) + 2)))
    c0 = max(0, int(math.floor(cx - max(ry, rx) - 2)))
    c1 = min(w, int(math.ceil(cx + max(ry, rx) + 2)))
    yy, xx = np.mgrid[r0:r1, c0:c1]
    dy = yy - cy
    dx = xx - cx
    u = cos_a * dx + sin_a * dy
    v = -sin_a * dx + cos_a * dy
    inside = (u / rx) ** 2 + (v / ry) ** 2 <= 1.0
    sub = arr[r0:r1, c0:c1]
    sub[inside] = value
    full_mask = np.zeros_like(arr, dtype=bool)
    full_mask[r0:r1, c0:c1] = inside
    return full_mask


def _paint_disc(
    arr: np.ndarray,
    cy: float,
    cx: float,
    radius: float,
    value: int,
) -> np.ndarray:
    return _paint_ellipse(arr, cy, cx, radius, radius, 0.0, value)


def _paint_cell(
    phase: np.ndarray,
    mng: np.ndarray,
    dna: np.ndarray,
    phase_mask: np.ndarray,
    dna_mask: np.ndarray,
    *,
    cx: float,
    cy: float,
    angle_deg: float,
    rx: float = 42.0,
    ry: float = 11.0,
    mng_signal: int = 2000,
    k_count: int = 1,
    n_count: int = 1,
    paint_dna_mask: bool = True,
) -> tuple[int, int]:
    """Paint a synthetic T. brucei cell (posterior K at -u, anterior N at +u).

    Returns integer wand coordinates ``(x, y)`` inside the painted mask.
    """
    body = _paint_ellipse(phase_mask, cy, cx, ry, rx, angle_deg, 255)
    # Dark cell interior on bright phase background with strong boundary gradient
    phase[body] = np.clip(
        phase[body].astype(np.int32) - 4500, 0, 65535
    ).astype(np.uint16)

    if mng_signal > 0:
        mng[body] = (mng[body].astype(np.uint64) + mng_signal).astype(np.uint32)

    # Unit vector pointing from posterior (-u) to anterior (+u) in (row, col)
    rad = math.radians(-angle_deg)
    # Inversely, rot_c = +u maps to dc = cos(rad)*u, dr = sin(rad)*u
    ux = math.cos(rad)
    uy = math.sin(rad)

    # Paint kinetoplast(s) on posterior side (-u)
    k_offsets = [-24.0] if k_count == 1 else [-32.0, -14.0][:k_count]
    for off in k_offsets:
        kr = cy + uy * off
        kc = cx + ux * off
        k_spot = _paint_disc(dna, kr, kc, 3.5, 14000)
        if paint_dna_mask:
            dna_mask[k_spot] = 255

    # Paint nucleus(i) on anterior/central side (+u)
    n_offsets = [12.0] if n_count == 1 else [4.0, 28.0][:n_count]
    for off in n_offsets:
        nr = cy + uy * off
        nc = cx + ux * off
        n_spot = _paint_disc(dna, nr, nc, 7.5, 9000)
        if paint_dna_mask:
            dna_mask[n_spot] = 255

    return (int(round(cx)), int(round(cy)))


def _write_field_files(
    plate_dir: pathlib.Path,
    stem: str,
    field_index: int,
    phase: np.ndarray,
    mng: np.ndarray,
    dna: np.ndarray,
    phase_mask: np.ndarray,
    dna_mask: np.ndarray,
    rois: list[tuple[int, tuple[int, int], tuple[float, float], tuple[float, float], float]],
) -> None:
    plate_dir.mkdir(parents=True, exist_ok=True)
    base = f"{stem}{field_index + 1}"

    img_stack = np.stack(
        [
            phase.astype(np.uint16),
            mng.astype(np.uint32),
            dna.astype(np.uint16),
        ],
        axis=0,
    )
    tifffile.imwrite(
        plate_dir / f"{base}{FileTypes.IMAGE}",
        img_stack,
        photometric="minisblack",
    )

    thr_stack = np.stack(
        [
            phase_mask.astype(np.uint8),
            dna_mask.astype(np.uint8),
        ],
        axis=0,
    )
    tifffile.imwrite(
        plate_dir / f"{base}{FileTypes.THRESHOLDED}",
        thr_stack,
        photometric="minisblack",
    )

    lines = ["index\twand_x\twand_y\tcentre_x\tcentre_y\textent_w\textent_h\tangle\n"]
    for idx, wand, centre, extent, angle in rois:
        lines.append(
            f"{idx}\t{wand[0]}\t{wand[1]}\t{centre[0]:.2f}\t{centre[1]:.2f}\t"
            f"{extent[0]:.2f}\t{extent[1]:.2f}\t{angle:.2f}\n"
        )
    (plate_dir / f"{base}{FileTypes.CELL_ROIS}").write_text("".join(lines), encoding="utf-8")


@pytest.fixture()
def synthetic_tryptag(tmp_path: pathlib.Path) -> TrypTag:
    FieldImage._CACHE.clear()
    cache = Cache(str(tmp_path / "cache"))

    # Minimal ontology
    ontology = {
        "localisation": [
            {
                "name": "cytoplasm",
                "comment": "Cytoplasm",
                "synonyms": [],
            }
        ]
    }
    cache.file_path("localisation_ontology.json").write_text(
        json.dumps(ontology),
        encoding="utf-8",
    )

    # Localisations TSV with 3 genes:
    # - Tb927.10.0001: N generated (2 fields), C tagging attempted (0 fields)
    # - Tb927.10.0002: N generated & classified_faint=TRUE (1 field with empty dna_mask -> DoG fallback)
    # - Tb927.10.0003: N generated (1 field with empty phase_mask -> NoCellsFoundError)
    headers = [
        "Gene ID",
        "Gene aliases",
        "927 ortholog",
        "N status",
        "N plate and well",
        "N primer F",
        "N primer R",
        "N localisation",
        "N fainter than parental",
        "N classified as faint",
        "C status",
        "C plate and well",
        "C primer F",
        "C primer R",
        "C localisation",
        "C fainter than parental",
        "C classified as faint",
    ]
    rows = [
        [
            "Tb927.10.0001", "", "Tb927.10.0001",
            "cell line generated", "P1 A1", "PF1", "PR1", "cytoplasm", "FALSE", "FALSE",
            "tagging attempted", "P1 A2", "PF2", "PR2", "", "", "",
        ],
        [
            "Tb927.10.0002", "", "Tb927.10.0002",
            "cell line generated", "P1 B1", "PF3", "PR3", "cytoplasm", "TRUE", "TRUE",
            "not attempted", "", "", "", "", "", "",
        ],
        [
            "Tb927.10.0003", "", "Tb927.10.0003",
            "cell line generated", "P1 C1", "PF4", "PR4", "cytoplasm", "FALSE", "FALSE",
            "not attempted", "", "", "", "", "", "",
        ],
    ]
    tsv_text = "\n".join("\t".join(r) for r in [headers, *rows]) + "\n"
    cache.file_path("localisations.tsv").write_text(tsv_text, encoding="utf-8")

    rng = np.random.default_rng(42)
    h, w = 1000, 1000
    plate_dir = cache.root / "P1"

    def _blank_field() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        phase = np.clip(
            rng.normal(20000.0, 120.0, size=(h, w)), 0, 65535
        ).astype(np.uint16)
        mng = np.clip(
            rng.normal(500.0, 15.0, size=(h, w)), 0, 65535
        ).astype(np.uint32)
        dna = np.clip(
            rng.normal(400.0, 15.0, size=(h, w)), 0, 65535
        ).astype(np.uint16)
        phase_mask = np.zeros((h, w), dtype=np.uint8)
        dna_mask = np.zeros((h, w), dtype=np.uint8)
        return phase, mng, dna, phase_mask, dna_mask

    # --- Gene 1, Field 0: 6 candidate cells ---
    phase, mng, dna, phase_mask, dna_mask = _blank_field()
    rois_f0 = []
    # Cell 0: near image edge (fails inside_image for 323x162 crop)
    w0 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=90, cy=90, angle_deg=0.0, mng_signal=4000)
    rois_f0.append((0, w0, (90.0, 90.0), (84.0, 22.0), 0.0))
    # Cell 1 & Cell 2: overlapping / merged connected component in phase_mask
    w1 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=350, cy=250, angle_deg=0.0, mng_signal=5000)
    w2 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=380, cy=262, angle_deg=15.0, mng_signal=5000)
    rois_f0.append((1, w1, (350.0, 250.0), (84.0, 22.0), 0.0))
    rois_f0.append((2, w2, (380.0, 262.0), (84.0, 22.0), 15.0))
    # Cell 3: clean isolated 1K1N with moderate mNG
    w3 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=750, cy=250, angle_deg=25.0, mng_signal=1200)
    rois_f0.append((3, w3, (750.0, 250.0), (84.0, 22.0), 25.0))
    # Cell 4: clean isolated 1K1N with ZERO mNG signal (camera noise only)
    w4 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=280, cy=720, angle_deg=-20.0, mng_signal=0)
    rois_f0.append((4, w4, (280.0, 720.0), (84.0, 22.0), -20.0))
    # Cell 5: clean isolated 2K1N cell
    w5 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=730, cy=730, angle_deg=10.0, mng_signal=3000, k_count=2, n_count=1)
    rois_f0.append((5, w5, (730.0, 730.0), (84.0, 22.0), 10.0))
    _write_field_files(
        plate_dir, "Tb927.10.0001_4_N_", 0, phase, mng, dna, phase_mask, dna_mask, rois_f0
    )

    # --- Gene 1, Field 1: winning cell (with 180-deg inverted ROI angle) + cluttered cell ---
    phase, mng, dna, phase_mask, dna_mask = _blank_field()
    rois_f1 = []
    # Cell 0: painted at angle=+35 deg (K posterior at -u, N anterior at +u),
    # but _roisCells.txt stores angle=35+180=215 deg (inverted!) to verify K->N flip.
    w10 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=500, cy=320, angle_deg=35.0, mng_signal=3500)
    rois_f1.append((0, w10, (500.0, 320.0), (84.0, 22.0), 215.0))
    # Cell 1: bright mNG, but unmasked external DNA clump inside crop footprint
    w11 = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=500, cy=720, angle_deg=0.0, mng_signal=4500)
    _paint_disc(dna, 720, 580, 18.0, 12000)
    rois_f1.append((1, w11, (500.0, 720.0), (84.0, 22.0), 0.0))
    _write_field_files(
        plate_dir, "Tb927.10.0001_4_N_", 1, phase, mng, dna, phase_mask, dna_mask, rois_f1
    )

    # --- Gene 2 (faint line), Field 0: empty dna_mask to test DoG+Otsu fallback ---
    phase, mng, dna, phase_mask, dna_mask = _blank_field()
    w20 = _paint_cell(
        phase, mng, dna, phase_mask, dna_mask,
        cx=500, cy=500, angle_deg=40.0, mng_signal=120, paint_dna_mask=False,
    )
    _write_field_files(
        plate_dir, "Tb927.10.0002_4_N_", 0, phase, mng, dna, phase_mask, dna_mask,
        [(0, w20, (500.0, 500.0), (84.0, 22.0), 220.0)],
    )

    # --- Gene 3, Field 0: empty phase_mask (0 usable cells) ---
    phase, mng, dna, phase_mask, dna_mask = _blank_field()
    _write_field_files(
        plate_dir, "Tb927.10.0003_4_N_", 0, phase, mng, dna, phase_mask, dna_mask,
        [(0, (500, 500), (500.0, 500.0), (84.0, 22.0), 0.0)],
    )

    ds = LocalTestDataSource(cache)
    return TrypTag(datasource=ds)


def test_representative_selection_orientation_channels_and_save(
    synthetic_tryptag: TrypTag,
    tmp_path: pathlib.Path,
) -> None:
    tt = synthetic_tryptag

    # 1. High-level API works with (gene_id, terminus), uninitialised CellLine, and initialised CellLine
    rep_from_str = tt.representative_cell_image("Tb927.10.0001", "N")
    rep_from_uninit = tt.representative_cell_image(CellLine("Tb927.10.0001", "n"))
    cell_line = tt.gene_list["Tb927.10.0001"].N
    rep_from_cl = cell_line.representative_cell_image()

    for rep in (rep_from_str, rep_from_uninit, rep_from_cl):
        assert isinstance(rep, CellImage)
        # Field 1, Cell 0 should win (isolated, in-bounds, 1K1N, strong mNG)
        assert rep.cell.field.index == 1
        assert rep.cell.index == 0
        assert rep.phase is not None
        assert rep.phase.shape == (162, 323)
        assert rep.rotated is True

    # Verify canonical T. brucei orientation:
    # - cell body aligned horizontally (width > height) and centered
    # - posterior kinetoplast (brightest DNA peak) on the LEFT, anterior nucleus on the RIGHT
    assert rep_from_str.phase_mask is not None
    assert rep_from_str.dna is not None
    ys, xs = np.nonzero(np.asarray(rep_from_str.phase_mask) > 0)
    assert int(xs.max() - xs.min()) > int(ys.max() - ys.min())
    assert abs(float(xs.mean()) - 0.5 * 323.0) < 5.0

    dna_arr = np.asarray(rep_from_str.dna, dtype=np.float64)
    k_r, k_c = np.unravel_index(int(np.argmax(dna_arr)), dna_arr.shape)
    assert k_c < 323 // 2, f"Expected kinetoplast on left (<161), got col={k_c}"

    # Verify nucleus (bright DNA pixels on the right half) exists right of center
    right_dna = dna_arr[:, 323 // 2 :]
    assert float(right_dna.max()) > 5000.0

    # 2. Custom height, channel selection, PIL conversion, and Pillow save
    rep_mng = tt.representative_cell_image(
        "Tb927.10.0001", "N", width=280, height=120, channels="mng"
    )
    assert rep_mng.phase is not None
    assert rep_mng.phase.shape == (120, 280)
    assert rep_mng.channels == "mng"
    pil_mng = rep_mng.to_pil()
    assert pil_mng.mode == "L"
    assert pil_mng.size == (280, 120)

    pil_comp = rep_from_str.to_pil()
    assert pil_comp.mode == "RGB"
    assert pil_comp.size == (323, 162)

    png_bytes = rep_from_str._repr_png_()
    assert png_bytes[:8] == b"\x89PNG\r\n\x1a\n"

    png_path = tmp_path / "rep.png"
    tif_path = tmp_path / "rep.tif"
    rep_from_str.save(png_path)
    rep_mng.save(tif_path)
    with Image.open(png_path) as im_png:
        assert im_png.size == (323, 162)
        assert im_png.mode == "RGB"
    with Image.open(tif_path) as im_tif:
        assert im_tif.size == (280, 120)
        assert im_tif.mode == "L"

    with pytest.raises(ValueError):
        tt.representative_cell_image("Tb927.10.0001", "N", channels="invalid")  # type: ignore[call-overload]

    with pytest.raises(TypeError):
        tt.representative_cell_image(CellLine("Tb927.10.0001", "N"), "N")  # type: ignore[call-overload]

    with pytest.raises(ValueError):
        tt.representative_cell_image("Tb927.10.0001")  # type: ignore[call-overload]


def test_iter_representative_cells_scoring_and_filters(
    synthetic_tryptag: TrypTag,
) -> None:
    tt = synthetic_tryptag
    cell_line = tt.gene_list["Tb927.10.0001"].N

    ranked = list(cell_line.fields.iter_representative_cells())
    assert len(ranked) == 8
    assert isinstance(ranked[0], RankedCell)
    assert ranked[0].cell.field.index == 1
    assert ranked[0].cell.index == 0
    assert ranked[0].kn_configuration == "1K1N"
    assert ranked[0].metrics["kn_source"] == "dna_mask"

    scores = [rc.score for rc in ranked]
    assert scores == sorted(scores, reverse=True)

    # Merged / touching cells (field 0, cells 1 & 2) flagged as sharing component
    by_id = {(rc.cell.field.index, rc.cell.index): rc for rc in ranked}
    assert by_id[(0, 1)].metrics["shares_component"] is True
    assert by_id[(0, 1)].metrics["touches_neighbour"] is True
    assert by_id[(0, 2)].metrics["shares_component"] is True

    # Edge cell (field 0, cell 0) flagged outside image
    assert by_id[(0, 0)].metrics["inside_image"] is False

    # External unmasked DNA clutter (field 1, cell 1) flagged as not isolated
    assert by_id[(1, 1)].metrics["isolated_in_image"] is False

    # K/N filter: requesting 2K1N selects field 0, cell 5
    ranked_2k1n = list(
        tt.iter_representative_cells(
            cell_line, kn_configuration="2K1N", require_kn_match=True
        )
    )
    assert len(ranked_2k1n) == 1
    assert ranked_2k1n[0].cell.field.index == 0
    assert ranked_2k1n[0].cell.index == 5

    # Auto contrast noise-floor guard keeps pure camera noise dark on zero-mNG cell
    zero_mng_img = by_id[(0, 4)].open(channels="mng")
    auto_arr = zero_mng_img.render_array(channels="mng", contrast="auto")
    minmax_arr = zero_mng_img.render_array(channels="mng", contrast="minmax")
    assert int(np.percentile(auto_arr, 99.0)) < 100
    assert int(minmax_arr.max()) == 255


def test_dog_otsu_fallback_and_faint_flag_parsing(
    synthetic_tryptag: TrypTag,
) -> None:
    tt = synthetic_tryptag

    g1_n = tt.gene_list["Tb927.10.0001"].N
    assert g1_n.classified_faint is False
    assert g1_n.fainter_than_parental is False

    g1_c = tt.gene_list["Tb927.10.0001"].C
    assert g1_c.classified_faint is None

    g2_n = tt.gene_list["Tb927.10.0002"].N
    assert g2_n.classified_faint is True
    assert g2_n.fainter_than_parental is True

    # Field 0 of Gene 2 has an all-zero dna_mask -> DoG + Otsu fallback resolves 1K1N & flips 180 deg
    ranked = list(g2_n.iter_representative_cells())
    assert len(ranked) == 1
    rc = ranked[0]
    assert rc.kn_configuration == "1K1N"
    assert rc.metrics["kn_source"] == "dog_otsu"
    assert rc.metrics["classified_faint"] is True
    assert rc.metrics["polarity_resolved"] is True
    assert abs((rc.angle - 40.0 + 180.0) % 360.0 - 180.0) < 1.0


def test_cell_image_custom_angle_fix_and_no_cells_found(
    synthetic_tryptag: TrypTag,
) -> None:
    tt = synthetic_tryptag
    cell_line = tt.gene_list["Tb927.10.0001"].N

    # Verify custom angle actually overrides cell.angle in CellImage (regression test)
    img_default = tt.open_cell(cell_line, 1, 0, rotate=True, angle=35.0)
    img_flipped = tt.open_cell(cell_line, 1, 0, rotate=True, angle=215.0)
    assert img_default.dna is not None and img_flipped.dna is not None
    c_def = int(np.unravel_index(int(np.argmax(img_default.dna)), img_default.dna.shape)[1])
    c_flip = int(np.unravel_index(int(np.argmax(img_flipped.dna)), img_flipped.dna.shape)[1])
    assert c_def < 161
    assert c_flip > 161

    # NoCellsFoundError checks
    assert issubclass(NoCellsFoundError, ValueError)
    with pytest.raises(NoCellsFoundError):
        # C-terminus was tagging attempted (not generated -> 0 fields)
        tt.representative_cell_image("Tb927.10.0001", "C")
    with pytest.raises(NoCellsFoundError):
        # Gene 3 has an empty phase_mask (0 usable cells)
        tt.representative_cell_image("Tb927.10.0003", "N")
    with pytest.raises(NoCellsFoundError):
        cell_line.representative_cell_image(kn_configuration="3K3N", require_kn_match=True)


def test_cell_image_cropping_and_rendering_modes(
    synthetic_tryptag: TrypTag,
) -> None:
    tt = synthetic_tryptag
    cell_line = tt.gene_list["Tb927.10.0001"].N
    field = cell_line.fields[1]
    field_img = field.open()
    assert isinstance(field_img, FieldImage)

    # Unrotated custom width & height
    rect_img = tt.open_cell(cell_line, 1, 0, width=200, height=110, rotate=False, channels="phase")
    assert rect_img.phase is not None
    assert rect_img.phase.shape == (110, 200)
    assert rect_img.render_array().shape == (110, 200)
    assert rect_img.render_array(channels="dna", contrast="minmax").shape == (110, 200)
    assert rect_img.render_array(channels="composite", contrast="field").shape == (110, 200, 3)

    # Negative width padding mode via Cell.open()
    padded = field.cells[0].open(width=-16, rotate=True)
    assert padded.rotated is False
    assert padded.phase_mask is not None
    assert padded.phase_mask.shape[0] > 32
    assert padded.phase_mask.shape[1] > 32


def test_merged_doublets_demoted_for_2k2n_selection(
    tmp_path: pathlib.Path,
) -> None:
    """Two touching 1K1N cells merged into one phase_mask component must lose to a single 2K2N cell."""
    FieldImage._CACHE.clear()
    cache = Cache(str(tmp_path / "cache_doublets"))
    cache.file_path("localisation_ontology.json").write_text(
        json.dumps({"localisation": [{"name": "cytoplasm", "comment": "", "synonyms": []}]}),
        encoding="utf-8",
    )
    headers = [
        "Gene ID", "Gene aliases", "927 ortholog",
        "N status", "N plate and well", "N primer F", "N primer R",
        "N localisation", "N fainter than parental", "N classified as faint",
        "C status", "C plate and well", "C primer F", "C primer R",
        "C localisation", "C fainter than parental", "C classified as faint",
    ]
    rows = [[
        "Tb927.20.0001", "", "Tb927.20.0001",
        "cell line generated", "P2 A1", "PF", "PR", "cytoplasm", "FALSE", "FALSE",
        "not attempted", "", "", "", "", "", "",
    ]]
    cache.file_path("localisations.tsv").write_text(
        "\n".join("\t".join(r) for r in [headers, *rows]) + "\n",
        encoding="utf-8",
    )

    rng = np.random.default_rng(7)
    h, w = 1000, 1000
    phase = np.clip(rng.normal(20000.0, 100.0, size=(h, w)), 0, 65535).astype(np.uint16)
    mng = np.clip(rng.normal(500.0, 15.0, size=(h, w)), 0, 65535).astype(np.uint32)
    dna = np.clip(rng.normal(400.0, 15.0, size=(h, w)), 0, 65535).astype(np.uint16)
    phase_mask = np.zeros((h, w), dtype=np.uint8)
    dna_mask = np.zeros((h, w), dtype=np.uint8)

    rois = []
    # Cell 0: Bright tip-to-tip doublet (two 1K1N cells joined by a thin 4px flagellum bridge -> 1 ROI, 2K2N)
    w_tip = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=260, cy=250, angle_deg=0.0, mng_signal=5000)
    _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=390, cy=250, angle_deg=180.0, mng_signal=5000)
    phase_mask[248:252, 295:355] = 255  # 4px thin flagellum bridge connecting the two bodies
    phase[248:252, 295:355] = 15500
    rois.append((0, w_tip, (325.0, 250.0), (210.0, 22.0), 0.0))

    # Cell 1: Bright crossing X-shaped doublet (two 1K1N cells crossing bodies at 90 deg -> 1 ROI, 2K2N)
    w_cross = _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=720, cy=280, angle_deg=0.0, mng_signal=5000)
    _paint_cell(phase, mng, dna, phase_mask, dna_mask, cx=720, cy=280, angle_deg=90.0, mng_signal=5000)
    rois.append((1, w_cross, (720.0, 280.0), (84.0, 84.0), 0.0))

    # Cell 2: Genuine single dividing 2K2N cell (moderate mNG, single unbranched body)
    w_single = _paint_cell(
        phase, mng, dna, phase_mask, dna_mask,
        cx=500, cy=700, angle_deg=15.0, rx=52.0, ry=13.0,
        mng_signal=2000, k_count=2, n_count=2,
    )
    rois.append((2, w_single, (500.0, 700.0), (104.0, 26.0), 15.0))

    _write_field_files(
        cache.root / "P2", "Tb927.20.0001_4_N_", 0,
        phase, mng, dna, phase_mask, dna_mask, rois,
    )

    tt = TrypTag(datasource=LocalTestDataSource(cache))
    ranked_2k2n = list(
        tt.iter_representative_cells(
            "Tb927.20.0001", "N", kn_configuration="2K2N", require_kn_match=True
        )
    )
    assert len(ranked_2k2n) == 3
    by_idx = {rc.cell.index: rc for rc in ranked_2k2n}

    # Tip-to-tip doublet caught by EDT body count
    assert by_idx[0].metrics["body_count"] == 2
    assert by_idx[0].metrics["dna_body_count"] == 2
    assert by_idx[0].metrics["is_single_cell"] is False

    # Crossing X doublet caught by skeleton topology
    cross_term = by_idx[1].metrics["skeleton_termini"]
    cross_br = by_idx[1].metrics["skeleton_branches"]
    assert isinstance(cross_term, int) and isinstance(cross_br, int)
    assert cross_term > 2 or cross_br > 0
    assert by_idx[1].metrics["is_single_cell"] is False

    # Genuine single 2K2N cell passes both checks and ranks #1 despite lower mNG
    assert by_idx[2].metrics["body_count"] == 1
    assert by_idx[2].metrics["dna_body_count"] == 1
    assert by_idx[2].metrics["skeleton_termini"] == 2
    assert by_idx[2].metrics["skeleton_branches"] == 0
    assert by_idx[2].metrics["is_single_cell"] is True
    assert ranked_2k2n[0].cell.index == 2


def test_phase_background_bounds_gamma_and_max_blend(
    synthetic_tryptag: TrypTag,
) -> None:
    from tryptag.images import (
        COMPOSITE_PHASE_ATTENUATION,
        PHASE_BG_LOWER_FACTOR,
        PHASE_BG_UPPER_FACTOR,
        _compose_rgb,
    )

    tt = synthetic_tryptag
    rep = tt.representative_cell_image("Tb927.10.0001", "N")
    assert rep.phase_gamma == pytest.approx(1.0)
    assert rep.phase_mask is not None

    # Background median maps to ((1.0 - lo) / (hi - lo)) * 255 = 127.5 in phase,
    # and 127.5 * 0.60 = 76.5 in composite under "auto" contrast.
    expected_ph_bg = (
        (1.0 - PHASE_BG_LOWER_FACTOR)
        / (PHASE_BG_UPPER_FACTOR - PHASE_BG_LOWER_FACTOR)
    ) * 255.0
    bg_mask = np.asarray(rep.phase_mask) == 0
    ph_bg = float(np.median(rep.render_array("phase")[bg_mask]))
    comp_bg = float(np.median(rep.render_array("composite")[bg_mask, 0]))
    assert ph_bg == pytest.approx(expected_ph_bg, abs=3.0)
    assert comp_bg == pytest.approx(
        expected_ph_bg * COMPOSITE_PHASE_ATTENUATION, abs=4.0
    )

    # Explicit phase_gamma override brightens midtones for gamma < 1.0
    ph_g06 = float(
        np.median(rep.render_array("phase", phase_gamma=0.6)[bg_mask])
    )
    assert ph_g06 > ph_bg + 20.0

    # phase_gamma passed through representative_cell_image / open_cell
    rep_g = tt.representative_cell_image(
        "Tb927.10.0001", "N", phase_gamma=0.75
    )
    assert rep_g.phase_gamma == pytest.approx(0.75)
    opened_g = tt.open_cell(
        tt.gene_list["Tb927.10.0001"].N, 1, 0, phase_gamma=0.75
    )
    assert opened_g.phase_gamma == pytest.approx(0.75)

    # Validation rejects non-positive or non-finite phase_gamma
    for bad_gamma in (0.0, -0.5, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            rep.render_array("phase", phase_gamma=bad_gamma)
        with pytest.raises(ValueError):
            tt.representative_cell_image(
                "Tb927.10.0001", "N", phase_gamma=bad_gamma
            )

    # Colour-preserving max compositing preserves strictly linear fluorescence
    ph_test = np.array([[200, 200, 200]], dtype=np.uint8)
    mng_test = np.array([[0, 150, 220]], dtype=np.uint8)
    dna_test = np.array([[0, 0, 0]], dtype=np.uint8)
    rgb_auto = _compose_rgb(ph_test, mng_test, dna_test, "auto")
    # Zero-fluorescence background equals 0.60 * phase (120) across R, G, B
    assert rgb_auto[0, 0].tolist() == [120, 120, 120]
    # Wherever mNG > 0.60 * phase, G equals mNG strictly linearly while suppressing R/B
    assert int(rgb_auto[0, 1, 1]) == 150
    assert int(rgb_auto[0, 2, 1]) == 220
    assert int(rgb_auto[0, 2, 0]) < int(rgb_auto[0, 1, 0])

    # Legacy additive clipping preserved under "minmax"
    rgb_minmax = _compose_rgb(ph_test, mng_test, dna_test, "minmax")
    assert rgb_minmax[0, 0].tolist() == [200, 200, 200]
    assert rgb_minmax[0, 1].tolist() == [200, 255, 200]


def test_representative_cell_sqlite_cache(
    synthetic_tryptag: TrypTag,
) -> None:
    from unittest import mock

    from tryptag.selection import REPRESENTATIVE_CELL_HEURISTIC_VERSION

    tt = synthetic_tryptag
    cache = tt.datasource.cache
    db_path = cache.root / "_representative_cells.sqlite"

    # Lazy DB creation: DB does not exist before selection is called
    assert not db_path.exists()
    assert cache.clear_representative_cells() == 0
    assert not db_path.exists()

    # Cold run populates cache for gene 1 (2 fields) and gene 3 (empty mask -> [])
    cold_ranked = list(tt.iter_representative_cells("Tb927.10.0001", "N"))
    assert db_path.is_file()
    with pytest.raises(NoCellsFoundError):
        tt.representative_cell_image("Tb927.10.0003", "N")

    # Warm TrypTag instance sharing the same cache directory
    FieldImage._CACHE.clear()
    tt_warm = TrypTag(datasource=LocalTestDataSource(Cache(cache.root)))
    loaded_fields: list[int] = []
    orig_from_field = FieldImage.from_field

    def _spy_from_field(
        field: Field, custom_field_image: FieldImage | None = None
    ) -> FieldImage:
        loaded_fields.append(field.index)
        return orig_from_field(field, custom_field_image=custom_field_image)

    with mock.patch.object(FieldImage, "from_field", side_effect=_spy_from_field):
        # 1. Cache hit: iter_representative_cells reads 0 TIFFs & matches cold ranking
        warm_ranked = list(
            tt_warm.iter_representative_cells("Tb927.10.0001", "N")
        )
        assert loaded_fields == []
        assert [
            (rc.cell.field.index, rc.cell.index) for rc in warm_ranked
        ] == [(rc.cell.field.index, rc.cell.index) for rc in cold_ranked]
        assert warm_ranked[0].score == pytest.approx(
            cold_ranked[0].score, abs=1e-6
        )

        # 2. Re-ranking with different kn_configuration is also a 0-TIFF cache hit
        warm_2k1n = list(
            tt_warm.iter_representative_cells(
                "Tb927.10.0001",
                "N",
                kn_configuration="2K1N",
                require_kn_match=True,
            )
        )
        assert loaded_fields == []
        assert [(rc.cell.field.index, rc.cell.index) for rc in warm_2k1n] == [
            (0, 5)
        ]

        # 3. Empty-mask cell line was cached as [] and immediately raises with 0 TIFF reads
        with pytest.raises(NoCellsFoundError):
            tt_warm.representative_cell_image("Tb927.10.0003", "N")
        assert loaded_fields == []

        # 4. Materializing winning CellImage opens ONLY the winning field (field 1, not 0)
        warm_img = tt_warm.representative_cell_image("Tb927.10.0001", "N")
        assert warm_img.cell.field.index == 1
        assert warm_img.cell.index == 0
        assert loaded_fields == [1]

        # 5. use_cache=False forces re-scanning both fields
        loaded_fields.clear()
        _ = list(
            tt_warm.iter_representative_cells(
                "Tb927.10.0001", "N", use_cache=False
            )
        )
        assert sorted(loaded_fields) == [0, 1]

        # 6. Heuristic version mismatch invalidates cached entry automatically
        loaded_fields.clear()
        warm_cache = tt_warm.datasource.cache
        warm_cache.set_representative_cells(
            "Tb927.10.0001",
            "N",
            323,
            162,
            heuristic_version=REPRESENTATIVE_CELL_HEURISTIC_VERSION - 1,
            records=[],
        )
        refreshed = list(
            tt_warm.iter_representative_cells("Tb927.10.0001", "N")
        )
        assert sorted(loaded_fields) == [0, 1]
        assert len(refreshed) == 8

        # 7. clear_representative_cells removes single cell line or all entries
        removed_one = warm_cache.clear_representative_cells(
            gene_id="Tb927.10.0001", terminus="n"
        )
        assert removed_one == 1
        loaded_fields.clear()
        _ = list(tt_warm.iter_representative_cells("Tb927.10.0001", "N"))
        assert sorted(loaded_fields) == [0, 1]

        removed_all = warm_cache.clear_representative_cells()
        assert removed_all >= 2
        assert warm_cache.clear_representative_cells() == 0



