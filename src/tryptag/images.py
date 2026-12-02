from __future__ import annotations
import io
import itertools
import logging
import math
import os
import pathlib
from typing import Any, Literal, NamedTuple
import weakref

import numpy
import scipy.ndimage  # type: ignore[import-untyped]
import skimage
from PIL import Image
import tifffile

from .cache import FileTypes
from .datasource import Field, Cell, CellLine, DataSource

logger = logging.getLogger("tryptag.images")

ChannelSelection = Literal["composite", "phase", "mng", "dna"]
ContrastMode = Literal["auto", "field", "minmax"]

VALID_CHANNELS: tuple[str, ...] = ("composite", "phase", "mng", "dna")
VALID_CONTRAST_MODES: tuple[str, ...] = ("auto", "field", "minmax")

PHASE_BG_LOWER_FACTOR: float = 0.25  # bg_med - 75%
PHASE_BG_UPPER_FACTOR: float = 1.75  # bg_med + 75%
PHASE_GAMMA_DEFAULT: float = 1.0
COMPOSITE_PHASE_ATTENUATION: float = 0.60
COMPOSITE_PHASE_SUPPRESSION: float = 0.80


def _normalize_channels(channels: str) -> ChannelSelection:
    norm = str(channels).strip().lower()
    if norm not in VALID_CHANNELS:
        raise ValueError(
            f"Invalid channels {channels!r}; expected one of "
            f"{', '.join(repr(c) for c in VALID_CHANNELS)}."
        )
    return norm  # type: ignore[return-value]


def _normalize_contrast(contrast: str) -> ContrastMode:
    norm = str(contrast).strip().lower()
    if norm not in VALID_CONTRAST_MODES:
        raise ValueError(
            f"Invalid contrast mode {contrast!r}; expected one of "
            f"{', '.join(repr(c) for c in VALID_CONTRAST_MODES)}."
        )
    return norm  # type: ignore[return-value]


def _validate_gamma(gamma: float) -> float:
    val = float(gamma)
    if not math.isfinite(val) or val <= 0.0:
        raise ValueError(
            f"`phase_gamma` must be a finite positive number, got {gamma!r}."
        )
    return val


def _scale_to_uint8(
    image: numpy.ndarray,
    cmin: float,
    cmax: float,
    gamma: float = 1.0,
) -> numpy.ndarray:
    """Scale ``image`` from ``[cmin, cmax]`` to ``uint8`` ``[0, 255]`` with optional gamma."""
    arr = numpy.asarray(image, dtype=numpy.float64)
    if arr.size == 0 or cmax <= cmin:
        return numpy.zeros(arr.shape, dtype=numpy.uint8)
    norm = numpy.clip((arr - cmin) / (cmax - cmin), 0.0, 1.0)
    if gamma != 1.0:
        norm = norm**gamma
    return numpy.clip(numpy.round(norm * 255.0), 0, 255).astype(numpy.uint8)


def _scale_phase_channel(
    phase: numpy.ndarray,
    contrast: ContrastMode,
    bg_med: float,
    field_range: ContrastRange | None,
    phase_gamma: float | None = None,
) -> numpy.ndarray:
    """Scale a phase-contrast plane using background-median bounds and optional gamma."""
    arr = numpy.asarray(phase, dtype=numpy.float64)
    if arr.size == 0:
        return numpy.zeros(arr.shape, dtype=numpy.uint8)

    if contrast == "minmax":
        if phase_gamma is not None:
            g = _validate_gamma(phase_gamma)
            return _scale_to_uint8(arr, float(arr.min()), float(arr.max()), gamma=g)
        return autocontrast(arr)

    if contrast == "field" and field_range is not None:
        g = _validate_gamma(phase_gamma) if phase_gamma is not None else 1.0
        return _scale_to_uint8(
            arr, field_range.minimum, field_range.maximum, gamma=g
        )

    eff_gamma = (
        _validate_gamma(phase_gamma)
        if phase_gamma is not None
        else PHASE_GAMMA_DEFAULT
    )
    if bg_med <= 0.0:
        return _scale_to_uint8(arr, float(arr.min()), float(arr.max()), gamma=eff_gamma)

    lo = bg_med * PHASE_BG_LOWER_FACTOR
    hi = bg_med * PHASE_BG_UPPER_FACTOR
    return _scale_to_uint8(arr, lo, hi, gamma=eff_gamma)


def _compose_rgb(
    phase: numpy.ndarray,
    mng: numpy.ndarray,
    dna: numpy.ndarray,
    contrast: ContrastMode,
) -> numpy.ndarray:
    """Blend scaled ``phase`` (grey), ``mng`` (green), and ``dna`` (magenta) into RGB ``uint8``.

    Under ``"auto"`` and ``"field"`` contrast modes, uses a colour-preserving max
    blend with strictly linear fluorescence: wherever ``mng`` or ``dna`` exceeds
    the attenuated phase plane, its exact linear intensity is preserved without
    bright-phase floor compression or hard clipping, while zero-fluorescence
    background remains identical to phase contrast.
    Under ``"minmax"``, preserves legacy additive clipping.
    """
    if contrast == "minmax":
        output = numpy.empty((phase.shape[0], phase.shape[1], 3), dtype=numpy.uint16)
        output[:, :, :] = phase[:, :, numpy.newaxis]
        output[:, :, 1] += mng
        output[:, :, [0, 2]] += dna[:, :, numpy.newaxis]
        return numpy.clip(output, 0, 255).astype(numpy.uint8)

    p_scale = COMPOSITE_PHASE_ATTENUATION if contrast == "auto" else 1.0
    p = (phase.astype(numpy.float64) / 255.0) * p_scale
    m = mng.astype(numpy.float64) / 255.0
    d = dna.astype(numpy.float64) / 255.0

    # Gently attenuate phase on opposing channels where fluorescence is strong so
    # green/magenta remain saturated rather than washing out over bright phase regions.
    s = COMPOSITE_PHASE_SUPPRESSION
    p_rb = p * (1.0 - s * m)
    p_g = p * (1.0 - s * d)

    r = numpy.maximum(p_rb, d)
    g = numpy.maximum(p_g, m)
    b = numpy.maximum(p_rb, d)
    rgb = numpy.stack((r, g, b), axis=-1)
    return numpy.clip(numpy.round(rgb * 255.0), 0, 255).astype(numpy.uint8)


def autocontrast(image: numpy.ndarray) -> numpy.ndarray:
    """
    Quick and dirty autocontrast.

    This function takes the given `image`, scales it such that the minimum
    value becomes zero and the maximum value becomes 255 and returns a uint8
    image. Safely handles empty or uniform arrays.

    :param image: numpy.ndarray, input image
    :returns: numpy.ndarray type uint8
    """
    arr = numpy.asarray(image, dtype=numpy.float64)
    if arr.size == 0:
        return numpy.zeros(arr.shape, dtype=numpy.uint8)
    cmin = float(arr.min())
    cmax = float(arr.max())
    return _scale_to_uint8(arr, cmin, cmax)


def _robust_bg_stats(
    channel: numpy.ndarray,
    cell_mask: numpy.ndarray | None = None,
) -> tuple[float, float]:
    """Compute robust background ``(median, sigma)`` from non-cell pixels.

    Uses ``1.4826 * MAD`` for ``sigma``. Subsamples large 2D fields by stride 2
    for speed while retaining >10^6 background samples on full fields.
    """
    arr = numpy.asarray(channel, dtype=numpy.float64)
    if arr.size == 0:
        return (0.0, 0.0)
    if arr.size > 65536 and arr.ndim == 2:
        sub = arr[::2, ::2]
        mask_sub = cell_mask[::2, ::2] if cell_mask is not None else None
    else:
        sub = arr
        mask_sub = cell_mask

    if mask_sub is not None:
        bg = sub[mask_sub == 0]
        if bg.size == 0:
            bg = sub.ravel()
    else:
        bg = sub.ravel()

    med = float(numpy.median(bg))
    mad = float(numpy.median(numpy.abs(bg - med)))
    sigma = 1.4826 * mad
    return (med, sigma)


def _dilate_binary_mask(mask: numpy.ndarray, radius: int) -> numpy.ndarray:
    """Dilate a 2D boolean mask by ``radius`` pixels using a circular structuring element."""
    binary = numpy.asarray(mask, dtype=bool)
    if radius <= 0 or not numpy.any(binary):
        return binary.copy()
    yy, xx = numpy.ogrid[-radius : radius + 1, -radius : radius + 1]
    struct_el = (yy * yy + xx * xx) <= (radius * radius)
    return numpy.asarray(
        scipy.ndimage.binary_dilation(binary, structure=struct_el),
        dtype=bool,
    )


def _channel_to_png_bytes(channel: numpy.ndarray) -> bytes:
    arr = numpy.ascontiguousarray(channel, dtype=numpy.uint8)
    image = Image.fromarray(arr)
    bytes_obj = io.BytesIO()
    with bytes_obj:
        image.save(bytes_obj, format="PNG")
        return bytes_obj.getvalue()


class Channel(numpy.ndarray):
    def _repr_png_(self):
        return _channel_to_png_bytes(
            autocontrast(self))


class CellImage():
    """
    CellImage object holding information on a (cropped) section of a TrypTag
    image containing a specific cell.
    """
    IMAGE_MEMBERS = [
        "phase",
        "mng",
        "dna",
        "phase_mask",
        "phase_mask_othercells",
        "dna_mask",
    ]

    phase: Channel | None = None
    mng: Channel | None = None
    dna: Channel | None = None
    phase_mask: Channel | None = None
    phase_mask_othercells: Channel | None = None
    dna_mask: Channel | None = None

    def __init__(
        self,
        cell: Cell,
        rotated: bool = False,
        width: int = 323,
        fill_centre: tuple[int, int] | None = None,
        crop_centre: tuple[float, float] | None = None,
        angle: float | None = None,
        custom_field_image: FieldImage | None = None,
        height: int | None = None,
        channels: ChannelSelection = "composite",
        contrast: ContrastMode = "auto",
        phase_gamma: float | None = None,
    ):
        """
        Initialise a CellImage object.

        :param cell: the Cell metadata object
        :param rotated: bool, whether the `CellImage` should be rotated such
            that the cell is displayed in the canonical way.
        :param width: int, if positive, width the image should be cropped to;
            if negative, padding around `phase_mask` in pixels.
        :param fill_centre: xy coordinate of the flood fill centre for the
            mask. This needs to be within the cell.
        :param crop_centre: xy coordinate of the centre of the resulting image
        :param angle: float, angle the cell subtends with the x axis
        :param custom_field_image: `FieldImage` or None, if given, the raw
            image data is taken from this `FieldImage` rather than loaded from
            the `Field`. Allows pre-processing of the images.
        :param height: Optional fixed crop height in pixels when ``width > 0``.
            Defaults to ``round(width / 2)`` when ``rotated=True`` (e.g. 162 for
            ``width=323``) and ``width`` when ``rotated=False``.
        :param channels: Display channel selection (``"composite"``, ``"phase"``,
            ``"mng"``, or ``"dna"``).
        :param contrast: Contrast scaling mode (``"auto"``, ``"field"``, or
            ``"minmax"``).
        :param phase_gamma: Optional gamma exponent for the phase-contrast channel
            (defaults to ``1.0``).
        """
        logger.debug(f"Creating cell image for {cell}.")

        if width == 0:
            raise ValueError(
                "`width` must be a nonzero integer, positive for fixed image "
                "width in pixels, negative for padding around phase_mask in "
                "pixels."
            )
        if height is not None and height <= 0:
            raise ValueError("`height` must be a positive integer when specified.")

        self.rotated = bool(rotated) if width > 0 else False
        self.channels: ChannelSelection = _normalize_channels(channels)
        self.contrast: ContrastMode = _normalize_contrast(contrast)
        self._explicit_phase_gamma: float | None = (
            _validate_gamma(phase_gamma) if phase_gamma is not None else None
        )
        self.phase_gamma: float = (
            self._explicit_phase_gamma
            if self._explicit_phase_gamma is not None
            else PHASE_GAMMA_DEFAULT
        )

        field_image = FieldImage.from_field(
            cell.field,
            custom_field_image=custom_field_image
        )
        # Hold strong reference to FieldImage as long as CellImage exists.
        # This way FieldImage._CACHE will store a weak reference to it
        # and subsequent CellImages from the same FieldImage can use
        # a cached version.
        self.field_image = field_image
        self._phase_contrast = field_image.phase_contrast
        self._mng_contrast = field_image.mng_contrast
        self._dna_contrast = field_image.dna_contrast
        self._bg_stats = field_image.background_stats()

        self.cell = cell
        if fill_centre is None:
            fill_centre = cell.wand
        if crop_centre is None:
            crop_centre = (float(cell.centre[0]), float(cell.centre[1]))
        if angle is None:
            angle = cell.angle

        self.crop_centre: tuple[float, float] = (
            float(crop_centre[0]),
            float(crop_centre[1]),
        )
        self.angle: float = float(angle)

        # define image crop function (x=col, y=row)
        def _skimage_crop(
            image: numpy.ndarray,
            x: float,
            y: float,
            w: float,
            h: float,
        ) -> numpy.ndarray:
            x0 = int(round(x))
            y0 = int(round(y))
            wi = int(round(w))
            hi = int(round(h))
            return image[y0 : y0 + hi, x0 : x0 + wi]

        assert field_image.phase_mask is not None
        phase_mask = field_image.phase_mask.copy()
        # process phase threshold image to split cell of interest from
        # neighbouring cells, nb. xy swapped in skimage arrays
        # replace existing mask pixels with value 127
        phase_mask[phase_mask == 255] = 127
        # flood fill cell of interest to 255 if seed lies on foreground
        fy, fx = int(fill_centre[1]), int(fill_centre[0])
        if (
            0 <= fy < phase_mask.shape[0]
            and 0 <= fx < phase_mask.shape[1]
            and phase_mask[fy, fx] == 127
        ):
            phase_mask = skimage.morphology.flood_fill(
                phase_mask,
                (fy, fx),
                255,
            )
        # append a copy (channels index 5), pixels if equal 127 ie. other cells
        phase_mask_othercells = (255 * (phase_mask == 127)).astype(numpy.uint8)
        # Remove other cells from phase_mask
        phase_mask[phase_mask < 255] = 0

        channels_iterator = itertools.chain(
            field_image.iter_images(copy=True),
            [
                ("phase_mask", phase_mask),  # Overwrite the original phase mask
                ("phase_mask_othercells", phase_mask_othercells),
            ],
        )
        # crop (and potentially rotate) to get cell image
        cell_channels: dict[str, numpy.ndarray] = {}
        if width < 0:
            # padding mode
            label_image = skimage.measure.label(phase_mask)
            props = skimage.measure.regionprops(label_image)
            if props:
                ymin, xmin, ymax, xmax = props[0]["bbox"]
            else:
                fallback_cy = int(round(self.crop_centre[1]))
                fallback_cx = int(round(self.crop_centre[0]))
                ymin, xmin, ymax, xmax = (
                    fallback_cy,
                    fallback_cx,
                    fallback_cy + 1,
                    fallback_cx + 1,
                )
            padding = -int(width)
            # do actual cropping
            for ch_name, channel in channels_iterator:
                if channel is None:
                    continue
                offs = 0
                if (
                    ymin - padding < 0
                    or xmin - padding < 0
                    or ymax + padding > channel.shape[0]
                    or xmax + padding > channel.shape[1]
                ):
                    pad_mode: Literal["constant", "median"] = (
                        "constant" if "mask" in ch_name else "median"
                    )
                    channel = numpy.pad(
                        channel,
                        ((padding, padding), (padding, padding)),
                        mode=pad_mode,
                    )
                    offs = padding
                cell_channels[ch_name] = channel[
                    ymin - padding + offs : ymax + padding + offs,
                    xmin - padding + offs : xmax + padding + offs,
                ].copy()
        else:
            # fixed width mode
            out_w = int(width)
            if height is not None:
                out_h = int(height)
            elif self.rotated:
                out_h = int(round(width / 2))
            else:
                out_h = out_w

            cx, cy = self.crop_centre
            if self.rotated:
                width_inter = int(math.ceil(math.hypot(out_w, out_h))) + 4
                width_inter += width_inter % 2
                half_w_inter = width_inter // 2

                for ch_name, channel in channels_iterator:
                    if channel is None:
                        continue
                    h_ch, w_ch = channel.shape[:2]
                    x_start_raw = int(round(cx - half_w_inter))
                    y_start_raw = int(round(cy - half_w_inter))
                    pad_top = max(0, -y_start_raw)
                    pad_bottom = max(0, (y_start_raw + width_inter) - h_ch)
                    pad_left = max(0, -x_start_raw)
                    pad_right = max(0, (x_start_raw + width_inter) - w_ch)

                    if pad_top or pad_bottom or pad_left or pad_right:
                        pad_mode_sq: Literal["constant", "median"] = (
                            "constant" if "mask" in ch_name else "median"
                        )
                        channel = numpy.pad(
                            channel,
                            ((pad_top, pad_bottom), (pad_left, pad_right)),
                            mode=pad_mode_sq,
                        )

                    sq = _skimage_crop(
                        channel,
                        x_start_raw + pad_left,
                        y_start_raw + pad_top,
                        width_inter,
                        width_inter,
                    ).copy()

                    # Force data type and preserve_range=True to prevent rotate
                    # from rescaling channel intensities.
                    channel_dtype = sq.dtype
                    rot = skimage.transform.rotate(
                        sq,
                        -self.angle,
                        preserve_range=True,
                    ).astype(channel_dtype)
                    if "mask" in ch_name:
                        rot = numpy.where(rot >= 128, 255, 0).astype(numpy.uint8)
                    cell_channels[ch_name] = _skimage_crop(
                        rot,
                        half_w_inter - out_w / 2.0,
                        half_w_inter - out_h / 2.0,
                        out_w,
                        out_h,
                    ).copy()
            else:
                for ch_name, channel in channels_iterator:
                    if channel is None:
                        continue
                    h_ch, w_ch = channel.shape[:2]
                    x_start_raw = int(round(cx - out_w / 2.0))
                    y_start_raw = int(round(cy - out_h / 2.0))
                    pad_top = max(0, -y_start_raw)
                    pad_bottom = max(0, (y_start_raw + out_h) - h_ch)
                    pad_left = max(0, -x_start_raw)
                    pad_right = max(0, (x_start_raw + out_w) - w_ch)

                    if pad_top or pad_bottom or pad_left or pad_right:
                        pad_mode_rect: Literal["constant", "median"] = (
                            "constant" if "mask" in ch_name else "median"
                        )
                        channel = numpy.pad(
                            channel,
                            ((pad_top, pad_bottom), (pad_left, pad_right)),
                            mode=pad_mode_rect,
                        )

                    cell_channels[ch_name] = _skimage_crop(
                        channel,
                        x_start_raw + pad_left,
                        y_start_raw + pad_top,
                        out_w,
                        out_h,
                    ).copy()

        # downstream analysis (including tryptools) allowed to assume cell
        # mask does not touch image edge, therefore set border pixels to 0
        # (may clip large cells)
        if (
            cell_channels["phase_mask"].shape[0] >= 2
            and cell_channels["phase_mask"].shape[1] >= 2
        ):
            cell_channels["phase_mask"][:, [0, -1]] = 0
            cell_channels["phase_mask"][[0, -1], :] = 0

        for channel_name, image in cell_channels.items():
            setattr(self, channel_name, image.view(Channel))

    def _scale_phase(
        self,
        contrast: ContrastMode,
        phase_gamma: float | None = None,
    ) -> numpy.ndarray:
        assert self.phase is not None
        bg_med = self._bg_stats.get(
            "phase", (float(numpy.median(self.phase)), 0.0)
        )[0]
        eff_gamma: float | None
        if phase_gamma is not None:
            eff_gamma = _validate_gamma(phase_gamma)
        elif contrast == "auto":
            eff_gamma = self.phase_gamma
        else:
            eff_gamma = self._explicit_phase_gamma
        return _scale_phase_channel(
            self.phase,
            contrast=contrast,
            bg_med=bg_med,
            field_range=self._phase_contrast,
            phase_gamma=eff_gamma,
        )

    def _scale_fluorescence(
        self,
        channel_name: Literal["mng", "dna"],
        contrast: ContrastMode,
    ) -> numpy.ndarray:
        raw = self.mng if channel_name == "mng" else self.dna
        assert raw is not None
        if contrast == "minmax":
            return autocontrast(raw)

        field_range = (
            self._mng_contrast if channel_name == "mng" else self._dna_contrast
        )
        if contrast == "field" and field_range is not None:
            return _scale_to_uint8(raw, field_range.minimum, field_range.maximum)

        arr = numpy.asarray(raw, dtype=numpy.float64)
        if arr.size == 0:
            return numpy.zeros(arr.shape, dtype=numpy.uint8)

        bg_med, bg_sigma = self._bg_stats.get(
            channel_name,
            (float(numpy.median(arr)), 0.0),
        )
        # Set black point ~2 sigma above background median to suppress camera
        # noise speckle while preserving genuine fluorescence signal.
        vmin = bg_med + (2.0 * bg_sigma if bg_sigma > 0.0 else 0.0)

        target = (
            numpy.asarray(self.phase_mask) > 0
            if self.phase_mask is not None
            else numpy.zeros(arr.shape, dtype=bool)
        )
        other = (
            numpy.asarray(self.phase_mask_othercells) > 0
            if self.phase_mask_othercells is not None
            else numpy.zeros(arr.shape, dtype=bool)
        )
        if numpy.any(target):
            region = _dilate_binary_mask(target, radius=10) & (~other)
            if not numpy.any(region):
                region = target
            vals = arr[region]
        else:
            vals = arr.ravel()

        if vals.size >= 10:
            target_hi = float(numpy.partition(vals, vals.size - 3)[vals.size - 3])
        elif vals.size > 0:
            target_hi = float(vals.max())
        else:
            target_hi = vmin

        # Noise-floor guard prevents faint/unexpressed lines from blowing up camera noise
        noise_floor = 12.0 * bg_sigma if bg_sigma > 0.0 else 0.0
        vmax = max(target_hi, vmin + noise_floor)
        if vmax <= vmin:
            return numpy.zeros(arr.shape, dtype=numpy.uint8)
        return _scale_to_uint8(arr, vmin, vmax)

    def render_array(
        self,
        channels: ChannelSelection | None = None,
        contrast: ContrastMode | None = None,
        phase_gamma: float | None = None,
    ) -> numpy.ndarray:
        """Render the cell image to a ``uint8`` NumPy array (2D greyscale or 3D RGB)."""
        ch = _normalize_channels(channels) if channels is not None else self.channels
        cm = _normalize_contrast(contrast) if contrast is not None else self.contrast

        if ch == "phase":
            return self._scale_phase(cm, phase_gamma=phase_gamma)
        if ch == "mng":
            return self._scale_fluorescence("mng", cm)
        if ch == "dna":
            return self._scale_fluorescence("dna", cm)

        phase = self._scale_phase(cm, phase_gamma=phase_gamma)
        mng = self._scale_fluorescence("mng", cm)
        dna = self._scale_fluorescence("dna", cm)
        return _compose_rgb(phase, mng, dna, cm)

    def to_pil(
        self,
        channels: ChannelSelection | None = None,
        contrast: ContrastMode | None = None,
        phase_gamma: float | None = None,
    ) -> Image.Image:
        """Render this ``CellImage`` as a ``PIL.Image.Image`` (greyscale ``'L'`` or ``'RGB'``)."""
        arr = numpy.ascontiguousarray(
            self.render_array(
                channels=channels,
                contrast=contrast,
                phase_gamma=phase_gamma,
            ),
            dtype=numpy.uint8,
        )
        return Image.fromarray(arr)

    def save(
        self,
        path: str | os.PathLike[str],
        *,
        format: str | None = None,
        channels: ChannelSelection | None = None,
        contrast: ContrastMode | None = None,
        phase_gamma: float | None = None,
        **save_kwargs: Any,
    ) -> pathlib.Path:
        """Save this ``CellImage`` to ``path`` via Pillow in any supported format (PNG, TIFF, etc.)."""
        out_path = pathlib.Path(path)
        img = self.to_pil(
            channels=channels,
            contrast=contrast,
            phase_gamma=phase_gamma,
        )
        img.save(out_path, format=format, **save_kwargs)
        return out_path

    def __repr__(self):
        string = "\n".join([str(x) for x in [
            "phase", self.phase,
            "mng", self.mng,
            "dna", self.dna,
            "phase_mask", self.phase_mask,
            "dna_mask", self.dna_mask,
            "phase_mask_othercells",
            self.phase_mask_othercells]])
        if self.cell.field.cell_line is not None:
            string += "\n" + str(self.cell.field.cell_line)
        string += "\n" + " ".join([str(x) for x in [
            "field_index =", self.cell.field.index,
            "cell_index =", self.cell.index,
            "rotated =", self.rotated,
            "channels =", self.channels]])
        return string

    def __str__(self):
        string = ""
        if self.cell.field.cell_line is not None:
            string += str(self.cell.field.cell_line)
        string += " " + " ".join([str(x) for x in [
            "field_index =", self.cell.field.index,
            "cell_index =", self.cell.index,
            "rotated =", self.rotated]])
        return string

    def _repr_png_(self) -> bytes:
        rendered = self.render_array()
        return _channel_to_png_bytes(rendered)


class ContrastRange(NamedTuple):
    minimum: float
    maximum: float


class FieldImage():
    """
    FieldImage object holding a TrypTag image belonging to a CellLine.
    """
    IMAGE_MEMBERS = [
        "phase",
        "mng",
        "dna",
        "phase_mask",
        "dna_mask",
    ]

    phase: Channel | None = None
    mng: Channel | None = None
    dna: Channel | None = None
    phase_mask: Channel | None = None
    dna_mask: Channel | None = None

    phase_contrast: ContrastRange | None = None
    mng_contrast: ContrastRange | None = None
    dna_contrast: ContrastRange | None = None

    cell_line: CellLine | None = None
    field: Field | None = None
    _field_index: int | None = None
    custom_field_image: FieldImage | None = None
    _bg_stats: dict[str, tuple[float, float]] | None = None

    _CACHE: weakref.WeakValueDictionary[
        tuple[Field, FieldImage | None], FieldImage
    ] = weakref.WeakValueDictionary()
    _last_field_image: FieldImage | None = None

    def __init__(
        self,
        phase: numpy.ndarray | None = None,
        mng: numpy.ndarray | None = None,
        dna: numpy.ndarray | None = None,
        phase_mask: numpy.ndarray | None = None,
        dna_mask: numpy.ndarray | None = None,
        cell_line: CellLine | None = None,
        field_index: int | None = None,
        phase_contrast: ContrastRange | None = None,
        mng_contrast: ContrastRange | None = None,
        dna_contrast: ContrastRange | None = None
    ):
        """
        Initialise a new FieldImage object.

        Note that this does not load data from the data source. All parameters
        are optional. This can be used to create a custom `FieldImage`.

        :param phase: phase microscopy channel
        :param mng: green (tag) fluorescence channel
        :param dna: magenta (DNA stain) fluorescence channel
        :param phase_mask: thresholded mask image for cell bodies
        :param dna_mask: thresholded mask image for DNA (nucleus and
            kinetoplast)
        :param cell_line: CellLine object this `FieldImage` belongs to
        :param field_index: int, index of the `Field` in the `CellLine`
        """
        self.phase = phase.view(Channel) if phase is not None else None
        self.mng = mng.view(Channel) if mng is not None else None
        self.dna = dna.view(Channel) if dna is not None else None
        self.phase_mask = (
            phase_mask.view(Channel) if phase_mask is not None else None)
        self.dna_mask = (
            dna_mask.view(Channel) if dna_mask is not None else None)

        self.phase_contrast = phase_contrast
        self.mng_contrast = mng_contrast
        self.dna_contrast = dna_contrast
        self._bg_stats = None

        if (cell_line is None) != (field_index is None):
            raise ValueError("need to specify both cell_line and field_index")
        elif cell_line is not None and field_index is not None:
            self.cell_line = cell_line
            self._field_index = field_index

            if cell_line.initialised:
                self.field = cell_line.fields[field_index]

    @property
    def field_index(self):
        """Index of the `Field` in the `CellLine`."""
        if self.field is not None:
            return self.field.index
        return self._field_index

    def background_stats(self) -> dict[str, tuple[float, float]]:
        """Return cached robust background ``(median, sigma)`` for ``phase``, ``mng``, and ``dna``."""
        if self._bg_stats is None:
            stats: dict[str, tuple[float, float]] = {}
            for name in ("phase", "mng", "dna"):
                plane = getattr(self, name)
                if plane is not None:
                    stats[name] = _robust_bg_stats(plane, self.phase_mask)
            self._bg_stats = stats
        return self._bg_stats

    def update(self, other: FieldImage):
        """Update this FieldImage with non-None image planes in `other`."""
        for member in self.IMAGE_MEMBERS:
            other_img: numpy.ndarray | None = getattr(other, member)
            if other_img is not None:
                setattr(self, member, other_img.copy().view(Channel))
        self._bg_stats = None

    def iter_images(self, copy: bool = False):
        """Generator over image members. Yields a tuple (name, image) per
        iteration. Makes a copy of the images first if `copy=True`.
        """
        for member in self.IMAGE_MEMBERS:
            image: numpy.ndarray | None = getattr(self, member)
            if copy and image is not None:
                image = image.copy()
            yield (member, image)

    def __repr__(self):
        string = "\n".join([str(x) for x in [
            "phase", self.phase,
            "mng", self.mng,
            "dna", self.dna,
            "phase_mask", self.phase_mask,
            "dna_mask", self.dna_mask]])
        if self.field is not None:
            string += "\n" + str(self.field.cell_line)
            string += "\n" + " ".join([str(x) for x in [
                "field_index =", self.field.index]])
        return string

    def __str__(self):
        string = ""
        if self.field is not None:
            string += str(self.field.cell_line)
            string += " " + " ".join([str(x) for x in [
                "field_index =", self.field.index]])
        return string

    def _open_image(
        self,
        datasource: DataSource,
    ):
        if self.field is None:
            raise ValueError("self.field is None")
        img_path = datasource.load_plate_file(
            self.field.cell_line.plate,
            self.field.filename(FileTypes.IMAGE),
            return_file_object=False,
        )
        contrast: dict[str, ContrastRange | None] = {
            "phase": None,
            "mng": None,
            "dna": None,
        }
        with tifffile.TiffFile(img_path) as tif:
            try:
                ij_meta = tif.imagej_metadata or {}
                channel_contrast = ij_meta["Ranges"]
                contrast = {
                    "phase": ContrastRange(
                        float(channel_contrast[0]), float(channel_contrast[1])
                    ),
                    "mng": ContrastRange(
                        float(channel_contrast[2]), float(channel_contrast[3])
                    ),
                    "dna": ContrastRange(
                        float(channel_contrast[4]), float(channel_contrast[5])
                    ),
                }
            except Exception:
                pass
            if len(tif.pages) >= 3:
                field_image = [
                    tif.asarray(0),
                    tif.asarray(1),
                    tif.asarray(2),
                ]
            else:
                arr = tif.asarray()
                field_image = [arr[0], arr[1], arr[2]]
        return field_image, contrast

    def _open_thresholded(
        self,
        datasource: DataSource,
    ):
        if self.field is None:
            raise ValueError("self.field is None")
        thr_path = datasource.load_plate_file(
            self.field.cell_line.plate,
            self.field.filename(FileTypes.THRESHOLDED),
            return_file_object=False,
        )
        field_threshold = skimage.io.imread(thr_path)
        # 'clean' the field_threshold images, ensure all pixels less than
        # 255 are set to 0
        for image in field_threshold:
            image[image < 255] = 0
        return field_threshold

    def _process(
            self,
            datasource: DataSource,
            custom_field_image: FieldImage | None = None
    ):
        image, contrast = self._open_image(datasource)
        thresholded = self._open_thresholded(datasource)

        # setup output, copying images as downstream usage may modify
        self.phase = image[0].astype("uint16", copy=True).view(Channel)
        self.mng = image[1].astype("uint32", copy=True).view(Channel)
        self.dna = image[2].astype("uint16", copy=True).view(Channel)
        self.phase_mask = thresholded[0].astype("uint8", copy=True).view(Channel)
        self.dna_mask = thresholded[1].astype("uint8", copy=True).view(Channel)
        self.phase_contrast = contrast["phase"]
        self.mng_contrast = contrast["mng"]
        self.dna_contrast = contrast["dna"]
        self._bg_stats = None

        if custom_field_image is not None:
            self.update(custom_field_image)

        # Hold a strong reference to this object in the class.
        # Makes sure that FieldImage._CACHE has the weak reference
        # for subsequent accesses to this Field Image.
        FieldImage._last_field_image = self

    @staticmethod
    def from_field(
        field: Field,
        custom_field_image: FieldImage | None = None,
    ):
        """
        Create a `FieldImage` from a given `Field` object.

        Uses channels from `custom_field_image` if given. This allows custom
        image manipulation before processing.

        :param field: `Field` metadata object
        :param custom_field_image: `FieldImage` with any custom channels
        :return: new `FieldImage` object
        """
        logger.debug(f"Loading image for field {field}...")
        try:
            field_image = FieldImage._CACHE[(field, custom_field_image)]
            logger.debug("...from cache.")
        except KeyError:
            logger.debug("...from file.")
            field_image = FieldImage()
            field_image.field = field
            field_image._process(
                field.datasource,
                custom_field_image=custom_field_image
            )

            FieldImage._CACHE[(field, custom_field_image)] = field_image
        return field_image

    def _repr_png_(self):
        phase = autocontrast(self.phase)
        mng = autocontrast(self.mng)
        dna = autocontrast(self.dna)

        output = numpy.empty(
            (phase.shape[0], phase.shape[1], 3), dtype=numpy.uint16)
        output[:, :, :] = phase[:, :, numpy.newaxis]
        output[:, :, 1] += mng
        output[:, :, [0, 2]] += dna[:, :, numpy.newaxis]
        output = numpy.clip(output, 0, 255).astype(numpy.uint8)

        return _channel_to_png_bytes(output)
