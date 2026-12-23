"""Read a DICOM series and save copies with a new window."""

from pathlib import Path

import numpy as np
import pydicom
from pydicom.errors import InvalidDicomError
from pydicom.uid import generate_uid

from .core import WindowError


def read_series(paths):
    """Return [(relative output path, dataset), ...] for files and/or folders."""
    files = {}
    for path in map(Path, paths):
        if path.is_dir():
            found = [(p, p.relative_to(path)) for p in sorted(path.rglob("*")) if p.is_file()]
        elif path.is_file():
            found = [(path, Path(path.name))]
        else:
            raise WindowError(f"No such file or folder: {path}")
        for source, relative in found:
            try:
                dataset = pydicom.dcmread(source)
            except InvalidDicomError:
                if path.is_dir():
                    continue  # folders often hold other files too
                raise WindowError(f"Not a DICOM file: {source}") from None
            if "PixelData" not in dataset:
                if path.is_dir():
                    continue
                raise WindowError(f"No image in {source}")
            if relative in files:
                raise WindowError(f"Two input files are both named {relative}.")
            files[relative] = dataset

    if not files:
        raise WindowError("No DICOM images found.")
    series = {}
    for dataset in files.values():
        series[dataset.get("SeriesInstanceUID")] = dataset.get("SeriesDescription", "")
    if len(series) > 1:
        names = ", ".join(f"'{name}'" for name in series.values())
        raise WindowError(f"The input holds {len(series)} series ({names}). Pass one at a time.")
    return list(files.items())


def intensities(dataset):
    """Flat array of the rescaled pixel values, without pixels declared as padding.

    WL and WW refer to the rescaled values.
    """
    if "SharedFunctionalGroupsSequence" in dataset:
        raise WindowError("Enhanced (multi-frame) DICOM is not supported. Convert it to classic DICOM.")
    if dataset.get("SamplesPerPixel", 1) != 1:
        raise WindowError("Color images are not supported.")
    try:
        pixels = dataset.pixel_array
    except (RuntimeError, NotImplementedError, AttributeError, ValueError) as error:
        raise WindowError(
            f"Cannot decode the image: {error}\n"
            'For compressed DICOM, install the decoders: pip install "pylibjpeg[all]"'
        ) from error
    padding = dataset.get("PixelPaddingValue")
    if padding is not None:
        limit = dataset.get("PixelPaddingRangeLimit")
        low, high = sorted((padding, padding if limit is None else limit))
        pixels = pixels[(pixels < low) | (pixels > high)]
    slope = dataset.get("RescaleSlope")
    intercept = dataset.get("RescaleIntercept")
    return pixels.ravel() * float(1 if slope is None else slope) + float(intercept or 0)


def load_volume(series):
    return np.concatenate([intensities(dataset) for _, dataset in series])


def save_series(series, window, output_dir):
    """Write copies as a new series. Existing files are never overwritten."""
    if window.width <= 0:
        raise WindowError(
            f"The predicted WW is {window.width:.5g}. DICOM cannot store a WW of 0 or less, so nothing was saved."
        )
    targets = [Path(output_dir) / relative for relative, _ in series]
    for target in targets:
        if target.exists():
            raise WindowError(f"{target} already exists. Choose another output folder.")

    series_uid = generate_uid()
    for target, (_, dataset) in zip(targets, series):
        # DICOM decimal strings hold at most 16 characters.
        dataset.WindowCenter = f"{window.level:.6g}"
        dataset.WindowWidth = f"{window.width:.6g}"
        for keyword in ("WindowCenterWidthExplanation", "VOILUTSequence", "VOILUTFunction"):
            if keyword in dataset:
                delattr(dataset, keyword)
        if window.width < 1:  # the default LINEAR function requires a width of at least 1
            dataset.VOILUTFunction = "LINEAR_EXACT"
        # New UIDs, so that a PACS does not confuse the copies with the originals.
        dataset.SeriesInstanceUID = series_uid
        dataset.SOPInstanceUID = generate_uid()
        dataset.file_meta.MediaStorageSOPInstanceUID = dataset.SOPInstanceUID
        target.parent.mkdir(parents=True, exist_ok=True)
        dataset.save_as(target, enforce_file_format=True, overwrite=False)
