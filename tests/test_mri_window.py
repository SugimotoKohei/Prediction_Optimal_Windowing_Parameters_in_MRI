import json
import shutil

import numpy as np
import pydicom
import pytest
from pydicom.data import get_testdata_file

from mri_window import OPERATORS, Window, WindowError, conditions, predict
from mri_window.cli import main
from mri_window.core import _parameter_dir, _standardized_windows, is_unusual
from mri_window.dicom import intensities, read_series, save_series


@pytest.fixture
def mr(tmp_path):
    folder = tmp_path / "series"
    folder.mkdir()
    shutil.copy(get_testdata_file("MR_small.dcm"), folder / "a.dcm")
    (folder / "notes.txt").write_text("not dicom")
    return folder


def test_every_condition_predicts():
    image = np.random.default_rng(0).gamma(2, 200, 20000)
    assert len(conditions()) == 94
    for condition in conditions():
        for operator in OPERATORS:
            published = _standardized_windows()[condition, operator]
            assert predict(image, condition, operator).width * published.width > 0


def test_image_already_on_standard_scale_keeps_the_standard_window():
    scale, percentiles = np.load(
        _parameter_dir() / "standardized_histograms" / "head_t2_standard_histogram.npy"
    )
    image = np.interp(np.linspace(0, 100, 100001), percentiles, scale)
    assert predict(image, "head_t2", 1) == pytest.approx(_standardized_windows()["head_t2", 1], rel=1e-3)


def test_unusual_windows():
    unusual = {(c, o) for c in conditions() for o in OPERATORS if is_unusual(c, o)}
    assert unusual == {("prostate_b2000", o) for o in OPERATORS} | {
        ("prostate_t2_cor", o) for o in OPERATORS} | {("prostate_t2_tra_fs", 2)}


def test_background_is_ignored_and_window_follows_scaling():
    image = np.random.default_rng(0).gamma(2, 200, 5000)
    window = predict(image, "head_t2", 1)
    padded = np.concatenate([image * 3, np.zeros(9000)])
    assert predict(padded, "head_t2", 1) == pytest.approx([3 * window.level, 3 * window.width])


@pytest.mark.parametrize("condition, operator, message", [
    ("head_t3", 1, "Did you mean"),
    ("head_t2", 4, "Unknown operator"),
])
def test_bad_selection(condition, operator, message):
    with pytest.raises(WindowError, match=message):
        predict(np.arange(100), condition, operator)


@pytest.mark.parametrize("image", [np.zeros(10), np.ones(10)])
def test_image_without_contrast(image):
    with pytest.raises(WindowError):
        predict(image, "head_t2", 1)


def test_save_copy(mr, tmp_path, capsys):
    before = (mr / "a.dcm").read_bytes()
    args = ["predict", str(mr), "-c", "head_t2", "-p", "1", "-o", str(tmp_path / "out"), "--json"]
    assert main(args) == 0
    row = json.loads(capsys.readouterr().out)[0]
    old, new = pydicom.dcmread(mr / "a.dcm"), pydicom.dcmread(tmp_path / "out" / "a.dcm")
    assert float(new.WindowCenter) == pytest.approx(row["level"], rel=1e-5)
    assert float(new.WindowWidth) == pytest.approx(row["width"], rel=1e-5)
    assert new.PixelData == old.PixelData
    assert new.SOPInstanceUID != old.SOPInstanceUID
    assert new.file_meta.MediaStorageSOPInstanceUID == new.SOPInstanceUID
    assert (mr / "a.dcm").read_bytes() == before
    assert main(args) == 1  # does not overwrite
    assert "already exists" in capsys.readouterr().err


def test_rescale_is_applied(mr, capsys):
    def run():
        assert main(["predict", str(mr), "-c", "head_t2", "-p", "1", "--json"]) == 0
        return json.loads(capsys.readouterr().out)[0]["width"]

    width = run()
    dataset = pydicom.dcmread(mr / "a.dcm")
    dataset.RescaleSlope, dataset.RescaleIntercept = "2", "0"
    dataset.save_as(mr / "a.dcm")
    assert run() == pytest.approx(2 * width)


def test_declared_padding_is_ignored(mr):
    dataset = pydicom.dcmread(mr / "a.dcm")
    expected = dataset.pixel_array[8:].ravel()
    pixels = dataset.pixel_array.copy()
    pixels[:4], pixels[4:8] = 4000, 4002
    dataset.PixelData = pixels.tobytes()
    dataset.PixelPaddingValue, dataset.PixelPaddingRangeLimit = 4000, 4002
    assert np.array_equal(intensities(dataset), expected)


def test_file_created_meanwhile_is_not_overwritten(mr, tmp_path, monkeypatch):
    series = read_series([mr])
    target = tmp_path / "out" / "a.dcm"
    target.parent.mkdir()
    target.write_bytes(b"other run")
    monkeypatch.setattr("pathlib.Path.exists", lambda self: False)  # it appears after the check
    with pytest.raises(FileExistsError):
        save_series(series, Window(100, 200), target.parent)
    assert target.read_bytes() == b"other run"


def test_two_series_are_rejected(mr, capsys):
    dataset = pydicom.dcmread(mr / "a.dcm")
    dataset.SeriesInstanceUID = "1.2.3"
    dataset.save_as(mr / "b.dcm")
    assert main(["predict", str(mr), "-c", "head_t2"]) == 1
    assert "2 series" in capsys.readouterr().err


def test_unusual_window_is_shown_and_saved_if_positive(mr, tmp_path, capsys):
    out = str(tmp_path / "out")
    assert main(["predict", str(mr), "-c", "prostate_b2000", "--json"]) == 0
    captured = capsys.readouterr()
    assert [row["width"] > 0 for row in json.loads(captured.out)] == [True, False, False]
    assert captured.err.count("Note:") == 3
    assert main(["predict", str(mr), "-c", "prostate_b2000", "-p", "2", "-o", out]) == 1
    assert not (tmp_path / "out").exists()
    assert main(["predict", str(mr), "-c", "prostate_t2_cor", "-p", "1", "-o", out]) == 0


def test_list(capsys):
    assert main(["list", "prostate_t2"]) == 0
    assert capsys.readouterr().out.split() == ["prostate_t2_cor", "prostate_t2_tra", "prostate_t2_tra_fs"]
