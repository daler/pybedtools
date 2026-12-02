import gzip

import pysam
import pytest

from pybedtools import BedTool


INTERSECTION_ROWS = (
    "chrSynth\t0\t11447\t0\tnone\t0\t0\t0\tchrSynth\t0\t11447\t0\t11447\n"
    "chrSynth\t11447\t11502\t1\t1\t1\t0\t0\tchrSynth\t11447\t11502\t2\t55\n"
    "chrSynth\t11502\t11675\t0\tnone\t0\t0\t0\tchrSynth\t11502\t11675\t0\t173\n"
    "chrSynth\t31291\t31431\t0\tnone\t0\t0\t0\t.\t-1\t-1\t.\t0\n"
)


@pytest.mark.parametrize("storage", ["file", "gzip", "stream"])
def test_file_type_override_preserves_intersection_fields(tmp_path, storage):
    if storage == "file":
        path = tmp_path / "intersection"
        path.write_text(INTERSECTION_ROWS)
        intervals = BedTool(str(path))
    elif storage == "gzip":
        path = tmp_path / "intersection.gz"
        with gzip.open(path, "wt") as out:
            out.write(INTERSECTION_ROWS)
        intervals = BedTool(str(path))
    else:
        intervals = BedTool(iter(INTERSECTION_ROWS.splitlines()))

    intervals.file_type = "bed"
    assert intervals.file_type == "bed"
    result = [feature for feature in intervals]
    assert [feature.fields for feature in result] == [
        row.split("\t") for row in INTERSECTION_ROWS.splitlines()
    ]
    assert [(feature.start, feature.end) for feature in result] == [
        (0, 11447), (11447, 11502), (11502, 11675), (31291, 31431)
    ]


def test_file_type_override_reset():
    fields = "read\t0\t1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII"
    intervals = BedTool(fields + "\n", from_string=True)
    assert intervals.file_type == "sam"
    # The numeric reference name also permits parsing the start/end as BED.
    intervals.file_type = "sam"
    feature = next(iter(intervals))
    assert feature.fields == fields.split("\t")
    assert (feature.start, feature.end) == (9, 14)
    intervals.file_type = "bed"
    feature = next(iter(intervals))
    assert feature.file_type == "bed"
    assert (feature.start, feature.end) == (0, 1)
    intervals.file_type = None
    assert intervals.file_type == "sam"


def test_file_type_override_rejects_binary_bam(tmp_path):
    path = tmp_path / "toy.bam"
    header = {"SQ": [{"SN": "synthetic", "LN": 42}]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass

    intervals = BedTool(str(path))
    assert intervals.file_type == "bam"
    with pytest.raises(ValueError, match="BAM BedTool"):
        intervals.file_type = "bed"
    assert intervals.file_type == "bam"


@pytest.mark.parametrize("invalid", ["unknown", "bam", "empty"])
def test_file_type_override_requires_a_text_format(invalid):
    intervals = BedTool("chrSynth\t1\t3\n", from_string=True)
    with pytest.raises(ValueError, match="file_type"):
        intervals.file_type = invalid
    assert intervals.file_type == "bed"


@pytest.mark.parametrize(
    ("file_type", "row", "coordinates"),
    [
        ("vcf", "chrSynth\t6\t123\tA\tC\t.\tPASS\t.", (5, 6)),
        ("gff", "chrSynth\t1\t2\t6\t9\t.\t+\t.\tID=toy", (5, 9)),
        ("sam", "read\t0\tchrSynth\t6\t60\t5M\t*\t0\t0\tAAAAA\tIIIII", (5, 10)),
    ],
)
def test_file_type_override_supports_each_text_parser(file_type, row, coordinates):
    intervals = BedTool(iter([row]))
    intervals.file_type = file_type
    feature = next(iter(intervals))
    assert feature.file_type == file_type
    assert (feature.start, feature.end) == coordinates
    assert feature.fields == row.split("\t")
