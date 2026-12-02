import pytest

from pybedtools import create_interval_from_list


@pytest.mark.parametrize(
    ("ref", "alt", "expected_span"),
    [("A", "T", 1), ("AC", "A", 2), ("ACACACACACACACACAC", "ACA", 18), ("A", "AC", 1)],
)
def test_vcf_interval_spans_reference_allele(ref, alt, expected_span):
    interval = create_interval_from_list(["chr1", "17", ".", ref, alt, ".", "PASS", "."])

    assert interval.start == 16
    assert interval.end == 16 + expected_span
    assert len(interval) == expected_span
