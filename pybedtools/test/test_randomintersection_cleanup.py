import pytest

import pybedtools


@pytest.mark.parametrize("sorted_input", [False, True])
@pytest.mark.parametrize("genome_path_supplied", [False, True])
def test_randomintersection_cleans_worker_files(tmp_path, monkeypatch, sorted_input, genome_path_supplied):
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    previous_tempdir = pybedtools.get_tempdir()
    pybedtools.set_tempdir(str(tmp_path))
    try:
        genome = tmp_path / "genome.txt"
        genome.write_text("chr1\t100\n")
        a = pybedtools.BedTool("chr1 1 5\nchr1 9 12\n", from_string=True)
        b = pybedtools.BedTool("chr1 10 20\n", from_string=True)
        if not genome_path_supplied:
            a.set_chromsizes({"chr1": (0, 100)})
        original_files = set(tmp_path.glob("pybedtools.*.tmp"))

        result = list(
            a.randomintersection(
                b,
                4,
                processes=2,
                intersect_kwargs={"u": True, "sorted": sorted_input},
                shuffle_kwargs={"g": str(genome)} if genome_path_supplied else None,
            )
        )

        assert len(result) == 4
        assert set(tmp_path.glob("pybedtools.*.tmp")) == original_files
    finally:
        pybedtools.set_tempdir(previous_tempdir)
