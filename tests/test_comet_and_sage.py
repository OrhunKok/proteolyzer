"""Comet's and Sage's tables are recognised and read, whatever they are called."""

import io

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from proteolyzer.core.models import Data, preamble_rows

COMET_PREAMBLE = (
    "CometVersion 2026.03 rev. 0 (fa08489)\t/data/runs/run_01\t"
    "2026/12/10, 05:08:13 PM\t/data/mouse.fasta\n"
)
COMET_HEADER = (
    "scan\tnum\tcharge\texp_neutral_mass\tcalc_neutral_mass\te-value\txcorr\t"
    "delta_cn\tsp_score\tions_matched\tions_total\tplain_peptide\t"
    "modified_peptide\tprev_aa\tnext_aa\tprotein\tprotein_count\tmodifications\t"
    "retention_time_sec\tsp_rank\n"
)
COMET_ROWS = (
    "2196\t1\t2\t1102.488987\t1102.497127\t2.81E+01\t0.6030\t0.0050\t28.0\t3\t14\t"
    "FFQEEFEK\tR.FFQEEFEK.Q\tR\tQ\tDECOY_sp|Q9DBR2|FA13C_MOUSE\t1\t-\t547.9\t1\n"
    "2197\t1\t3\t1653.733481\t1653.745524\t9.75E-04\t2.9410\t0.3467\t311.8\t15\t64\t"
    "KPDKAHSGSGGDGDGNR\tK.KPDKAHSGSGGDGDGNR.C\tK\tC\tsp|P19473|TUR8_MOUSE\t1\t-\t"
    "548.2\t1\n"
)
COMET_TEXT = COMET_PREAMBLE + COMET_HEADER + COMET_ROWS


def _sage_results() -> pd.DataFrame:
    """Two of Sage's PSMs, under its own column names (a subset of them)."""
    return pd.DataFrame(
        {
            "psm_id": [1, 2],
            "peptide": ["ASGPPSSETQEEFVDDFR", "C[+57.0215]PEPTIDEK"],
            "proteins": ["sp|Q922J3|CLIP1_MOUSE", "rev_sp|P00001|X_MOUSE"],
            "filename": ["run_01.mzML", "run_02.mzML"],
            "scannr": ["scan=14560", "scan=14561"],
            "label": [1, -1],
            "charge": [2, 3],
            "rt": [28.71, 30.02],
            "hyperscore": [58.2, 12.1],
            "delta_next": [32.7, 0.4],
            "spectrum_q": [0.0002, 0.3],
            "peptide_q": [0.0003, 0.3],
            "protein_q": [0.0004, 0.3],
        }
    )


def test_a_comet_text_file_is_recognised_by_its_columns_under_its_run_s_name(
    tmp_path,
):
    path = tmp_path / "run_01.txt"
    path.write_text(COMET_TEXT)

    data = Data(source=path, rename=False)
    assert data.input_type == "Comet"
    frame = data.load().frame
    assert list(frame.columns) == COMET_HEADER.rstrip("\n").split("\t")
    assert len(frame) == 2
    assert frame["e-value"].tolist() == [28.1, 9.75e-04]


def test_a_comet_text_file_is_read_from_a_stream_of_bytes_or_of_text():
    for stream in (io.BytesIO(COMET_TEXT.encode()), io.StringIO(COMET_TEXT)):
        stream.name = "uploaded.txt"
        data = Data(source=stream, rename=False)
        assert data.input_type == "Comet"
        assert data.load().frame["scan"].tolist() == [2196, 2197]


def test_comet_s_columns_are_renamed_onto_the_canonical_names(tmp_path):
    path = tmp_path / "run_01.txt"
    path.write_text(COMET_TEXT)

    frame = Data(source=path).load().frame
    assert {"Precursor.Id", "Stripped.Sequence", "Precursor.Charge", "RT"} <= set(
        frame.columns
    )


def test_only_a_line_beginning_with_a_preamble_is_skipped(tmp_path):
    with_one, without = tmp_path / "a.txt", tmp_path / "b.txt"
    with_one.write_text(COMET_TEXT)
    without.write_text(COMET_HEADER + COMET_ROWS)

    assert preamble_rows(with_one) == 1
    assert preamble_rows(without) == 0
    # A Comet table written without its first line is still Comet's.
    data = Data(source=without, rename=False)
    assert data.input_type == "Comet"
    assert len(data.load().frame) == 2


def test_sage_s_results_are_recognised_by_name_and_by_columns(tmp_path):
    named, renamed = tmp_path / "results.sage.tsv", tmp_path / "psms.tsv"
    for path in (named, renamed):
        _sage_results().to_csv(path, sep="\t", index=False)
        data = Data(source=path, rename=False)
        assert data.input_type == "Sage"
        assert len(data.load().frame) == 2

    frame = Data(source=named).load().frame
    assert {"Run", "Precursor.Id", "Q.Value", "PG.Q.Value", "RT"} <= set(frame.columns)


def test_a_parquet_with_a_list_column_is_read(tmp_path):
    """Sage's parquet writes `reporter_ion_intensity` as a list, whose leaf a
    Parquet schema names `element`; only the top-level columns are asked for."""
    table = pa.Table.from_pandas(_sage_results(), preserve_index=False)
    table = table.append_column(
        "reporter_ion_intensity", pa.array([None, [1.0, 2.0]], pa.list_(pa.float32()))
    )
    path = tmp_path / "renamed.parquet"
    pq.write_table(table, path)

    data = Data(source=path, rename=False)
    assert data.input_type == "Sage"
    frame = data.load().frame
    assert "reporter_ion_intensity" in frame.columns
    assert len(frame) == 2


def test_sage_s_lfq_table_is_recognised_as_text_and_as_parquet(tmp_path):
    wide = pd.DataFrame(
        {
            "peptide": ["ILLPEPSIR"],
            "charge": [-1],
            "proteins": ["sp|Q99MK8|GRK2_MOUSE"],
            "q_value": [0.012],
            "score": [0.80],
            "spectral_angle": [0.98],
            "run_01.mzML": [4.8e7],
            "run_02.mzML": [0.0],
        }
    )
    long = pd.DataFrame(
        {
            "peptide": ["ILLPEPSIR"] * 2,
            "stripped_peptide": ["ILLPEPSIR"] * 2,
            "charge": [float("nan")] * 2,
            "proteins": ["sp|Q99MK8|GRK2_MOUSE"] * 2,
            "is_decoy": [False] * 2,
            "q_value": [0.012] * 2,
            "filename": ["run_01.mzML", "run_02.mzML"],
            "intensity": [4.8e7, 0.0],
        }
    )
    text, parquet = tmp_path / "quant.tsv", tmp_path / "quant.parquet"
    wide.to_csv(text, sep="\t", index=False)
    long.to_parquet(parquet, index=False)

    for path, rows in ((text, 1), (parquet, 2)):
        data = Data(source=path, rename=False)
        assert data.input_type == "Sage", path
        assert len(data.load().frame) == rows
