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


PEPXML = """<?xml version="1.0" encoding="UTF-8"?>
<msms_pipeline_analysis xmlns="http://regis-web.systemsbiology.net/pepXML">
 <msms_run_summary base_name="/data/runs/run_01" raw_data=".mzML">
 <search_summary base_name="/data/runs/run_01" search_engine="Comet" search_engine_version="2026.03 rev. 0">
 </search_summary>
 <spectrum_query spectrum="run_01.02196.02196.2" start_scan="2196" end_scan="2196"
   precursor_neutral_mass="1102.488987" assumed_charge="2" index="1" retention_time_sec="547.9">
  <search_result>
   <search_hit hit_rank="1" peptide="RTMMEDFR" peptide_prev_aa="R" peptide_next_aa="Q"
     protein="DECOY_sp|Q8JZQ9|EIF3B_MOUSE" num_tot_proteins="2" num_matched_ions="3" tot_num_ions="14"
     calc_neutral_pep_mass="1100.474285" massdiff="2.014702">
    <alternative_protein protein="sp|Q00000|OTHER_MOUSE"/>
    <modification_info modified_peptide="RTMM[147]EDFR" mod_nterm_mass="43.018">
     <mod_aminoacid_mass position="4" mass="147.035385" variable="15.994900" source="param"/>
     <mod_aminoacid_mass position="2" mass="160.030649" static="57.021464"/>
    </modification_info>
    <search_score name="xcorr" value="0.5180"/>
    <search_score name="deltacn" value="0.0656"/>
    <search_score name="spscore" value="16.2"/>
    <search_score name="sprank" value="8"/>
    <search_score name="expect" value="1.09E+02"/>
   </search_hit>
  </search_result>
 </spectrum_query>
 </msms_run_summary>
</msms_pipeline_analysis>
"""


def test_comet_s_pepxml_is_read_into_the_text_s_column_names(tmp_path):
    path = tmp_path / "run_01.pep.xml"
    path.write_text(PEPXML)

    data = Data(source=path, rename=False)
    assert data.input_type == "Comet"
    row = data.load().frame.iloc[0]
    assert row["scan"] == 2196 and row["charge"] == 2 and row["num"] == 1
    assert (
        row["e-value"] == 109.0
        and row["xcorr"] == 0.518
        and row["retention_time_sec"] == 547.9
    )
    assert (
        row["exp_neutral_mass"] == 1102.488987
        and row["calc_neutral_mass"] == 1100.474285
    )
    # A variable modification after its residue, a static one not, as the text writes it.
    assert row["modified_peptide"] == "R.n[42.0102]RTMM[15.9949]EDFR.Q"
    assert row["protein"] == "DECOY_sp|Q8JZQ9|EIF3B_MOUSE,sp|Q00000|OTHER_MOUSE"
    assert row["base_name"] == "/data/runs/run_01"


def test_a_pepxml_of_another_engine_is_not_comet_s(tmp_path):
    path = tmp_path / "interact-run_01.pep.xml"
    path.write_text(
        PEPXML.replace('search_engine="Comet"', 'search_engine="X! Tandem"')
    )

    assert Data(source=path, rename=False).input_type == "Unknown"


def test_comet_s_pepxml_is_recognised_from_a_stream_under_any_name():
    stream = io.BytesIO(PEPXML.encode())
    stream.name = "uploaded.xml"
    data = Data(source=stream, rename=False)
    assert data.input_type == "Comet"
    assert len(data.load().frame) == 1
