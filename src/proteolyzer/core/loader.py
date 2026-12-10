"""Data loading helpers for common proteolyzer inputs.

This module implements robust, documented helpers to read CSV/TSV, Excel,
and other domain-specific export formats. Helpers validate required
columns and return pandas DataFrame objects.
"""

import csv
import os
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any, Literal
from xml.etree import ElementTree

import chardet
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from .formats import Config
from .logging import Logged
from .models import Data, preamble_rows

CONFIG = Config()

#: Peak memory the fast CSV parser needs, as a multiple of the file's size on
#: disk. Measured at ~16x on a wide, float-heavy report; rounded up, since
#: overshooting only costs time and undershooting costs the whole read.
BULK_READ_EXPANSION = 20

#: Assumed free memory where the platform will not say, chosen to be smaller
#: than any machine that would be running a search in the first place.
ASSUMED_AVAILABLE_MEMORY = 2 * 1024**3

#: Text that means "no value" in a column that is otherwise numbers or flags.
#: A search engine writing a column as text writes its gaps as text too, and
#: the literal string "NaN" is the one that does real harm: ``pd.isna`` says
#: False of it, so a gap reads as data until somebody plots it.
MISSING_TEXT = frozenset({"", "NaN", "nan", "NA", "N/A", "null", "None", "#N/A"})

#: Text that is a gap written out rather than a value -- the one definition both
#: readers use, so a report read as text and the same report read as parquet
#: agree about which cells are empty. Machine artefacts only: no word is in here,
#: deliberately. See ``docs/notes/numbers-and-gaps.md``.
UNAMBIGUOUS_GAPS = frozenset(
    {
        "",
        "NaN",
        "nan",
        "-NaN",
        "-nan",
        "<NA>",
        "#N/A",
        "#N/A N/A",
        "#NA",
        "1.#IND",
        "-1.#IND",
        "1.#QNAN",
        "-1.#QNAN",
    }
)

#: :data:`UNAMBIGUOUS_GAPS` in the order and shape a pandas reader wants it.
#: Handed over with ``keep_default_na=False``, which is what stops the reader
#: adding the words back.
GAP_TEXT: list[str] = sorted(UNAMBIGUOUS_GAPS)

#: What the stock parser needs to read a float the way the fast one does; its
#: default truncates at about sixteen significant digits. ~3x on the parse, on a
#: path already chosen for fitting in memory rather than for being quick.
EXACT_FLOATS: Literal["round_trip"] = "round_trip"

#: What to hand ``read_csv`` for that. pandas 3.1 made the exact parse its
#: default and deprecated the argument, so there it is handed nothing.
EXACT_FLOAT_KWARGS: dict[str, Any] = (
    {}
    if tuple(int(n) for n in pd.__version__.split(".")[:2]) >= (3, 1)
    else {"float_precision": EXACT_FLOATS}
)

#: What a flag written as text says. Compared lower-cased.
TRUE_TEXT = frozenset({"true", "1"})
FALSE_TEXT = frozenset({"false", "0"})


def is_text(column: pd.Series) -> bool:
    """Whether a column holds text, rather than something already typed.

    Both spellings: pandas reads a text column as its own string dtype, and as
    object where something in it stopped it doing that. A categorical whose
    categories are text is text too, which is what a parquet read returns.
    """
    dtype = column.dtype
    if isinstance(dtype, pd.CategoricalDtype):
        return is_text(dtype.categories.to_series())
    return isinstance(dtype, pd.StringDtype) or pd.api.types.is_object_dtype(dtype)


def _text(column: pd.Series) -> tuple[pd.Series, pd.Series]:
    """`column` as trimmed text, and which of its values are missing."""
    text = column.astype("string").str.strip()
    return text, text.isna() | text.isin(MISSING_TEXT)


def _arrow_numeric(text: pd.Series) -> pd.Series | None:
    """`text` parsed by Arrow, or ``None`` where Arrow would not have it.

    Integers first, so a column of whole numbers stays whole. ``None`` for
    anything Arrow refuses, including a value that is not a number: the caller
    re-reads it the slow way rather than guessing which it was.

    Quicker than ``pd.to_numeric`` and more accurate than it; both measured in
    ``docs/notes/performance.md``.
    """
    try:
        values = pa.array(text)
    except Exception:
        return None

    for target in (pa.int64(), pa.float64()):
        try:
            return pd.Series(pc.cast(values, target).to_pandas(), index=text.index)
        except pa.ArrowInvalid, pa.ArrowNotImplementedError:
            continue
    return None


def as_numeric(column: pd.Series) -> pd.Series | None:
    """`column` as numbers, or ``None`` if any value in it is not one.

    All or nothing, deliberately: ``errors="coerce"`` would hand back a numeric
    column shorter by however many values nobody was told about. A column that
    does not convert whole is left as it arrived and the caller told why.
    """
    text, missing = _text(column)
    blanked = text.where(~missing)

    numbers = _arrow_numeric(blanked)
    if numbers is None:
        # Usually a value that is not a number, occasionally an input Arrow
        # has no cast for. The slow parser settles which.
        numbers = pd.to_numeric(blanked, errors="coerce")
    if (numbers.isna() & ~missing).any():
        return None

    if not missing.any():
        # Plain numpy where nothing is missing, which is what the same report
        # read from text gives: a nullable dtype costs a mask byte per value
        # and buys nothing until there is a gap to carry.
        return numbers.astype(
            "int64" if pd.api.types.is_integer_dtype(numbers) else "float64"
        )
    return numbers


def as_boolean(column: pd.Series) -> pd.Series | None:
    """`column` as flags, or ``None`` if any value in it is not one.

    Plain ``bool`` where nothing is missing, which is what the same report read
    from text gives, and the nullable dtype only where a gap makes it necessary.
    """
    text, missing = _text(column)
    lowered = text.str.lower()
    if not bool(lowered[~missing].isin(TRUE_TEXT | FALSE_TEXT).all()):
        return None

    flags = lowered.isin(TRUE_TEXT)
    if not missing.any():
        return flags.astype(bool)
    return flags.astype("boolean").where(~missing)


def _available_memory() -> int:
    """Free physical memory in bytes, or :data:`ASSUMED_AVAILABLE_MEMORY`."""
    try:
        return os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except AttributeError, ValueError, OSError:
        return ASSUMED_AVAILABLE_MEMORY


class DataLoader(Logged):
    """Loads data from various file formats with robust handling."""

    __slots__ = ("data", "file")

    def __init__(self, file: Data, verbose: bool = False):
        """
        Initializes DataLoader.

        Parameters
        ----------
        file : Data
            The source descriptor. `file.source` may be a Path, string path,
            or file-like object. It is held rather than copied field by field,
            so the two cannot drift apart.
        verbose : bool, default False
            If True, run optional diagnostic steps after loading (currently:
            log the in-memory size of the loaded data). Off by default because
            memory_usage(deep=True) walks every cell of every object column,
            which is expensive on large frames.
        """
        self.file = file
        self.data = self._auto_load()

        # Runs on every read. Skipping it where the reader has already done
        # the work measured as no faster, and would couple this to which
        # readers get GAP_TEXT -- see docs/notes/performance.md.
        self.data = self._close_text_gaps()

        # Before the rename, because these are named as the file names them --
        # which is also what makes them reach a caller reading with
        # rename=False.
        if self.numeric_cols or self.boolean_cols:
            self.data = self._retype_cols()

        if self.cols_rename_mapping:
            self.data = self._rename_cols()

        if self.built_cols:
            self.data = self._build_cols()

        if verbose:
            self._memory_check(self.data)

    @property
    def source(self):
        return self.file.source

    @property
    def INPUT_TYPE(self) -> str:
        return self.file.input_type

    @property
    def cols_rename_mapping(self) -> dict:
        return self.file.cols_rename_mapping

    @property
    def built_cols(self) -> dict:
        return self.file.built_cols

    @property
    def numeric_cols(self) -> frozenset[str]:
        return self.file.numeric_cols

    @property
    def boolean_cols(self) -> frozenset[str]:
        return self.file.boolean_cols

    @property
    def run_cols(self) -> frozenset[str]:
        return self.file.run_cols

    @property
    def cols_subset(self):
        return self.file.cols_subset

    @property
    def file_name(self) -> str:
        return self.file.file_name

    @property
    def file_extension(self) -> str:
        """Lower-cased suffix; taken from Data so named streams dispatch too."""
        return self.file.file_extension.lower()

    @property
    def is_path(self) -> bool:
        return isinstance(self.source, (Path, str))

    def _auto_load(self) -> pd.DataFrame:
        """Automatically dispatch to the correct loader based on file extension."""
        load_methods: dict[str, Callable[[], pd.DataFrame]] = {
            ".csv": partial(self._load_csv, delimiter=","),
            ".tsv": partial(self._load_csv, delimiter="\t"),
            ".txt": self._load_txt,
            ".xls": self._load_excel,
            ".xlsx": self._load_excel,
            ".parquet": self._load_parquet,
            ".xml": self._load_pepxml,
        }

        loader = load_methods.get(self.file_extension, self._load_txt)
        return loader()

    def _rewind(self) -> None:
        """Return a file-like source to the start so it can be read again.

        Peeking at the header and then reading the body means the source is read
        twice; paths reopen transparently but streams have to be rewound.
        """
        if self.is_path:
            return
        seek = getattr(self.source, "seek", None)
        if callable(seek):
            seek(0)

    def _rename_cols(self, df: pd.DataFrame | None = None) -> pd.DataFrame:
        df = self.data if df is None else df
        if not self.cols_rename_mapping:
            return df
        self.logger.info(f"Renaming columns in {self.INPUT_TYPE} input")
        return df.rename(columns=self.cols_rename_mapping)

    def _close_text_gaps(self, df: pd.DataFrame | None = None) -> pd.DataFrame:
        """Read the text that means "no value" as no value.

        A delimited reader does this for itself, being handed :data:`GAP_TEXT`;
        parquet stores the string it was given, so this is what makes the two
        agree. Only spellings that are not words.
        """
        df = self.data if df is None else df

        closed = {}
        for col in df.columns:
            if not is_text(df[col]):
                continue
            written_out = df[col].isin(UNAMBIGUOUS_GAPS)
            if written_out.any():
                closed[col] = int(written_out.sum())
                if isinstance(df[col].dtype, pd.CategoricalDtype):
                    # Drop the category, not every row that has it.
                    spelled = df[col].cat.categories.intersection(
                        list(UNAMBIGUOUS_GAPS)
                    )
                    df[col] = df[col].cat.remove_categories(spelled)
                else:
                    df[col] = df[col].where(~written_out)

        if closed:
            self.logger.info(f"Read text standing for a gap as a gap: {closed}.")

        return df

    def _retype_cols(self, df: pd.DataFrame | None = None) -> pd.DataFrame:
        """Give back the dtype to columns the format wrote as text.

        Which columns those are is a fact about the format, so the format
        block says. Runs before the rename, on the file's own names, so a
        caller reading with ``rename=False`` gets it too; a column an export
        already stored properly is left alone.
        """
        df = self.data if df is None else df

        converters: list[tuple[frozenset[str], Callable[..., pd.Series | None]]] = [
            (self.numeric_cols, as_numeric),
            (self.boolean_cols, as_boolean),
        ]

        retyped, refused = {}, {}
        for wanted, convert in converters:
            for col in wanted & set(df.columns):
                if not is_text(df[col]):
                    continue  # this export stored it properly already

                converted = convert(df[col])
                if converted is None:
                    refused[col] = str(df[col].dtype)
                    continue

                df[col] = converted
                retyped[col] = str(converted.dtype)

        if retyped:
            self.logger.info(f"Read columns the file wrote as text: {retyped}.")
        if refused:
            self.logger.warning(
                f"Left as text, because not every value in them converts whole: "
                f"{sorted(refused)}. Whatever else is in them is not a number "
                f"or a flag, and dropping it silently would be worse."
            )

        return df

    def _build_cols(self, df: pd.DataFrame | None = None) -> pd.DataFrame:
        """Add the canonical columns this format does not write for itself.

        A Spectronaut report has no one column for the precursor, so the format
        block says which of its own columns make one and they are joined here, as
        text, in the order given. Runs after the rename and only when renaming,
        so both sides are in the core's vocabulary.

        Skipped where the file already carries the column, and where a column
        it would be built from was not read -- the same intersection every
        other subset is, with the caller told what could not be built.
        """
        df = self.data if df is None else df

        for name, parts in self.built_cols.items():
            if name in df.columns:
                continue

            missing = [part for part in parts if part not in df.columns]
            if missing:
                self.logger.info(
                    f"Not building {name}: {self.INPUT_TYPE} builds it out of "
                    f"{list(parts)}, and this frame has no {missing}."
                )
                continue

            built = df[parts[0]].astype(str)
            for part in parts[1:]:
                built = built + df[part].astype(str)

            df[name] = built
            self.logger.info(f"Built {name} out of {list(parts)}.")

        return df

    def _cols_to_load(self, all_cols) -> list:
        """Intersect the file's columns with the subset the caller asked for.

        Keeps the order the columns appear in the file, so repeated loads of the
        same file always produce the same column order.
        """
        all_cols = list(all_cols)
        if not self.cols_subset:
            return all_cols
        wanted = set(self.cols_subset)
        return [col for col in all_cols if col in wanted]

    # ---------------- CSV / TSV ----------------

    def _load_csv(self, delimiter: str | None = None) -> pd.DataFrame:
        if delimiter is None:
            delimiter = self._get_delimiter()

        self.logger.info(f"Loading {self.source} with delimiter '{delimiter}'")
        try:
            # The lines before the header, which Comet writes one of.
            skip = preamble_rows(self.source)
            # Peek at columns
            df = pd.read_csv(self.source, delimiter=delimiter, skiprows=skip, nrows=0)
            cols_to_load = self._cols_to_load(df.columns)
            self._rewind()
            body = self._read_delimited(delimiter, cols_to_load, skip)
            return self._runs_as_written(body, delimiter, skip)
        except Exception as e:
            self.logger.error(f"Error loading CSV: {self.source}, {e}")
            raise

    def _runs_as_written(
        self, df: pd.DataFrame, delimiter: str, skip: int = 0
    ) -> pd.DataFrame:
        """Read again, as text, a column naming the run that was read as numbers.

        A parser infers a column's type from what it holds, so runs named only
        with digits came back as numbers: ``01``, ``1`` and ``1.0`` as one run.
        Only such a column is read again, so a file of runs named with words is
        read once. Asking the first read for text does not do it on every
        pandas; see ``docs/notes/numbers-and-gaps.md``.
        """
        numeric = [
            col for col in df.columns if col in self.run_cols and not is_text(df[col])
        ]
        if not numeric:
            return df

        self._rewind()
        written = pd.read_csv(
            self.source,
            delimiter=delimiter,
            skiprows=skip,
            usecols=numeric,
            dtype=str,
            na_values=GAP_TEXT,
            keep_default_na=False,
        )
        if len(written) != len(df):
            self.logger.warning(
                f"Left {numeric} as numbers: read again as text, they had "
                f"{len(written):,} rows against {len(df):,}."
            )
            return df

        for col in numeric:
            df[col] = written[col].to_numpy()
        self.logger.info(
            f"Read {numeric} again as text: they name runs, and were read as numbers."
        )
        return df

    def _read_delimited(
        self, delimiter: str, cols_to_load: list, skip: int = 0
    ) -> pd.DataFrame:
        """Read the body, preferring pyarrow's multithreaded CSV reader.

        A search report is the largest thing proteolyzer reads, and on a
        million-row report pyarrow is ~4x faster than the stock parser whole,
        ~11x when reading a subset of the columns, for identical dtypes and
        values. It is stricter, though -- it rejects ragged rows the stock
        parser pads -- so that one stays as a fallback.

        It also builds an Arrow table and the frame at the same time, so it
        needs several times the memory the frame ends up taking; past
        :data:`BULK_READ_EXPANSION` it is not worth the risk of running out.

        The two parsers agree on column order only because
        :meth:`_cols_to_load` hands over the columns in the order the file has
        them: pyarrow returns them in the order asked for, the stock parser
        always in file order.
        """
        if not self._fast_read_fits():
            self.logger.info(
                "File is large for the memory available; reading it with the "
                "stock parser, which needs less."
            )
            return pd.read_csv(
                self.source,
                delimiter=delimiter,
                skiprows=skip,
                usecols=cols_to_load,
                na_values=GAP_TEXT,
                keep_default_na=False,
                **EXACT_FLOAT_KWARGS,
            )

        try:
            df = pd.read_csv(
                self.source,
                delimiter=delimiter,
                skiprows=skip,
                usecols=cols_to_load,
                engine="pyarrow",
                na_values=GAP_TEXT,
                keep_default_na=False,
            )
        except Exception as exc:
            reason = f"pyarrow could not parse it ({exc})"
        else:
            # A column pyarrow cannot decode as UTF-8 comes back as raw bytes
            # rather than raising, which would leave bytes where the rest of
            # proteolyzer expects text. Decoded text arrives as str dtype, so
            # an object column means something was left undecoded.
            undecoded = [col for col in df.columns if df[col].dtype == object]
            if not undecoded:
                return df
            reason = f"pyarrow left {undecoded} undecoded"

        self.logger.info(f"{reason}; re-reading with the default parser.")
        self._rewind()
        return pd.read_csv(
            self.source,
            delimiter=delimiter,
            skiprows=skip,
            usecols=cols_to_load,
            na_values=GAP_TEXT,
            keep_default_na=False,
            **EXACT_FLOAT_KWARGS,
        )

    def _fast_read_fits(self) -> bool:
        """Whether the fast parser's peak memory is affordable for this source.

        A stream is already in memory, so there is nothing to weigh. For a
        path, the estimate is the file's size on disk: text expands as it is
        parsed, and the Arrow table and the frame coexist, which measured
        ~16x the file size in peak RSS on a wide, float-heavy report.

        Free physical memory is what is compared against, which underestimates
        what is usable (page cache is reclaimable) and, inside a container,
        reports the host's rather than the cgroup's. Both err towards the
        parser that needs less memory, which costs time and nothing else.
        """
        if not self.is_path:
            return True
        try:
            size = Path(str(self.source)).stat().st_size
        except OSError:
            return True
        return size * BULK_READ_EXPANSION < _available_memory()

    def _get_delimiter(
        self, default_delimiter="\t", sample_size=524288, sample_percent=0.01
    ) -> str:
        """Detect delimiter for CSV-like files."""
        if not self.is_path:
            return default_delimiter  # Cannot sniff a stream
        file_path = str(self.source)
        try:
            size = max(
                sample_size, int(Path(file_path).stat().st_size * sample_percent)
            )
            with open(file_path, encoding="utf-8") as f:
                sample = f.read(size)
            return csv.Sniffer().sniff(sample).delimiter
        except Exception as e:
            self.logger.warning(
                f"Could not detect delimiter, using default '{default_delimiter}': {e}"
            )
            return default_delimiter

    # ---------------- Excel ----------------

    def _load_excel(self) -> pd.DataFrame:
        try:
            df = pd.read_excel(self.source, nrows=0)
            cols_to_load = self._cols_to_load(df.columns)
            self._rewind()
            return pd.read_excel(
                self.source,
                usecols=cols_to_load,
                na_values=GAP_TEXT,
                keep_default_na=False,
            )
        except Exception as e:
            self.logger.error(f"Error loading Excel: {self.source}, {e}")
            raise

    # ---------------- Parquet ----------------

    def _load_parquet(self) -> pd.DataFrame:
        try:
            # The top-level columns: the Parquet schema lists a nested
            # column's leaves (a list's `element`) instead, as Sage's
            # `reporter_ion_intensity` is written.
            arrow = pq.ParquetFile(self.source).schema_arrow
            cols_to_load = self._cols_to_load(arrow.names)
            self._rewind()
            # Dictionary-encoded, so a column of repeated text costs its
            # distinct values once rather than every row's string.
            text_cols = [
                name
                for name in cols_to_load
                if pa.types.is_string(arrow.field(name).type)
                or pa.types.is_large_string(arrow.field(name).type)
            ]
            return pq.read_table(
                self.source, columns=cols_to_load, read_dictionary=text_cols
            ).to_pandas(self_destruct=True, split_blocks=True)
        except Exception as e:
            self.logger.error(f"Error loading Parquet: {self.source}, {e}")
            raise

    # ---------------- pepXML ----------------

    def _load_pepxml(self) -> pd.DataFrame:
        """A pepXML, a row a ``search_hit``, under the names the format's PEPXML gives its attributes and scores.

        Read an element at a time and each let go of once read, so a file of any
        size needs the memory of its rows. Besides the mapped columns:
        ``base_name``, the run of the ``msms_run_summary`` a hit is in;
        ``modified_peptide``, the peptide between its flanking residues with the
        mass each variable modification adds after its residue, as Comet's text
        writes it (``K.M[15.9949]PEPTIDE.R``), the N- and C-terminus as ``n`` and
        ``c``; and ``protein``, every protein of the hit, comma-separated.
        """
        mapped = getattr(getattr(CONFIG, self.INPUT_TYPE, None), "PEPXML", None)
        if not mapped:
            raise ValueError(f"{self.INPUT_TYPE} describes no pepXML")

        def local(tag: str) -> str:
            return tag.rsplit("}", 1)[-1]

        rows: list[dict] = []
        run = query = None
        for event, element in ElementTree.iterparse(
            self.source, events=("start", "end")
        ):
            tag = local(element.tag)
            if event == "start":
                if tag == "msms_run_summary":
                    run = element.get("base_name")
                elif tag == "spectrum_query":
                    query = {
                        name: element.get(attribute)
                        for attribute, name in mapped["query"].items()
                    }
                continue
            if tag != "search_hit":
                if tag == "spectrum_query":
                    element.clear()
                continue
            row = dict(query or {}, base_name=run)
            row.update(
                {
                    name: element.get(attribute)
                    for attribute, name in mapped["hit"].items()
                }
            )
            proteins, variable = [element.get("protein")], {}
            nterm = cterm = None
            for child in element:
                kind = local(child.tag)
                if kind == "search_score" and child.get("name") in mapped["score"]:
                    row[mapped["score"][child.get("name")]] = child.get("value")
                elif kind == "alternative_protein":
                    proteins.append(child.get("protein"))
                elif kind == "modification_info":
                    nterm, cterm = (
                        child.get("mod_nterm_mass"),
                        child.get("mod_cterm_mass"),
                    )
                    for mod in child:
                        if local(mod.tag) == "mod_aminoacid_mass" and mod.get(
                            "variable"
                        ):
                            variable[int(mod.get("position"))] = float(
                                mod.get("variable")
                            )
            if "protein" in mapped["hit"].values():
                row["protein"] = ",".join(p for p in proteins if p)
            peptide = element.get("peptide") or ""
            written = "".join(
                residue + (f"[{variable[index]:.4f}]" if index in variable else "")
                for index, residue in enumerate(peptide, start=1)
            )
            # A terminus's mass in pepXML is its group's and what it adds: the
            # added mass is that less a hydrogen at N, a hydroxyl at C.
            if nterm:
                written = f"n[{float(nterm) - 1.007825:.4f}]" + written
            if cterm:
                written += f"c[{float(cterm) - 17.00274:.4f}]"
            row["modified_peptide"] = (
                f"{element.get('peptide_prev_aa') or '-'}.{written}."
                f"{element.get('peptide_next_aa') or '-'}"
            )
            rows.append(row)
            element.clear()

        frame = pd.DataFrame(rows)
        frame = (
            frame[self._cols_to_load(frame.columns)] if len(frame.columns) else frame
        )
        # Attributes are text: a column of numbers is read as numbers.
        for col in frame.columns:
            numbers = pd.to_numeric(frame[col], errors="coerce")
            if numbers.notna().sum() == frame[col].notna().sum():
                frame[col] = numbers
        self.logger.info(f"Loaded {len(frame)} search hits from pepXML.")
        return frame

    # ---------------- TXT ----------------

    def _load_txt(self) -> pd.DataFrame:
        """Load a text file. Detect encoding and MIME type if Path."""
        if self.INPUT_TYPE == "MaxQuant":
            return self._load_csv()
        # Tab-separated under a line the sniffer would be misled by.
        if self.INPUT_TYPE == "Comet":
            return self._load_csv(delimiter="\t")

        encoding = self._detect_encoding() if self.is_path else "utf-8"

        try:
            if self.is_path:
                with open(self.source, encoding=encoding) as f:
                    lines = list(f)
            else:
                lines = list(self.source)
            df = pd.DataFrame({"line": lines})
            self.logger.info(f"Loaded {len(df)} lines from plaintext file.")
            return df
        except Exception as e:
            self.logger.error(f"Error loading TXT: {self.source}, {e}")
            raise

    # ---------------- Utilities ----------------

    def _detect_encoding(self, sample_size: int = 100_000) -> str:
        """Detect the character encoding of a file path."""
        if not self.is_path:
            raise ValueError("Cannot detect encoding for non-path source")
        file_path = str(self.source)
        with open(file_path, "rb") as f:
            enc_info = chardet.detect(f.read(sample_size))
        encoding = enc_info.get("encoding")
        if not encoding:
            raise ValueError(f"Cannot detect encoding for {file_path}")
        self.logger.info(f"Detected encoding: {encoding}")
        return encoding
