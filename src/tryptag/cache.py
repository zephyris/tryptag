from __future__ import annotations
import contextlib
import json
import logging
import os
import pathlib
import shutil
import sqlite3
import sys
import tempfile
import time
from typing import Any, Callable, TYPE_CHECKING
import zipfile
import zlib

from filelock import FileLock
from tqdm import tqdm

if TYPE_CHECKING:
    from tryptag.datasource import DataSource

if sys.version_info >= (3, 11):
    from enum import StrEnum
else:
    from backports.strenum import StrEnum

logger = logging.getLogger("tryptag.cache")


class FileTypes(StrEnum):
    CELL_ROIS = "_roisCells.txt"
    THRESHOLDED = "_thr.tif"
    IMAGE = ".tif"
    LOCALISATION = ".json"
    OTHER = ""


FILE_PATTERN = FileTypes.CELL_ROIS


class FileNotCachedError(Exception):
    def __init__(self, filename: str, plate: str | None = None, *args):
        if plate is not None:
            msg = (
                f"File {filename} from plate {plate} is not cached and could "
                "not be generated."
            )
        else:
            msg = f"File {filename} is not cached and could not be generated."
        super().__init__(msg)
        self.filename = filename
        self.plate = plate


class IncompatibleCacheError(Exception):
    pass


# TODO: Label cache from data source used
# TODO: Cache integrity checks
class Cache:
    """Local filesystem cache object. This handles low-level loading of files
    and management of the cache directory."""
    def __init__(self, cache_directory: str | os.PathLike[str]):
        """
        Initialise the cache object.

        :param cache_directory: str or PathLike, path to the local cache. This
            will be created if it does not exist. Insufficient permissions will
            lead to an error.
        """
        self.root: pathlib.Path = pathlib.Path(cache_directory)
        if not self.root.exists():
            self.root.mkdir(parents=True)
        self._rep_cells_db_path: pathlib.Path = (
            self.root / "_representative_cells.sqlite"
        )
        self._rep_cells_db_ready: bool = False

    @contextlib.contextmanager
    def _connect_rep_cells_db(self):
        conn = sqlite3.connect(str(self._rep_cells_db_path), timeout=30.0)
        try:
            conn.execute("PRAGMA journal_mode=WAL;")
            conn.execute("PRAGMA synchronous=NORMAL;")
            with conn:
                yield conn
        finally:
            conn.close()

    def _ensure_rep_cells_db(self) -> None:
        if self._rep_cells_db_ready and self._rep_cells_db_path.is_file():
            return
        with self.lock_file_name("_rep_cells_db_init"):
            with self._connect_rep_cells_db() as conn:
                conn.execute(
                    """
                    CREATE TABLE IF NOT EXISTS representative_cells (
                        gene_id TEXT NOT NULL,
                        terminus TEXT NOT NULL,
                        width INTEGER NOT NULL,
                        height INTEGER NOT NULL,
                        heuristic_version INTEGER NOT NULL,
                        payload BLOB NOT NULL,
                        updated_at REAL NOT NULL,
                        PRIMARY KEY (gene_id, terminus, width, height)
                    )
                    """
                )
        self._rep_cells_db_ready = True

    def verify_cache_datasource(self, datasource: DataSource):
        stamp = str(type(datasource).__name__)

        def genfile_cb():
            with self.file_path("cache_origin").open("w") as f:
                f.write(stamp)
        with self.load_file(
            "cache_origin",
            genfile_cb=genfile_cb,
        ) as f:
            cache_origin = f.read()

        if cache_origin != stamp:
            raise IncompatibleCacheError(
                f"The cache at '{self.root}' has been created using the "
                f"'{cache_origin}' data source but you are trying to use it "
                f"with the '{stamp}' data source. Please either delete the "
                "cache or specify a different cache directory."
            )

    def load_file(
        self,
        filename: str,
        plate: str | None = None,
        genfile_cb: Callable | None = None,
        return_file_object: bool = True,
    ):
        """
        Low-level method to load a file from the cache. It will fall back to a
        given callback function to potentially fetch the file if it isn't
        found in the cache.

        :param filename: str, path (within the cache) to the file to be loaded
        :param plate: str or None, name of the plate the file resides in (or
            None if it is a root file)
        :param genfile_cb: function that is called if the file doesn't exist
            locally. This should take no argument and return None.
        :param return_file_object: bool (default `True`), whether to return an
            opened file object. Returns the path to the local file if `False.
        """
        local_path = self.file_path(filename, plate)
        logger.debug(f"Trying to load file {local_path}.")
        if not local_path.is_file():
            if genfile_cb is not None:
                logger.debug(
                    f"File {str(local_path.relative_to(self.root))} is not "
                    "cached, trying to generate it."
                )
                try:
                    genfile_cb()
                except Exception:
                    raise FileNotCachedError(filename, plate)
            else:
                logger.warning(
                    f"File {str(local_path.relative_to(self.root))} is not "
                    "cached and we have no way to generate it."
                )
                raise FileNotCachedError(filename, plate)
        else:
            logger.debug(
                f"File {str(local_path.relative_to(self.root))} is cached, "
                "using local version."
            )

        if return_file_object:
            return local_path.open("r", encoding='utf-8-sig')
        return local_path

    def file_path(self, filename: str, plate: str | None = None):
        """
        Return the local path to the given file.

        :param filename: str, name of the file
        :param plate: str or None, name of the plate or None if the file is a
            root file
        :return: absolute local path to the file (as a pathlib.Path object)
        """
        if plate is None:
            path = self.root / filename
        else:
            path = (self.root / plate / filename)
        path.parent.mkdir(exist_ok=True)
        return path

    def is_cached(self, filename: str, plate: str | None = None):
        local_path = self.file_path(filename, plate)
        return local_path.is_file()

    def temporary_file(self, suffix="", mode="wb", delete=False):
        """
        Create a local temporary file object within the cache (e.g. to
        download and temporarily store a ZIP file in).

        :param suffix: str (default ""), suffix of the file name
        :param mode: str (default "wb"), mode under which the file should be
            opened
        :param delete: bool (default `False`), whether the file should be
            deleted when it is closed. If `False`, the user must delete it.
        :return: opened file object
        """
        tempdir = self.root / "_tmp"
        if not tempdir.exists():
            tempdir.mkdir()
        return tempfile.NamedTemporaryFile(
            suffix=suffix,
            mode=mode,
            delete=delete,
            dir=tempdir,
        )

    def lock_file_name(self, item: str, timeout=30):
        """
        Return the lock object for an item.

        :param item: str, name of the item to be locked
        :param timeout: int, seconds to wait until raising a Timeout Error
        :return: FileLock object
        """
        path = self.root / "lock"
        path.mkdir(exist_ok=True)
        return FileLock(path / item, timeout=timeout)

    def extract_plate_zip(self, plate: str, zipfilepath: pathlib.Path):
        """
        Extract a downloaded plate zip file into the cache (this is Zenodo
        specific).

        :param plate: str, name of the plate
        :param zipfilepath: Path, path to the zip file to be extracted.
        """
        # TODO: We should move this to the Zenodo class.
        logger.debug(f"Extracting zip file {zipfilepath} for plate {plate}.")
        with zipfile.ZipFile(zipfilepath) as zip:
            fields = [
                pathlib.Path(fname.replace(FILE_PATTERN, ""))
                for fname in zip.namelist()
                if fname.endswith(FILE_PATTERN)
            ]
            fields = [
                fname for fname in fields
                if not (
                    fname.stem.startswith("Control") or
                    fname.stem.startswith("ontrol") or
                    fname.stem.startswith("control")
                )
            ]
            for field in tqdm(
                fields,
                desc=f"Extracting {plate}",
                disable=logger.getEffectiveLevel() != logging.INFO,
            ):
                for filetype in [
                    FileTypes.CELL_ROIS,
                    FileTypes.IMAGE,
                    FileTypes.THRESHOLDED,
                ]:
                    zippath = pathlib.Path(str(field) + filetype)
                    zipinfo = zip.getinfo(str(zippath))

                    filename = str(zippath.relative_to(zippath.parent))

                    zipinfo.filename = str(
                        self.file_path(filename, plate).relative_to(self.root))
                    logger.debug(f"Extracting file {zippath} to "
                                 f"{zipinfo.filename}.")
                    zip.extract(zipinfo, path=self.root)

    def glob_files(self, pattern: str):
        """
        Find and return a list of files matching the given pattern in the
        cache.

        :param pattern: str, a shell-like glob pattern
        :return: a list of files matching the pattern
        """

        return [p.relative_to(self.root) for p in self.root.glob(pattern)]

    def get_representative_cells(
        self,
        gene_id: str,
        terminus: str,
        width: int,
        height: int,
        heuristic_version: int,
    ) -> list[dict[str, Any]] | None:
        """Return cached per-cell selection feature records, or ``None`` on miss/version mismatch."""
        if not self._rep_cells_db_path.is_file():
            return None
        self._ensure_rep_cells_db()
        norm_terminus = terminus.strip().upper()
        with self._connect_rep_cells_db() as conn:
            row = conn.execute(
                """
                SELECT heuristic_version, payload
                FROM representative_cells
                WHERE gene_id = ?
                  AND terminus = ?
                  AND width = ?
                  AND height = ?
                """,
                (gene_id, norm_terminus, int(width), int(height)),
            ).fetchone()
        if row is None:
            return None
        stored_version, payload = row
        if int(stored_version) != int(heuristic_version):
            return None
        try:
            raw = zlib.decompress(payload).decode("utf-8")
            parsed = json.loads(raw)
        except Exception as exc:
            logger.warning(
                f"Ignoring corrupt representative_cells cache entry for "
                f"{gene_id}/{norm_terminus}: {exc}"
            )
            return None
        if not isinstance(parsed, list):
            return None
        return parsed

    def set_representative_cells(
        self,
        gene_id: str,
        terminus: str,
        width: int,
        height: int,
        heuristic_version: int,
        records: list[dict[str, Any]],
    ) -> None:
        """Store compressed per-cell selection feature records in the SQLite cache."""
        self._ensure_rep_cells_db()
        norm_terminus = terminus.strip().upper()
        blob = zlib.compress(
            json.dumps(records, separators=(",", ":")).encode("utf-8"),
            level=6,
        )
        now = time.time()
        with self._connect_rep_cells_db() as conn:
            conn.execute(
                """
                INSERT INTO representative_cells (
                    gene_id, terminus, width, height,
                    heuristic_version, payload, updated_at
                )
                VALUES (?, ?, ?, ?, ?, ?, ?)
                ON CONFLICT(gene_id, terminus, width, height) DO UPDATE SET
                    heuristic_version = excluded.heuristic_version,
                    payload = excluded.payload,
                    updated_at = excluded.updated_at
                """,
                (
                    gene_id,
                    norm_terminus,
                    int(width),
                    int(height),
                    int(heuristic_version),
                    blob,
                    now,
                ),
            )

    def clear_representative_cells(
        self,
        gene_id: str | None = None,
        terminus: str | None = None,
    ) -> int:
        """Delete cached representative-cell metadata entries and return the number of rows removed."""
        if not self._rep_cells_db_path.is_file():
            return 0
        self._ensure_rep_cells_db()
        clauses: list[str] = []
        params: list[Any] = []
        if gene_id is not None:
            clauses.append("gene_id = ?")
            params.append(gene_id)
        if terminus is not None:
            clauses.append("terminus = ?")
            params.append(terminus.strip().upper())

        sql = "DELETE FROM representative_cells"
        if clauses:
            sql += " WHERE " + " AND ".join(clauses)

        with self._connect_rep_cells_db() as conn:
            cursor = conn.execute(sql, params)
            return int(cursor.rowcount)

    def delete(self):
        """
        Delete the cache. This is non-reversible.
        """
        shutil.rmtree(self.root)
        self._rep_cells_db_ready = False

    def __hash__(self):
        return hash(("Cache", self.root))
